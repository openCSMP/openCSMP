// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only
//
//  Created by Stephan Matthai on 2/09/2015.
//

#include "ImplicitTransport_Test.h"

#include "Model.h"
#include "Boundary.h"
//#include "SplitBoundary.h"
#include "vsetMakers.h"
#include "VTK_Interface.h"
#include "Index.h"
#include "TensorVariable.h"
#include "ANSYS_Model3D.h"

#include "LinearSolver.h" // includes the headers of all solvers that the library was configured with

#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "PointSource_rhsop.h"
#include "VelocityAndVolumeFlux.h"
#include "ImplicitTransport.h"

// is being tested
#include "finiteVolumeAuxiliaryFunctions.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
using namespace std;

namespace csmp {

ImplicitTransport_Test::ImplicitTransport_Test( const char* test_model, const char* test_variables )
 : test_model_(test_model),
   test_variable_file_(test_variables)
 {
 }

ImplicitTransport_Test::~ImplicitTransport_Test()
{
   delete model_ptr_;
}


/**
    Any kind, dependent on input data
*/
Model<3U>*  ImplicitTransport_Test::CreateModel( const char* ansys_input_data )
 {
    delete model_ptr_;
    model_ptr_ = new ANSYS_Model3D( ansys_input_data, ansys_input_data, "VariableSet_TracerTransfer-variables.txt" );
//    model_ptr_ = new ANSYS_Model3D( ansys_input_data, ansys_input_data, "ImplicitTransport_Test-variables.txt" );
    Point<3U> min_coord, max_coord;
    model_ptr_->MinMaxCoordinates( min_coord, max_coord );
    model_length_ = max_coord[0] - min_coord[0];
    model_height_ = max_coord[1] - min_coord[1];
    model_width_  = max_coord[2] - min_coord[2];
    if ( verbose_ ) printModelDimensions( *model_ptr_ );
    return model_ptr_;
 }


/**
    Using "BOX40x3x10m" as an input dataset.
*/
Model<3U>*  ImplicitTransport_Test::CreateTetrahedralModel()
 {
    return CreateModel("BOX40x3x10m");
 }



/**
    // BUILD VSET MAKER PATCH POLY-ELEMENT MODEL
    // =========================================
*/
Model<3U>*  ImplicitTransport_Test::CreateHexahedralModel()
 {
    delete model_ptr_;
    VSet<3U>  vset;
 
    // create test model
    const bool bSkewed(false);
    // is already isoparametric
    create_Hexahedra_VSet( vset, bSkewed ); // only hexahedral elements
    //                                singlePhase_advection-variables.txt
    model_ptr_ = new Model<3U>( vset, test_variable_file_.c_str() );
    Point<3U> min_coord, max_coord;
    model_ptr_->MinMaxCoordinates( min_coord, max_coord );
    model_length_ = max_coord[0] - min_coord[0];
    model_height_ = max_coord[1] - min_coord[1];
    model_width_  = max_coord[2] - min_coord[2];
    if ( verbose_ ) printModelDimensions( *model_ptr_ );
    return model_ptr_;
 }


/**
    Tests performed:
    
    1. Verify that we have indeed the right porevolumes facet areas and facet normals
    
    use BoxHalves3D - tetra model with 2 regions for tetra testing
    For poly-elemement mesh testing use model b25
 
    2. Flux balance test
 
    3. TVD test
 
    4. Boundary interaction tests
*/
void ImplicitTransport_Test::run()
 {
    model_ptr_ = CreateTetrahedralModel();
    Region<3U>&  model_domain = model_ptr_->Region("Model");
    AssignFlowProperties();
    const bool initialize_flux( true ); // prescibed 'total velocity'
    initializeFiniteVolumeProperties( *model_ptr_, model_domain, initialize_flux );
 
    // test 1: volume, pore volume and prescribed 'total velocity'
    // -----------------------------------------------------------
    Test_initializeFiniteVolumeProperties();

    // test 2: flux balance for computed divergence free 'total velocity' field
    // ------------------------------------------------------------------------
    // computing divergence free 'total velocity' field and 'facet flux'
    DivergenceFreeTotalVelocityField();
    GoverningEquation<3U>  ADE( model_ptr_->Database() ); // default form: advection with sources and sinks
    const bool second_order_in_space(false);
    ImplicitTransport<3U>  transport( *model_ptr_, "Model", ADE, second_order_in_space );

    // 2.1 flux balance in the model interior for computed velocity
    // -------------------------------------------------------------------------
    TestInteriorFluxBalance();

    // 2.2 flux balance at no-flow boundaries
    // -------------------------------------------------------------------------
    TestNoFlowBoundaryFluxBalance();
    _equal( transport.IncomingVolumetricFlow(),                                          // 2e4 x brings tolerance to 2.0e-14
            transport.OutgoingVolumetricFlow(), numeric_limits<double>::epsilon() * transport.IncomingVolumetricFlow() * 2e4 );
 
    // test 3: flow through model with TVD concentration
    // -------------------------------------------------------------------------
    const bool prescribed_velocity(true);
    TestFlowThroughModel( "BOX40x3x10m", prescribed_velocity );
    TestFlowThroughModel( "BOX40x3x10m", false );

    // test 4: computational domain that is a part of the model
    // -------------------------------------------------------------------------
    TestSubRegionWithHaloStencils();

    // test 5: in- and outflow through open boundaries and wells, velocity from a full conductivity tensor
    // -------------------------------------------------------------------------
    TestOpenBoundariesAndWells();
 }





    /// thickness, permeability, porosity, total velocity
void  ImplicitTransport_Test::AssignFlowProperties()
 {
    assert( model_ptr_ != nullptr );
     // property assigment
    model_ptr_->InputPropertyValue( "thickness",     makeScalar(ANY,1.0) );
    model_ptr_->InputPropertyValue( "permeability",  makeScalar(ANY,1.0e-12) );
    model_ptr_->InputPropertyValue( "conductivity",  makeScalar(ANY,1.0e-9) ); // dyn visc = 1.0e-3
    model_ptr_->InputPropertyValue( "porosity",      makeScalar(ANY,0.25) );
    model_ptr_->InputPropertyValue( "concentration", makeScalar(ANY,0.) );
    model_ptr_->InputPropertyValue( "fluid volume source", makeScalar(ANY,0.) );
    model_ptr_->InputPropertyValue( "nodal fluid volume source", makeScalar(ANY,0.) );
    model_ptr_->InputPropertyValue( "fluid viscosity", makeScalar(ANY,1.0e-3) );
    VTK_Interface<3U> vtk_output;
    vtk_output.OutputDataToVTK( *model_ptr_, "test_output1", "permeability", 0 );
    // call of testee
    // here the facet fluxes as precomputed are used
    VectorVariable<3U> velo(ANY,ANY,ANY, 1., 1., 1. );
    velo.EuclideanNormalize(); // to 1.
    model_ptr_->InputPropertyValue( "total velocity", velo );
    if ( verbose_ ) {
         cout <<"\nImplicitTransport_Test::AssignFlowProperties: 'total velocity' magnitude: "<< velo.Length() <<"\n";
         printRangeOfVariable( *model_ptr_, "permeability" );
         printRangeOfVariable( *model_ptr_, "porosity" );
      }
//    printRangeOfVariable( *model_ptr_, "total velocity" );
}




/**
    Applies uniform pressures on left and right side of the model,
    and solves for the steady-state fluid pressure distribution in the
    absence of fluid sources and sinks.
*/
void  ImplicitTransport_Test::DivergenceFreeTotalVelocityField( double delta_pf )
 {
    // 1.  Building the steady-state FE Algorithm "fluid_pressure"
    // -----------------------------------------------------------
    // The flux-balance tests compare against multiples of the machine precision. Since the flux balance of an interior
    // finite volume equals the residual of the corresponding row of the pressure equation, the linear system has to be
    // solved (nearly) exactly; an iterative solver stopping at a relative residual of 1.0e-10 is not sufficient.

    /* JK: Solver choice is commented out as the test currently only passes using the EigenSolver
#if defined(CSMP_WITH_SAMG_SOLVER)
    SAMG_Settings  settings;
    settings.Set_eps(0.);
    SAMG_Solver    solver(&settings);
#elif defined(CSMP_WITH_PETSC_SOLVER)
    // direct solve; the PETSc default (GMRES + ILU(0), 1000 iterations) is a weak choice for a steady-state
    // pressure equation without storage term. Iterative alternative: "cg" + "gamg" with a relative tolerance of 1.0e-14.
    PETSc_Settings settings;
    settings.SetKSPType("preonly");
    settings.SetPCType("lu");
    PETSc_Solver   solver(&settings);
#else
    EigenSolver solver;
#endif */

    EigenSolver solver;
    PDE_Integrator<3U,Element>  fluid_pressure( solver );

    NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( model_ptr_->Database(), "conductivity", "fluid pressure",  "fluid pressure" );
    NumIntegral_NT_rhsop_N_dV<3U> source( model_ptr_->Database(),  "fluid volume source", "fluid pressure" );
  /// @todo test case with influx surface integral: NumIntegral_NT_op_N_dS<2U>   influx( model.Database(), "influx", "fluid pressure" );
    VelocityAndVolumeFlux<3U>     velocity( *model_ptr_,  "conductivity", "porosity", "fluid pressure", false );

    // add PDE_Operators and post-processor to the FE Algorithm
    fluid_pressure.Add( &conductance );
    fluid_pressure.Add( &source );
    //  fluid_pressure.Add( &influx );
    fluid_pressure.AddPostProcess( &velocity );


    // 2. Assign boundary conditions
    // -----------------------------
    // pressure range between 1 bar and (1 bar + delta_pf)
    const double bar(100325.);
    model_ptr_->InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,bar+delta_pf) );
    model_ptr_->InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,bar) );


    // 3.  Pass the FE algorithm to the Model and reset it after the solution
    // ----------------------------------------------------------------------
    fluid_pressure.IntegrateOver( model_ptr_->Region("Model") );
    model_ptr_->CopyReplace( "velocity", "total velocity" );


    // 4.  Output the initial range of the variables
    // ---------------------------------------------
    printRangeOfVariable( *model_ptr_, "fluid pressure" );
    printRangeOfVariable( *model_ptr_, "velocity" );
    printRangeOfVariable( *model_ptr_, "pore velocity" );
    printRangeOfVariable( *model_ptr_, "volume flux" );


    // 5.  Output the initial conditions to VTK
    // -----------------------------------------
    VTK_Interface<3U>  vtk_output;
    vtk_output.OutputDataToVTK( *model_ptr_, "fluid-pressure", "fluid pressure", 0, true );
    vtk_output.OutputDataToVTK( *model_ptr_, "velocity",       "velocity",       0, true );
    vtk_output.OutputDataToVTK( *model_ptr_, "volume-flux",    "volume flux",    0, true );
 
 } // end




/**
    Establishes whether a facet normal is outward pointing relative to the specific FV sector
 
    for each facet, there are 2 sectors it contributes fluxes to
    [facets][sectors] = multiplier
 
    trial version for wider use in finite-element finite-volume computations.
 
*/
double ImplicitTransport_Test::FluxMultiplier( const Element<3U>* const eptr, size_t sector, size_t facet ) const
 {
    // TODO: do this only once inside the finite-volume stencil:
    // for each sector, record whether the facet normal is inward or outward pointing
    vector<vector<short> > sign_of_facet( eptr->Facets(), vector<short>(eptr->Nodes(),0) );
    for ( uint32_t i{0}; i<eptr->Nodes(); ++i ) {
         for ( uint32_t j=0U; j<eptr->FV()->FacetsPerSector(i); ++j ) {
               auto s_facet      = eptr->FV()->FacetSurroundingSector( i, j );
               auto inside_node  = eptr->FV()->InsideNode( s_facet );
               sign_of_facet[s_facet][i] = (inside_node==i) ? 1 : -1;
            }
      }
 
// TEST output
/*
cout <<"\nFluxMultiplier: element (facets,sectors) multiplier matrix:\n";
for ( auto i{0}; i<eptr->Facets(); ++i ) {
     for ( size_t j=0U; j<sign_of_facet[i].size(); ++j ) cout <<"("<< i <<","<< j <<"): "<< sign_of_facet[i][j] <<" ";
     cout << endl;
  }
*/
    // using the new array to return the facet flux multiplier
    if ( sign_of_facet[facet][sector] == -1 ) return -1.;
    return 1.;
 
 } // end FluxMultiplier


// =====================================================================================================================
//
//      TESTING
//
// =====================================================================================================================



/**
    Testing (facet area, facet normal were already tested in FV_Stencil_Test)

    "finite volume", "FV pore volume", "sector volume", "sector pore volume",
    "facet flux", "flux balance"
 
    The flux balance is tested with a prescribed velocity field.
*/
void ImplicitTransport_Test::Test_initializeFiniteVolumeProperties( double tolerance_relaxation_factor )
 {
    // output variables
    const csmp::Index fv_key  = model_ptr_->Database().StorageKey("finite volume");
    const csmp::Index pv_key  = model_ptr_->Database().StorageKey("FV pore volume");
    const csmp::Index sv_key  = model_ptr_->Database().StorageKey("sector volume");
    const csmp::Index spv_key = model_ptr_->Database().StorageKey("sector pore volume");
    const csmp::Index phi_key = model_ptr_->Database().StorageKey("porosity");
    const csmp::Index ff_key  = model_ptr_->Database().StorageKey("facet flux");
    const csmp::Index fb_key  = model_ptr_->Database().StorageKey("flux balance");

    // test 1: is the finite volume equal to the element volume
    // --------------------------------------------------------
    const csmp::Index  vol_key(model_ptr_->Database().StorageKey("finite volume"));
    double             total_volume(0.), total_PV(0.);
    Region<3U>&        model_domain(model_ptr_->Region("Model"));
    const double       model_volume = model_domain.Volume(); // finite element estimate

    for ( auto nit=model_domain.NodesBegin(); nit!=model_domain.NodesEnd(); ++nit ) {
         total_volume += (*nit)->Read( vol_key );
         total_PV     += (*nit)->Read( pv_key );
      }
    if ( verbose_ ) cout <<"\nrun: model volume vs. finite volume integrated: "<< model_volume <<" vs "<< total_volume << endl;
    // TODO: test fails for skewed hexahedra, fix:
    _equal( total_volume, model_volume, numeric_limits<double>::epsilon() * model_volume * tolerance_relaxation_factor );
    // sum of sector volumes
    double     sector_volume(0.), sector_PV(0.), FE_PV(0.);
    const size_t sector_ip(0U);
    for ( auto it=model_domain.CellsBegin(); it!=model_domain.CellsEnd(); ++it ) {
        FE_PV += (*it)->Volume() * (*it)->Read( phi_key );
        for ( uint32_t i{0}; i<(*it)->Nodes(); i++ ) {
             sector_volume += (*it)->Read( i, sector_ip, sv_key ); // larger tolerance needed presumable because sectors are hexahedra
             sector_PV     += (*it)->Read( i, sector_ip, spv_key );
          }
      }
    _equal( sector_volume, model_volume, numeric_limits<double>::epsilon() * model_volume * tolerance_relaxation_factor ); // FV vs. FE
    _equal( sector_PV, FE_PV, numeric_limits<double>::epsilon() * FE_PV * tolerance_relaxation_factor );       // sector PV vs. FE PV
    _equal( sector_PV, total_PV, numeric_limits<double>::epsilon() * total_PV * tolerance_relaxation_factor ); // sector PV, vs. FV PV

 
    // test 2: is the flux conserved in the interior of the model (prescribed velocity case)
    //         loop over the element sectors
    // -------------------------------------------------------------------------------------
    const csmp::Index  pf_key(model_ptr_->Database().StorageKey("fluid pressure"));
    const csmp::Index  velo_key(model_ptr_->Database().StorageKey("velocity"));
    const csmp::Index  flux_key(model_ptr_->Database().StorageKey("facet flux"));
    model_domain.UpdateMemberIndexes();
    vector<double>  flux_balance( model_domain.Nodes(), 0. );
    // NB: establishing the flux balance in an element loop, which must include the perimeter elements,
    //     but avoiding truncated FVs at boundaries
    // double sectorFlux( const Element<dim>* const eptr, size_t sector, const csmp::Index& flux_key ); // tested: O.K.
    for ( auto it=model_domain.CellsBegin(); it!=model_domain.CellsEnd(); ++it ) {
         for ( uint32_t i{0}; i<(*it)->Nodes(); ++i ) {
              if ( (*it)->N(i)->AtBoundary() == NOT ) {
                   size_t node = (*it)->N(i)->Idx();
                   flux_balance[ node ] += sectorFlux( (*it), i, flux_key );
                }
           }
      }
    auto min_value = *min_element(flux_balance.begin(),flux_balance.end());
    auto max_value = *max_element(flux_balance.begin(),flux_balance.end());
    _equal( fabs(min_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
    _equal( fabs(max_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
    if ( verbose_ )
      cout <<"\nrun: velocity vs. finite volume flux balances (min/max) for total velocity of 1.: "<< min_value <<" to "<< max_value << endl;

    // second version, loop over the element facets
    // --------------------------------------------
    fill( flux_balance.begin(), flux_balance.end(), 0. );
    for ( auto it=model_domain.CellsBegin(); it!=model_domain.CellsEnd(); ++it ) {
         // Attention: inside/outside is with reference to facet, and NOT to finite-element sector
         //            when outside-inside>1 the opposite sign needs to be applied because facet is between first and last node !
         for ( uint32_t i{0}; i<(*it)->Facets(); ++i ) {
              const uint32_t facet_ip(0U);
              // finding the orientation of the facet
              // inside sector
              uint32_t  node = (*it)->FV()->InsideNode(i);
              double sign = FluxMultiplier( (*it), node, i );
              assert( sign != 0. );
              if ( (*it)->N(node)->AtBoundary() == NOT )
                flux_balance[ (*it)->N(node)->Idx() ]  += sign * (*it)->Read( i, facet_ip, flux_key );
              // outside sector
              node = (*it)->FV()->OutsideNode(i);
              sign = FluxMultiplier( (*it), node, i );
              assert( sign != 0. );
              if ( (*it)->N(node)->AtBoundary() == NOT )
                flux_balance[ (*it)->N(node)->Idx() ]  += sign * (*it)->Read( i, facet_ip, flux_key );
            }
      }
    min_value = *min_element(flux_balance.begin(),flux_balance.end());
    max_value = *max_element(flux_balance.begin(),flux_balance.end());
    _equal( fabs(min_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
    _equal( fabs(max_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );

    // reporting in case of a failure
    if ( verbose_ && fabs(max_value) >= numeric_limits<double>::epsilon() ) {
         cerr <<"\nImplicitTransport_Test::run: error in flux balance for elements:\n";
         for ( uint32_t i{0}; i<flux_balance.size(); ++i ) {
             if ( fabs(flux_balance[i]) >= numeric_limits<double>::epsilon() ) {
                  cerr <<"\n\tflux balance error: "<< flux_balance[i];
                  model_domain.N(i)->Out();
               }
           }
      }

} // end Test_initializeFiniteVolumeProperties




/**
    Tests the flux balance on intact finite volumes within the domain and its halo.
 
    @attention method assumes that the facet flux values were computed elsewhere.
 
    TODO: use a non-arbitrary definition of the flux balance
*/
void ImplicitTransport_Test::TestInteriorFluxBalance( double tolerance_relaxation_factor )
 {
    const Region<3U>&  model_domain(model_ptr_->Region("Model"));
    const csmp::Index  pf_key(model_ptr_->Database().StorageKey("fluid pressure"));
    const csmp::Index  flux_key(model_ptr_->Database().StorageKey("facet flux"));
    model_domain.UpdateMemberIndexes();
    vector<double>  flux_balance( model_domain.Nodes(), 0. );
    // NB: establishing the flux balance in an element loop, including the perimeter elements,
    //     but avoiding truncated FVs at the model boundary
    for ( auto it=model_domain.CellsBegin(); it!=model_domain.CellsEnd(); ++it ) {
         for ( uint32_t i{0}; i<(*it)->Nodes(); ++i ) {
              if ( (*it)->N(i)->AtBoundary() == NOT ) {
                   size_t node = (*it)->N(i)->Idx();
                   flux_balance[ node ] += sectorFlux( (*it), i, flux_key );
                }
           }
      }
    auto min_value = *min_element(flux_balance.begin(),flux_balance.end());
    auto max_value = *max_element(flux_balance.begin(),flux_balance.end());
    // the relaxation factor addresses deviations from 1 in the final value
    _equal( fabs(min_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
    _equal( fabs(max_value), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
//    if ( verbose_ )
    cout <<"\nTestInteriorFluxBalance: velocity vs. finite volume flux balances (min/max): "<< min_value <<" to "<< max_value << endl;
 
 } // end InteriorFluxBalanceTest





/**
    // Is the flux conserved along no-flow boundaries
    // ------------------------------------------------------
    // TODO: test whether this applies when lower-dimensional elements are present at the boundary
    // TODO: deal with the case of Neumann boundary conditions (they are however manifest in source terms)
*/
void ImplicitTransport_Test::TestNoFlowBoundaryFluxBalance( double tolerance_relaxation_factor )
 {
    const csmp::Index  pf_key(model_ptr_->Database().StorageKey("fluid pressure"));
    const csmp::Index  flux_key(model_ptr_->Database().StorageKey("facet flux"));
    Region<3U>&        model_domain(model_ptr_->Region("Model"));
 
    double  min_val(1.0e30), max_val(-1.0e30);
    for ( auto nit=model_domain.PerimeterNodesBegin(); nit!=model_domain.NodesEnd(); ++nit )
      if ( (*nit)->Status(pf_key) != DIRICH )
        {
           // looping over the parent elements accumulating their flux contributions
           double boundary_flux(0.);
           for ( uint32_t i{0}; i<(*nit)->Parents(); ++i ) {
                const Element<3U>* eptr = (*nit)->Parent(i);
                const auto         nid  = (*nit)->ParentNodeNumber(i);
                boundary_flux += sectorFlux( eptr, nid, flux_key );
             }
          // recording range
          min_val = min( min_val, boundary_flux );
          max_val = max( max_val, boundary_flux );
          // since the velocity field is divergence free / there are no fluid sources or sinks, there should not be any flow across the boundary
          _equal( fabs(boundary_flux), 0., numeric_limits<double>::epsilon() * tolerance_relaxation_factor );
        }

//    if ( verbose_ )
    cout <<"\nTestNoFlowBoundaryFluxBalance: velocity vs. finite volume flux balances (min/max): "<< min_val <<" to "<< max_val << endl;

 } // end TestNoFlowBoundaryFluxBalance








/**
    Test created for BOX40x3x10m: a 100-m long stick shaped tetrahedral element model.
 
    TODO: not clear what to compare results with, compute reference solution using old transport scheme.
*/
void  ImplicitTransport_Test::TestFlowThroughModel( const char* model, bool prescribed_velocity )
 {
    assert( model_ptr_ != nullptr );
    assert( string("BOX40x3x10m") == model_ptr_->Name() );
    
    AssignFlowProperties();
 
    // constant velocity field, left-to-right, velocity = 1m/s
    double  velo_magnitude(1.);
    if ( prescribed_velocity ) {
          VectorVariable<3U>  vc1(ANY,ANY,ANY,1.,0.,0.);
          model_ptr_->InputPropertyValue( "velocity", vc1 ); // NB: transport scheme uses 'velocity'
          // TODO: adjust other parameters so that method performs the same when velocity is calculated internally
      }
    else {
         // left->right pressure gradient and flow (hydrostatic)
         const double delta_pf( 9.8 * 1000. * model_length_ );
         DivergenceFreeTotalVelocityField( delta_pf );
      }
    velo_magnitude = printRangeOfVariable( *model_ptr_, "velocity" ); 
    
    // initial and boundary conditions for tracer transport
    // - concentration
    // - constraints at boundary
    // - initial amount of tracer in the system
    model_ptr_->InputPropertyValue( "concentration", makeScalar(ANY,0.) );
    const double inlet_concentration(3.);
    model_ptr_->InputBoundaryValue( LEFT, "concentration", makeScalar(DIRICH,inlet_concentration) );
    VTK_Interface<3U>  vtk_output;
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 0, true );

    // uses the current velocity field, to initialise facet fluxes in construction
    GoverningEquation<3U>  ADE( model_ptr_->Database() ); // default form: advection with sources and sinks
    const bool second_order_in_space(false);
    ImplicitTransport<3U>  transport( *model_ptr_, "Model", ADE, second_order_in_space );
    // the implicit scheme is not bound by the CFL condition: time steps of ten times those of the explicit scheme,
    // which uses a factor of 0.5
    transport.StepSizeReductionFactor( 5. );
 
     if ( verbose_ ) {
         cout <<"\nImplicitTransport_Test::TestFlowThroughModel: key variable ranges in current model '"<< model <<"'\n";
         printRangeOfVariable( *model_ptr_, "FV pore volume" );
         printRangeOfVariable( *model_ptr_, "concentration" );
      }
 
    // assumes flow and model long axis are aligned with the X-axis
    Point<3U> xyz_min, xyz_max;
    model_ptr_->MinMaxCoordinates( xyz_min, xyz_max ); 
    const double model_length(xyz_max[0]-xyz_min[0]), xsect_area((xyz_max[1]-xyz_min[1]) * (xyz_max[2]-xyz_min[2]));
    const double time_interval( (model_length/velo_magnitude) / 100. ); // ~10-m travel distance
    double       duration(0.); // calculated from velocity and model length

    // 0. testing whether inflow and outflow from the model have the expected values
    // -----------------------------------------------------------------------------
    if ( prescribed_velocity ) {
          cout <<"\nrun: prescribed_velocity 'velocity' magnitude: "<< velo_magnitude << endl;
          const double expected_volume_flux(xsect_area * velo_magnitude);
          _equal( transport.IncomingVolumetricFlow(), expected_volume_flux, numeric_limits<double>::epsilon() * expected_volume_flux );
          _equal( transport.OutgoingVolumetricFlow(), expected_volume_flux, numeric_limits<double>::epsilon() * expected_volume_flux );
      }

    // 1. tracer tranport and conservation tests
    // -----------------------------------------
    // 1.1 getting some tracer into model
    transport.AdvectVariable( time_interval );
    duration += time_interval;
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 1, true );

    // 1.2 switching supply off and transporting more
    model_ptr_->InputBoundaryValue( LEFT, "concentration", makeScalar(DIRICH,0.) );
    transport.AdvectVariable( time_interval );
    duration += time_interval;
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 2, true );

    // 1.3 integrating this initial tracer concentration
    Region<3U>&  model_domain = model_ptr_->Region("Model");
    const bool   multiply_with_porosity(true);
    const double initial_concentration = model_domain.VolumeIntegral_x_Thickness( "concentration",  multiply_with_porosity );
 
    // 1.4 transporting for trice the time
    transport.AdvectVariable( time_interval * 3. );
    duration += time_interval * 3.;
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 3, true );

    // 1.5 integration final tracer concentration and comparing total amount of tracer
    const double final_concentration = model_domain.VolumeIntegral_x_Thickness( "concentration",  multiply_with_porosity );
 
    // testing
    // -------
    // first TVD test
    const bool print_maximum(true);
    const double max_concentration = printRangeOfVariable( *model_ptr_, "concentration", print_maximum );
    _test( max_concentration <= inlet_concentration );
    _test( printRangeOfVariable( *model_ptr_, "concentration", !print_maximum ) >= 0. );
    // tracer conservation test
    // The finite volumes of the inlet have a prescribed concentration: what flows back into them through facets that are
    // oblique to the flow is not kept. With the supply switched off this amounts to less than 2/10000 of the total.
    const double max_loss{ 2.0e-4 * initial_concentration };
    _equal( initial_concentration, final_concentration, max_loss );


    // 2. transporting tracer across outflow boundary, verifying that there is no build up
    // -----------------------------------------------------------------------------------
    transport.AdvectVariable( time_interval * 20. );
    duration += time_interval * 20.;
    cout <<"\n"<<"ImplicitTransport_Test::TestFlowThroughModel: advected tracer for "<< duration <<" secs."<< endl;
    _test( printRangeOfVariable( *model_ptr_, "concentration", print_maximum ) <= inlet_concentration );
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 4, true );


    // 3. test that the arrival time of tracer is modelled correctly
    // -----------------------------------------------------------------------------------
    // resetting the model
    model_ptr_->InputPropertyValue( "concentration", makeScalar(ANY,0.) );
    model_ptr_->InputBoundaryValue( LEFT, "concentration", makeScalar(DIRICH,inlet_concentration) );
    double phi_min, phi_max;
    model_ptr_->MinMaxOf( "porosity", phi_min, phi_max );
    assert( phi_min == phi_max );
    const double porosity(phi_max);
    const double expected_arrival_time( model_length / (velo_magnitude/porosity) );
    const double threshold_value(inlet_concentration * 0.5);

    // tracer should not be there yet
    transport.AdvectVariable( expected_arrival_time * 0.8 );
    _test( !TestForTracerArrival( "RIGHT", threshold_value ) );
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 5, true );

    // tracer should have arrived at expected_arrival_time because the scheme will be diffusive
    transport.AdvectVariable( expected_arrival_time * 0.4 );
    _test( TestForTracerArrival( "RIGHT", threshold_value ) );
    vtk_output.OutputDataToVTK( *model_ptr_, "concentration", "concentration", 6, true );
 
    return;

 } // end TestFlowThroughModel



/**
    Model BoxHalfs3D: a box of tetrahedra from x = -10 to 10 with the regions MATRIX_LEFT (x < 0) and MATRIX_RIGHT
    (x > 0), which share the nodes of the plane x = 0. Uniform flow in the x direction. Transport is computed on one
    of the two regions only. The finite volumes of the nodes in the plane x = 0 extend into the other region: the
    halo cells complete them, and their nodes outside the domain (external nodes) keep the concentration they have
    in the model.

    1. A constant concentration stays constant in either region.
    2. Nothing changes outside the computational domain.
    3. MATRIX_RIGHT receives its inflow through the halo. With the left half at a constant concentration, its
       solution is that of the transport computed on the whole model.
    4. MATRIX_LEFT loses the tracer through the halo; it is upstream, so that its solution is that of the whole
       model as well, as long as the tracer has not reached the right half in quantity (what flows back through
       facets that are oblique to the flow comes with the concentration of the external nodes, which do not change).

    Both computations use the same time steps: with a very large step-size factor, each call advances by one step.
*/
void  ImplicitTransport_Test::TestSubRegionWithHaloStencils()
 {
    constexpr double porosity{ 0.25 }, velocity{ 1. }, inlet_concentration{ 3. };
    constexpr int    steps{ 12 };
    const double     time_interval( 3. * porosity / velocity ); // the fluid travels 3 m

    auto create = [&]( double concentration_left_half, double concentration_inlet ) {
        auto m = make_unique<ANSYS_Model3D>( "BoxHalfs3D", "BoxHalfs3D", "VariableSet_TracerTransfer-variables.txt" );
        m->InputPropertyValue( "thickness", makeScalar(ANY,1.0) );
        m->InputPropertyValue( "porosity", makeScalar(ANY,porosity) );
        m->InputPropertyValue( "fluid volume source", makeScalar(ANY,0.) );
        m->InputPropertyValue( "nodal fluid volume source", makeScalar(ANY,0.) );
        m->InputPropertyValue( "velocity", VectorVariable<3U>(ANY,ANY,ANY,velocity,0.,0.) );
        m->InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,2.e5) );
        m->InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,1.e5) );
        m->InputPropertyValue( "concentration", makeScalar(ANY,0.) );
        if ( concentration_left_half > 0. )
          m->Region("MATRIX_LEFT").InputPropertyValue( "concentration", makeScalar(ANY,concentration_left_half) );
        m->InputBoundaryValue( LEFT, "concentration", makeScalar(DIRICH,concentration_inlet) );
        return m;
      };
    auto advect = [&]( Model<3U>& m, const char* region, size_t& halo_cells, size_t& external_nodes ) {
        GoverningEquation<3U>  ADE( m.Database() );
        ImplicitTransport<3U>  transport( m, region, ADE, false );
        transport.Verbose( false );
        transport.StepSizeReductionFactor( 1.e9 );
        for ( int k{0}; k<steps; ++k ) transport.AdvectVariable( time_interval / steps );
        halo_cells     = static_cast<size_t>( transport.HaloCellsEnd() - transport.HaloCellsBegin() );
        external_nodes = transport.Unknowns().ExternalNodes().size();
      };
    // nodes are identified by their coordinates, since the two models number them independently
    typedef array<long,3> Position;
    auto position = []( const Node<3U>* n ) {
        return Position{ lround( n->Coordinate()[0] * 1.e6 ), lround( n->Coordinate()[1] * 1.e6 ), lround( n->Coordinate()[2] * 1.e6 ) };
      };

    for ( const char* region : { "MATRIX_LEFT", "MATRIX_RIGHT" } )
      {
         const bool   right( string(region) == "MATRIX_RIGHT" );
         const char*  other( right ? "MATRIX_LEFT" : "MATRIX_RIGHT" );
         size_t       halo_cells, external_nodes, no_halo_cells, no_external_nodes;

         // 1. a constant concentration stays constant
         {
            auto m = create( 2., 2. );
            m->InputPropertyValue( "concentration", makeScalar(ANY,2.) );
            m->InputBoundaryValue( LEFT, "concentration", makeScalar(DIRICH,2.) );
            advect( *m, region, halo_cells, external_nodes );
            _test( halo_cells > 0U );
            _test( external_nodes > 0U );
            double c_min, c_max;
            m->Region(region).MinMaxOf( "concentration", c_min, c_max );
            _equal( c_min, 2., 1.e-8 );
            _equal( c_max, 2., 1.e-8 );
         }

         // reference: transport on the whole model; for the right half, the left half is kept at 2 by the inlet
         const double c_left( right ? 2. : 0. ), c_inlet( right ? 2. : inlet_concentration );
         auto whole = create( c_left, c_inlet );
         advect( *whole, "Model", no_halo_cells, no_external_nodes );
         _test( no_halo_cells == 0U );
         _test( no_external_nodes == 0U );

         auto part = create( c_left, c_inlet );
         advect( *part, region, halo_cells, external_nodes );

         const csmp::Index key_whole( whole->Database().StorageKey("concentration") ), key_part( part->Database().StorageKey("concentration") );
         map<Position,double> reference;
         const Region<3U>& domain_of_whole( whole->Region(region) );
         for ( auto nit=domain_of_whole.NodesBegin(); nit!=domain_of_whole.NodesEnd(); ++nit ) reference[ position(*nit) ] = (*nit)->Read( key_whole );

         const Region<3U>& domain( part->Region(region) );
         double difference{0.}, c_min{ numeric_limits<double>::max() }, c_max{ -numeric_limits<double>::max() };
         for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
              const double c( (*nit)->Read( key_part ) );
              difference = max( difference, fabs( c - reference.at( position(*nit) ) ) );
              c_min = min( c_min, c );
              c_max = max( c_max, c );
           }
         // 2. nothing changes outside the domain
         const Region<3U>& outside( part->Region(other) );
         double change_outside{0.};
         for ( auto nit=outside.NodesBegin(); nit!=outside.NodesEnd(); ++nit )
           if ( !domain.Contains( *nit ) && (*nit)->Status( key_part ) != DIRICH )
             change_outside = max( change_outside, fabs( (*nit)->Read( key_part ) - c_left * ( right ? 1. : 0. ) ) );

         if ( verbose_ ) cout <<"\nImplicitTransport_Test::TestSubRegionWithHaloStencils: "<< region <<": "<< halo_cells <<" halo cells, "
                              << external_nodes <<" external nodes; concentration "<< c_min <<" to "<< c_max
                              <<"; largest difference to the solution on the whole model "<< difference << endl;
         _test( change_outside == 0. );
         _test( c_min >= -1.e-9 );
         _test( c_max <= max( c_left, c_inlet ) + 1.e-9 );
         // 3. and 4.
         _test( difference < 1.e-3 );
      }
 } // end TestSubRegionWithHaloStencils



/**
    Fluid enters and leaves the mesh where the fluid pressure is prescribed: through the model boundary and through
    wells (a node in the interior with a prescribed pressure). Everywhere else the model boundary is closed. The
    velocity is computed from the fluid pressure with a full, anisotropic conductivity tensor whose principal axes
    are oblique to the mesh and to the boundaries (BoxHalfs3D).

    Configurations
    1. flow through the model: pressure prescribed LEFT (inlet) and RIGHT (outlet)
    2. well as sink: pressure prescribed LEFT (inlet) and at the well, all other boundaries closed
    3. well as source: pressure prescribed at the well and LEFT (outlet)
    4. injection well with prescribed rate: 'nodal fluid volume source' at the well, which enters the pressure
       equation through PointSource_rhsop; pressure prescribed LEFT (outlet)

    With this tensor, fluid enters through some nodes of a boundary of prescribed pressure and leaves through others;
    what a node does is known from the balance of its facet flows only.

    Tests, with the concentration 1 prescribed where the fluid enters
    a. the facet flows of the finite volumes off these nodes balance (closed boundaries included); in configuration 4
       the balance of the finite volume of the well is the injection rate
    b. a concentration of 1 everywhere stays 1: where fluid leaves (outlet, sink) the concentration must not climb,
       where the boundary is closed nothing is lost
    c. displacing a concentration of 0: the concentration stays within 0 and 1, and the fluid that leaves approaches 1
    d. InflowNodesWithoutPrescribedValue() is empty, and lists the inflow nodes when their Dirichlet condition is absent
*/
void  ImplicitTransport_Test::TestOpenBoundariesAndWells()
 {
    constexpr double porosity{ 0.25 }, high{ 2.e5 }, low{ 1.e5 }, injection_rate{ 2.e-3 };
    constexpr int    steps{ 60 };

    // conductivity tensor K = R diag(10,1,3)e-9 R^T, R: rotation by 30 degrees about z, then 40 degrees about y
    TensorVariable<3U> conductivity( PLAIN, 0. );
    {
       const double a( 30. * M_PI / 180. ), b( 40. * M_PI / 180. ), d[3] = { 10.e-9, 1.e-9, 3.e-9 };
       const double Rz[3][3] = { { cos(a), -sin(a), 0. }, { sin(a), cos(a), 0. }, { 0., 0., 1. } };
       const double Ry[3][3] = { { cos(b), 0., sin(b) }, { 0., 1., 0. }, { -sin(b), 0., cos(b) } };
       double R[3][3];
       for ( int i{0}; i<3; ++i ) for ( int j{0}; j<3; ++j ) {
            R[i][j] = 0.;
            for ( int k{0}; k<3; ++k ) R[i][j] += Ry[i][k] * Rz[k][j];
         }
       for ( uint32_t i{0U}; i<3U; ++i ) for ( uint32_t j{0U}; j<3U; ++j ) {
            double value{0.};
            for ( int k{0}; k<3; ++k ) value += R[i][k] * d[k] * R[j][k];
            conductivity(i,j) = value;
         }
    }

    enum CONFIGURATION { THROUGH_FLOW, WELL_AS_SINK, WELL_AS_SOURCE, INJECTION_WELL };

    for ( CONFIGURATION configuration : { THROUGH_FLOW, WELL_AS_SINK, WELL_AS_SOURCE, INJECTION_WELL } )
      for ( bool prescribe_inflow_concentration : { true, false } )
       for ( double initial_concentration : { 1., 0. } )
        {
           if ( !prescribe_inflow_concentration && initial_concentration != 0. ) continue;

           ANSYS_Model3D  m( "BoxHalfs3D", "BoxHalfs3D", "VariableSet_TracerTransfer-variables.txt" );
           m.InputPropertyValue( "thickness", makeScalar(ANY,1.0) );
           m.InputPropertyValue( "porosity", makeScalar(ANY,porosity) );
           m.InputPropertyValue( "fluid volume source", makeScalar(ANY,0.) );
           m.InputPropertyValue( "nodal fluid volume source", makeScalar(ANY,0.) );
           m.InputPropertyValue( "tensor conductivity", conductivity );
           m.InputPropertyValue( "fluid pressure", makeScalar(ANY,low) );
           m.InputPropertyValue( "concentration", makeScalar(ANY,initial_concentration) );

           const csmp::Index key_pf( m.Database().StorageKey("fluid pressure") ), key_c( m.Database().StorageKey("concentration") );
           const csmp::Index key_nqv( m.Database().StorageKey("nodal fluid volume source") );
           Region<3U>&       domain( m.Region("Model") );

           // the well: the interior node closest to the centre of the model
           Node<3U>* well( nullptr );
           {
              double lo[3], hi[3];
              for ( int k{0}; k<3; ++k ) { lo[k] = numeric_limits<double>::max(); hi[k] = -lo[k]; }
              for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
                for ( int k{0}; k<3; ++k ) {
                     lo[k] = min( lo[k], (*nit)->Coordinate()[k] );
                     hi[k] = max( hi[k], (*nit)->Coordinate()[k] );
                  }
              double closest( numeric_limits<double>::max() );
              for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
                   if ( (*nit)->AtBoundary() != NOT ) continue;
                   double distance{0.};
                   for ( int k{0}; k<3; ++k ) distance += pow( (*nit)->Coordinate()[k] - 0.5 * ( lo[k] + hi[k] ), 2 );
                   if ( distance < closest ) { closest = distance; well = *nit; }
                }
           }
           _test( well != nullptr );
           if ( well == nullptr ) return;

           // prescribed pressures, and the concentration where the fluid enters
           switch ( configuration ) {
              case THROUGH_FLOW:
                   m.InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,high) );
                   m.InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,low) );
                break;
              case WELL_AS_SINK:
                   m.InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,high) );
                   well->Store( key_pf, makeScalar(DIRICH,low) );
                break;
              case WELL_AS_SOURCE:
                   m.InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,low) );
                   well->Store( key_pf, makeScalar(DIRICH,high) );
                break;
              case INJECTION_WELL:
                   m.InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH,low) );
                   well->Store( key_nqv, makeScalar(PLAIN,injection_rate) );
                break;
            }
           // steady-state fluid pressure and velocity
           {
              EigenSolver                      solver;
              PDE_Integrator<3U,Element>       fluid_pressure( solver );
              NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( m.Database(), "tensor conductivity", "fluid pressure", "fluid pressure" );
              NumIntegral_NT_rhsop_N_dV<3U>    source( m.Database(), "fluid volume source", "fluid pressure" );
              PointSource_rhsop<3U>            well_source( m.Database(), "nodal fluid volume source", "fluid pressure" );
              VelocityAndVolumeFlux<3U>        velocity( m, "tensor conductivity", "porosity", "fluid pressure", false );
              fluid_pressure.Add( &conductance );
              fluid_pressure.Add( &source );
              fluid_pressure.Add( &well_source );
              fluid_pressure.AddPostProcess( &velocity );
              fluid_pressure.IntegrateOver( domain );
           }

           GoverningEquation<3U>  ADE( m.Database() );
           ImplicitTransport<3U>  transport( m, "Model", ADE, false );
           transport.Verbose( false );
           transport.StepSizeReductionFactor( 1.e9 ); // one step per call

           // a. balance of the facet flows, and the flow through the model
           const csmp::Index key_pv( m.Database().StorageKey("FV pore volume") );
           // With a conductivity tensor that is oblique to the boundary, fluid enters through some nodes of a boundary of
           // prescribed pressure and leaves through others: what a node does is known from its balance only. The
           // concentration is prescribed wherever fluid enters.
           double pore_volume{0.}, flow_in{0.}, flow_out{0.}, largest_imbalance{0.};
           size_t inflow_nodes{0U}, outflow_nodes{0U};
           for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
                pore_volume += (*nit)->Read( key_pv );
                const double balance( transport.VolumetricFlowBalance( *nit ) );
                if ( (*nit)->Status( key_pf ) == DIRICH || (*nit)->Read( key_nqv ) != 0. ) {
                     if ( balance > 0. ) {
                          flow_in += balance;
                          ++inflow_nodes;
                          if ( prescribe_inflow_concentration ) (*nit)->Store( key_c, makeScalar(DIRICH,1.) );
                       }
                     else if ( balance < 0. ) { flow_out -= balance; ++outflow_nodes; }
                  }
                else largest_imbalance = max( largest_imbalance, fabs(balance) );
             }
           _test( flow_in > 0. );
           _equal( flow_in, flow_out, 1.e-8 * flow_in );
           if ( configuration == INJECTION_WELL ) _equal( transport.VolumetricFlowBalance( well ), injection_rate, 1.e-8 * injection_rate );
           _test( largest_imbalance < 1.e-8 * flow_in );
           if ( !( flow_in > 0. ) ) return;

           // one call sets the system up
           const double time_interval( 6. * pore_volume / flow_in );
           transport.AdvectVariable( time_interval / steps );

           // d. is the concentration prescribed where the fluid enters ?
           const auto unprescribed( transport.InflowNodesWithoutPrescribedValue() );
           if ( prescribe_inflow_concentration ) _test( unprescribed.empty() );
           else {
                _test( !unprescribed.empty() );
                _test( unprescribed.size() <= inflow_nodes );
                if ( configuration == WELL_AS_SOURCE || configuration == INJECTION_WELL )
                  _test( find( unprescribed.begin(), unprescribed.end(), well ) != unprescribed.end() );
                for ( const Node<3U>* n : unprescribed )
                  _test( ( n->Status( key_pf ) == DIRICH || n->Read( key_nqv ) > 0. ) && transport.VolumetricFlowBalance( n ) > 0. );
                continue;
             }

           double c_min{ numeric_limits<double>::max() }, c_max{ -c_min }, c_min_ever( c_min ), c_max_ever( c_max );
           for ( int k{1}; k<=steps; ++k ) {
                if ( k > 1 ) transport.AdvectVariable( time_interval / steps );
                domain.MinMaxOf( "concentration", c_min, c_max );
                c_min_ever = min( c_min_ever, c_min );
                c_max_ever = max( c_max_ever, c_max );
             }
           // concentration of the fluid that leaves at the end (flow-weighted mean)
           double c_leaving{0.};
           for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
             if ( (*nit)->Status( key_pf ) == DIRICH && transport.VolumetricFlowBalance( *nit ) < 0. )
               c_leaving -= transport.VolumetricFlowBalance( *nit ) * (*nit)->Read( key_c ) / flow_out;

           if ( verbose_ ) cout <<"\nImplicitTransport_Test::TestOpenBoundariesAndWells: configuration "<< configuration
                                <<", initial concentration "<< initial_concentration <<": flow "<< flow_in <<" m3/s through "
                                << inflow_nodes <<" inflow and "<< outflow_nodes <<" outflow nodes, largest imbalance elsewhere "<< largest_imbalance
                                <<"; concentration "<< c_min_ever <<" to "<< c_max_ever <<", where the fluid leaves "<< c_leaving << endl;

           if ( initial_concentration == 1. ) {
                // b.
                _equal( c_min_ever, 1., 1.e-8 );
                _equal( c_max_ever, 1., 1.e-8 );
             }
           else {
                // c.
                _test( c_min_ever >= -1.e-9 );
                _test( c_max_ever <= 1. + 1.e-9 );
                _test( c_leaving > 0.9 );
             }
        }
 } // end TestOpenBoundariesAndWells



/**
    Has the front arrived ?
*/
bool  ImplicitTransport_Test::TestForTracerArrival( const char* boundary, double threshold_value ) const
 {
     assert( model_ptr_->ContainsBoundary( string(boundary) ) );
     const Boundary<3U>& boundary_domain(model_ptr_->Boundary(string(boundary)));
 
     double var_min, var_max;
     boundary_domain.MinMaxOf( "concentration", var_min, var_max );
 
     // if the average of min-max values is above the threshold value, we detect the tracer arrival
     if ( (var_min+var_max)/2. >= threshold_value ) return true;
 
     return false;
 
 } // end TestForTracerArrival



} // end csmp
