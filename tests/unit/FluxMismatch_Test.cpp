// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "FluxMismatch_Test.h"

#include "vsetMakers.h"
#include "VSet.h"
#include "Index.h"
#include "Model.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"
#include "LinearSolver.h" // includes the headers of all solvers that the library was configured with
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "VelocityAndVolumeFlux.h"
#include "ConstantFactor.h"
#include "VTK_Interface.h"
#include "NodeCenteredFiniteVolumeTransport.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

using namespace std;

namespace csmp {

void FluxMismatch_Test::run()
 {
    struct Mesh { string name; bool regular; function<void(VSet<3U>&)> maker; };
    const bool skewed{ true };
    const vector<Mesh> meshes{
        { "regular hexahedra",      true,  []( VSet<3U>& vset )       { create_Hexahedra_VSet( vset, false ); } },
        { "hexahedra",              false, [skewed]( VSet<3U>& vset ) { create_Hexahedra_VSet( vset, skewed ); } },
        { "prisms",                 false, [skewed]( VSet<3U>& vset ) { create_Prism_VSet( vset, skewed ); } },
        { "pyramids",               false, [skewed]( VSet<3U>& vset ) { create_Pyramid_VSet( vset, skewed ); } },
        { "pyramids and hexahedra", false, [skewed]( VSet<3U>& vset ) { create_Pyramid_Hexa_VSet( vset, skewed ); } },
        // this mesh carries the variable 'element number', which the variables file of the test therefore defines
        { "prisms and hexahedra",   false, [skewed]( VSet<3U>& vset ) { create_Prism_Hexa_VSet( vset, skewed ); } } };

    const double round_off{ 1.0e-12 };
    for ( const auto& mesh : meshes )
      {
         // 1. prescribed divergence-free velocity field, oblique to the mesh: no mismatch
         {
           const bool prescribed_velocity{ true };
           const Result result( FluxMismatch( mesh.name, mesh.maker, prescribed_velocity ) );
           _test( result.inverted_elements == 0 );
           _test( result.interior_finite_volumes >= 8 );
           _test( result.smallest_throughflow > 0. );
           _test( result.largest_relative_mismatch <= round_off );
           _test( result.largest_difference <= round_off );
           _test( result.model_inflow > 0. );
           _test( fabs( result.model_outflow - result.model_inflow ) <= round_off * result.model_inflow );
         }

         // 2. velocity field computed from the finite-element pressure solution (EigenSolver)
         {
           const bool prescribed_velocity{ false };
           const Result result( FluxMismatch( mesh.name, mesh.maker, prescribed_velocity ) );
           _test( result.inverted_elements == 0 );
           _test( result.interior_finite_volumes >= 8 );
           _test( result.smallest_throughflow > 0. );
           _test( result.largest_difference <= round_off );

           // Darcy's law for the block: conductivity * pressure difference * cross section / length
           const double expected_flow{ ( 1.0e-12 / 1.0e-3 ) * ( 10. * 101325. ) * 9. / 3. };  // 3.03975e-3 m3/s
           if ( mesh.regular ) {
                // uniform pressure gradient: exact
                _test( result.largest_relative_mismatch <= 1.0e-9 );
                _test( fabs( result.model_inflow  - expected_flow ) <= 1.0e-9 * expected_flow );
                _test( fabs( result.model_outflow - expected_flow ) <= 1.0e-9 * expected_flow );
             }
           else {
                // Measured (Linux, gcc): largest relative mismatch 3.3e-2 for the hexahedra, which are displaced by up
                // to 20% of their size, and of the order of 1.0e-5 for the other meshes, which are displaced by 1.0e-4;
                // outflow - inflow 0.18% for the hexahedra. The displacements are random and may differ between platforms.
                _test( result.largest_relative_mismatch < 0.1 );
                _test( fabs( result.model_outflow - result.model_inflow ) <= 0.01 * result.model_inflow );
                _test( fabs( result.model_inflow - expected_flow ) <= 0.05 * expected_flow );
             }
         }
      }
 }



/**
    Integrates the velocity over the surfaces of the node-centred finite volumes of the given mesh.

    @param prescribed_velocity  true: uniform velocity ( 3, 7, 1 ) / sqrt(59);
                                false: Darcy velocity for a pressure difference of 10 atm between the left and the
                                right model boundary, permeability 1.0e-12 m2, viscosity 1.0e-3 Pa s
*/
FluxMismatch_Test::Result FluxMismatch_Test::FluxMismatch( const std::string& mesh_name,
                                                           const std::function<void(VSet<3U>&)>& mesh_maker,
                                                           bool prescribed_velocity )
 {
    VSet<3U>  mesh_container;
    mesh_maker( mesh_container );
    Model<3U>  model( mesh_container, "FluxMismatch_Test-variables.txt" );
    mesh_container.Erase();
    Region<3U>&  domain( model.Region("Model") );

    model.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "permeability", makeScalar(PLAIN,1.0e-12) );
    model.InputPropertyValue( "porosity", makeScalar(PLAIN,0.25) );
    model.InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "concentration", makeScalar(PLAIN,0.) );

    // -----------------------------------------------------------------------
    // 1. velocity field
    // -----------------------------------------------------------------------
    if ( prescribed_velocity ) {
         VectorVariable<3U> velocity( PLAIN, PLAIN, PLAIN, 3., 7., 1. );
         velocity /= velocity.Length();
         model.InputPropertyValue( "velocity", velocity );
      }
    else {
         // The pressure is fixed on the two faces of the block that are normal to x. The nodes are selected by their
         // position (the block has the side length 3 and nodes are displaced by less than 0.25), because not all
         // mesh makers flag the boundaries.
         const double pressure_difference{ 10. * 101325. };
         const csmp::Index  pressure_key( model.Database().StorageKey("fluid pressure") );
         for ( auto nit=domain.PerimeterNodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
              const double x{ (*nit)->Coordinate()[0] };
              if      ( x < 0.25 ) (*nit)->Store( pressure_key, makeScalar(DIRICH,0.) );
              else if ( x > 2.75 ) (*nit)->Store( pressure_key, makeScalar(DIRICH,pressure_difference) );
           }

         const double fluid_viscosity{ 1.0e-03 };
         ConstantFactor<3U,divides>  conductivity( model.Database(), "conductivity", "permeability", fluid_viscosity );
         model.Apply( conductivity );

         EigenSolver  solver; // direct solve: the mismatch must not reflect the stopping criterion of an iterative solver
         PDE_Integrator<3U,Element>       fluid_pressure( solver );
         NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
         NumIntegral_NT_rhsop_N_dV<3U>    source( model.Database(), "fluid volume source", "fluid pressure" );
         VelocityAndVolumeFlux<3U>        velocity( model, "conductivity", "porosity", "fluid pressure", false );
         fluid_pressure.Add( &conductance );
         fluid_pressure.Add( &source );
         fluid_pressure.AddPostProcess( &velocity );
         fluid_pressure.IntegrateOver( domain );
      }

    // -----------------------------------------------------------------------
    // 2. surface integration over the finite volumes with the transport scheme
    // -----------------------------------------------------------------------
    model.InstantiateFiniteVolumes();
    NodeCenteredFiniteVolumeTransport<3U>  advector( "Model", model, "porosity", "concentration", "velocity",
                                                     "nodal fluid volume source", false, false );
    advector.Divergence( "velocity", "nodal flux mismatch" );

    // -----------------------------------------------------------------------
    // 3. the same surface integration with the finite-volume interface of Element, and the throughflow
    // -----------------------------------------------------------------------
    domain.UpdateMemberIndexes();
    const csmp::Index  velocity_key( model.Database().StorageKey("velocity") );
    const csmp::Index  mismatch_key( model.Database().StorageKey("nodal flux mismatch") );
    vector<double>  mismatch( domain.Nodes(), 0. ), throughflow( domain.Nodes(), 0. );
    VectorVariable<3U>  velocity;
    for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
         (*eit)->Read( velocity_key, velocity );
         for ( uint32_t f{0U}; f<(*eit)->FV()->Facets(); ++f ) {
              const double flow{ (*eit)->ProjectionOnFacetNormal( f, velocity ) * (*eit)->FacetArea( f ) };
              const size_t inside{  (*eit)->N( (*eit)->FV()->InsideNode(f)  )->Idx() };
              const size_t outside{ (*eit)->N( (*eit)->FV()->OutsideNode(f) )->Idx() };
              mismatch[inside]     += flow;
              mismatch[outside]    -= flow;
              throughflow[inside]  += 0.5 * fabs( flow );
              throughflow[outside] += 0.5 * fabs( flow );
           }
      }

    // -----------------------------------------------------------------------
    // 4. evaluation for the finite volumes in the interior; those at the model boundary have in- or outflow
    // -----------------------------------------------------------------------
    Result result;
    for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit )
      if ( (*eit)->Volume() <= 0. ) ++result.inverted_elements; // node order at odds with the element numbering convention
    result.smallest_throughflow = numeric_limits<double>::max();
    for ( auto nit=domain.NodesBegin(); nit!=domain.PerimeterNodesBegin(); ++nit ) {
         const size_t j{ (*nit)->Idx() };
         ++result.interior_finite_volumes;
         result.smallest_throughflow      = min( result.smallest_throughflow, throughflow[j] );
         result.largest_relative_mismatch = max( result.largest_relative_mismatch,
                                                 fabs( (*nit)->Read( mismatch_key ) ) / throughflow[j] );
         result.largest_difference        = max( result.largest_difference,
                                                 fabs( (*nit)->Read( mismatch_key ) - mismatch[j] ) / throughflow[j] );
      }
    // flow across the model boundary: the net in- or outflow of the finite volumes that are truncated by it
    for ( auto nit=domain.PerimeterNodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
         const double net_outflow{ -(*nit)->Read( mismatch_key ) }; // what enters through the facets leaves across the boundary
         if ( net_outflow > 0. ) result.model_outflow += net_outflow;
         else                    result.model_inflow  -= net_outflow;
      }

    if ( verbose_ ) {
         cout <<"\nFluxMismatch_Test: "<< mesh_name <<", "<< ( prescribed_velocity ? "prescribed" : "computed" ) <<" velocity field"
              <<"\n   elements with a volume <= 0:                 "<< result.inverted_elements
              <<"\n   finite volumes in the interior:              "<< result.interior_finite_volumes
              <<"\n   largest mismatch relative to throughflow:    "<< result.largest_relative_mismatch
              <<"\n   largest difference Divergence() - own sum:   "<< result.largest_difference
              <<"\n   smallest throughflow [m3/s]:                 "<< result.smallest_throughflow
              <<"\n   model inflow, outflow [m3/s]:                "<< result.model_inflow <<", "<< result.model_outflow
              <<"\n   ( outflow - inflow ) / inflow:               "<< ( result.model_outflow - result.model_inflow ) / result.model_inflow
              << endl;
         // absolute values of the mismatch, zero at the boundary, for inspection
         for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
              const bool   interior{ nit < domain.PerimeterNodesBegin() };
              const double value{ interior ? fabs( (*nit)->Read( mismatch_key ) ) : 0. };
              (*nit)->Store( mismatch_key, makeScalar( (*nit)->Status( mismatch_key ), value ) );
           }
         string file_name( "FluxMismatch_Test-" + mesh_name + ( prescribed_velocity ? "-prescribed" : "-computed" ) );
         replace( file_name.begin(), file_name.end(), ' ', '_' );
         VTK_Interface<3U>  vtk_output;
         vtk_output.OutputDataToVTK( model, file_name.c_str(), "nodal flux mismatch", 0 );
      }
    return result;
 } // end FluxMismatch

} // namespace csmp
