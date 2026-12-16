// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "k_equiv_qfqm_Analysis3D.h"
#include "CSMP_definitions.h"

// the model
#include "Region.h"
#include "Boundary.h"
#include "Model.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#include "SAMG_Solver.h"
#endif
#include "LinearSolver.h"

// PDE integration
#include "SteadyStateDiffusor.h"
#include "NumIntegral_dNT_op_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"

// Interrelations
#include "ConstantFactor.h"

#include "Standard_IO_Handler.h"
#include "CSMP_highLevelUtilities.h"
#include "ModelTime.h"

// Analysis
#include "VTK_Interface.h"
#include "VTU_Interface.h"
#include "StatisticalAnalyzer.h"
#include "RegionMonitor.h"
// to analyze boundary fluxes in this linear model
#include "StencilProcessor.h"
#include "NodeCenteredFiniteVolumeTransport.h"
#include "PDE_Integrator.h"
#include "Interrelation.h"
#include "Exception.h"
#include "ErrorHandler.h"

#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>

using namespace std;

namespace csmp {

  void computeApertureDistribution( Model<3U>&, const char* region_name );

  template<uint32_t dim>
  void analyzeSensitivity( Model<dim>& sg, const char* group, Standard_IO_Handler& io,
                           Interrelation<dim>& itr, PDE_Integrator<dim,Element>& algo );

namespace {

void printSpecifications()
{
cout <<"Determination of equivalent permeability through flow-based upscaling and\
calculation of fracture - matrix flux ratio (Nelson's 'excess permeability' of NFRs)\
\n\nInput:  box-shaped CSMP model with target fracture apertures expressed in terms of the 'thickness'\
of lower-dimensional fracture elements (surfaces in this 3D model):\
\
\n\n - fractures / fracture sets must be identified by the string 'FRAC' or 'SET' in their names\
\n\n - rock matrix must contain 'MATRIX' in their names\
\n\n - principal directions of permeability should be aligned with the coordinate axes of the model\
\n\n - matrix and fracture permeabilities must be scalars\
\n\n - thickness must be defined on all elements; volumetric ones must have value of 1\
\n\n - variables needed: 'thickness', 'permeability', 'porosity', 'transmissivity', 'velocity', 'pore velocity', 'volume flux'\
\
\n\n Approach: LFEM, flux integration using FVM\
\
\n\n Setup of virtual flow experiment: pressure - pressure, steady-state\
\
\n\n Output: diagonal values of k_equiv, fracture flux qf, matrix flux qm and qf/qm ratio\
\
(formerly CSP FRACTURE - MATRIX SINGLE PHASE FLOW ANALYZER)\
\
\n tested: O.K. SKM 22/7/2006\
\n revised by SKM 30/10/2013";
}


/**
   If the side boundaries of the model have defects, the permeability calculation becomes inaccurate.
   This methods detect this and reports boundaries and locations of spurious nodes.
   
   Assumption: the model is box-shaped. The nodes of each of the boundaries LEFT, RIGHT, BOTTOM, TOP, BACK, FRONT
   must lie on the corresponding plane of the model's bounding box: a node deviating by more than
   relative_tolerance * (largest extent of the boundary) is a defect. Other and empty boundaries are not checked.
   (Same criterion as DFM_PermeabilityAndFluxRatioAnalyzer::DetectOutOfPlaneNodesAtBoxBoundaries.)
   
   @test O.K. SKM 1/11/2013
*/
bool detectOutOfPlaneNodesAtBoxBoundaries( const Model<3U>& model, const char* model_name, double relative_tolerance )
 {
    bool with_boundary_defects(false);
    VTU_Interface<3U>  vtu_output( model, "box_boundary_defects" );
    Point<3U> model_min, model_max;
    model.MinMaxCoordinates( model_min, model_max );
   
    for ( auto bit=model.BoundariesBegin(); bit!=model.BoundariesEnd(); bit++ )
      {
         const BOX_BOUNDARY side = parseBoundary( (*bit).first );
         if ( side != LEFT && side != RIGHT && side != BOTTOM && side != TOP && side != BACK && side != FRONT ) continue;
         if ( (*bit).second.NodesBegin() == (*bit).second.NodesEnd() ) continue;
         vector<double> nrml;
         Box().UnitNormalTo( side, 3U, nrml );
         uint32_t axis{0U};
         for ( uint32_t d{0U}; d<3U; ++d ) if ( fabs(nrml[d]) > 0.5 ) axis = d;
         const double plane = ( nrml[axis] > 0. ) ? model_max[axis] : model_min[axis];

         // true bounding box of the boundary nodes and their maximum distance from the box plane
         Point<3U> bmin( (*(*bit).second.NodesBegin())->Coordinate() ), bmax( bmin );
         double max_deviation{0.};
         for ( auto it=(*bit).second.NodesBegin(); it!=(*bit).second.NodesEnd(); ++it ) {
              const Point<3U>& xyz = (*it)->Coordinate();
              for ( uint32_t d{0U}; d<3U; ++d ) {
                   bmin[d] = std::min( bmin[d], xyz[d] );
                   bmax[d] = std::max( bmax[d], xyz[d] );
                }
              max_deviation = std::max( max_deviation, fabs(xyz[axis] - plane) );
           }
         const double extent = std::max( std::max( bmax[0]-bmin[0], bmax[1]-bmin[1] ), bmax[2]-bmin[2] );
         if ( max_deviation > relative_tolerance * extent ) {
              with_boundary_defects = true;
              cout <<"\ndetectOutOfPlaneNodesAtBoxBoundaries: Problem: nodes of boundary "<< (*bit).first;
              cout <<" deviate by up to "<< max_deviation <<" m from the bounding-box plane at coordinate "<< plane;
              cout <<"; bounding box dimensions of boundary:\n\t";
              cout << bmax[0]-bmin[0] <<"  "<< bmax[1]-bmin[1] <<"  "<< bmax[2]-bmin[2] << endl;
              vtu_output.OutputDataToVTU( model_name, "fluid pressure", (*bit).second, static_cast<size_t>(0) );
           }
      }
   
   return with_boundary_defects;

 } // end detectOutOfPlaneNodesAtBoxBoundaries




/**
    Computes the fraction of the total pore space that is occupied by fractures:
    Vf / (Vm + Vf) with the fracture pore volume Vf (area x aperture x porosity of the lower-dimensional fractures)
    and the matrix pore volume Vm (as in DFM_PermeabilityAndFluxRatioAnalyzer::FractureMatrixVoidRatio).
*/
double fractureMatrixVoidRatio( const Model<3U>& sg, const char* matrix_region, const char* fracture_region )
 {
    const Region<3U>&  fgref(sg.Region(fracture_region));
    const Region<3U>&  mgref(sg.Region(matrix_region));
    
    const csmp::Index phi_key = sg.Database().StorageKey("porosity");
    double matrix_pore_volume(0.);
    for ( auto eit=mgref.CellsBegin(); eit!=mgref.CellsEnd(); ++eit )
      matrix_pore_volume +=  (*eit)->Volume() * (*eit)->Read( phi_key );
      
    const csmp::Index thi_key = sg.Database().StorageKey("thickness");
    double fracture_pore_volume(0.);
    for ( auto eit=fgref.CellsBegin(); eit!=fgref.CellsEnd(); ++eit )
      fracture_pore_volume += (*eit)->Volume() * (*eit)->Read( thi_key) * (*eit)->Read( phi_key );

    const double total_pore_volume = matrix_pore_volume + fracture_pore_volume;
    return ( total_pore_volume > 0. ) ? fracture_pore_volume / total_pore_volume : 0.;

} // end fractureMatrixVoidRatio



/// fracture pore volume: area x aperture ('thickness') x porosity of the lower-dimensional fracture elements
double fracturePoreVolume( const Model<3U>& sg, const char* fracture_region )
 {
    const Region<3U>&  fgref(sg.Region(fracture_region));
    const csmp::Index  phi_key = sg.Database().StorageKey("porosity");
    const csmp::Index  thi_key = sg.Database().StorageKey("thickness");
    double fracture_pore_volume(0.);
    for ( auto eit=fgref.CellsBegin(); eit!=fgref.CellsEnd(); ++eit )
      fracture_pore_volume += (*eit)->Volume() * (*eit)->Read( thi_key) * (*eit)->Read( phi_key );
    return fracture_pore_volume;
 }



/// the single-valued permeability of the matrix region; throws if the matrix permeability is not homogeneous
double matrixPermeability( const Model<3U>& sg, const char* matrix_region )
 {
    double   matrix_k1, matrix_k2;
    sg.Region(matrix_region).MinMaxOf( "permeability", matrix_k1, matrix_k2 );
    if ( matrix_k1 != matrix_k2 )
      throw csmp::Exception( ERROR, "k_equiv_qfqm_Analysis3D",
                             "calculation not possible, 'rock matrix' has a range of permeability values." );
    return matrix_k1;
 }

 

/** Matrix flux qm: contribution of the matrix to the total flux for the given far-field fluid pressure gradient

    qm = A (k_matrix / mu) |grad p|

    @attention it is assumed that the fractures make a negligible contribution to the flow cross-sectional area,
    and that the matrix has a single isotropic permeability.
    
    @test refactored by SKM 2/11/2013: introduced thickness attribute to capture fracture aperture.
*/
double matrixFlux( double matrix_k, double fluid_viscosity, double grad_pf, double xsect_area )
 {
    return xsect_area * (matrix_k / fluid_viscosity) * fabs(grad_pf);
 }



/**
     Compute matrix permeability that the matrix would need to have to carry the same amount of flow
     as the fractures: k = qf mu / (A |grad p|) = k_equiv - k_matrix. Returns 0 if the fractures carry no flow.

     The matrix flux is the same as for qf/qm, i.e. over the full cross-section A (the fracture volume is negligible;
     the former reduction of the matrix flux by the volume fraction of the fractures was inconsistent with qm and,
     e.g. for fractures with the matrix permeability, doubled the result).
     
     @attention Method works only for a homogeneous isotropic matrix domain.
*/
double equivalentMatrixPermeability( double fracture_flux, double fluid_viscosity, double grad_pf, double xsect_area )
 {
    if ( fracture_flux <= 0. ) return 0.;
    return fracture_flux * fluid_viscosity / ( fabs(grad_pf) * xsect_area );

} // end equivalentMatrixPermeability                           




/**
    Darcy velocity v = -T grad p with the transmissivity T = k * thickness / mu (velocity is thickness-weighted for
    lower-dimensional elements), scalar volume flux |v| and pore velocity v / (porosity * thickness)
    (set to zero where there is no pore space).
*/
void computeVelocityAndVolumeFlux( Model<3U>& model, const char* region )
{
   Region<3U>&  ref(model.Region(region));
   const csmp::Index pf_key  = model.Database().StorageKey("fluid pressure");
   const csmp::Index T_key   = model.Database().StorageKey("transmissivity");
   const csmp::Index phi_key = model.Database().StorageKey("porosity");
   const csmp::Index thi_key = model.Database().StorageKey("thickness");
   const csmp::Index vD_key  = model.Database().StorageKey("velocity");
   const csmp::Index vi_key  = model.Database().StorageKey("pore velocity");
   const csmp::Index vf_key  = model.Database().StorageKey("volume flux");
   VectorVariable<3U>   velo;
   DenseMatrix<DM_MIN>  DERIV;
   size_t               without_pore_space{0U};
  
   for ( auto it=ref.CellsBegin(); it!=ref.CellsEnd(); ++it )
      {
         // computing the total velocity: vt = -T grad P
         // (taking into account the thickness attribute of 2D elements)
         const double T = (*it)->Read( T_key );
         velo = 0.;
         (*it)->dN_AtBaryCenter( DERIV, 1U );
         for ( uint32_t i=0U; i<(*it)->Nodes(); i++ ) {
              double pf = (*it)->N(i)->Read( pf_key );
              velo(0)  += pf  * -DERIV(0,i) * T;
              velo(1)  += pf  * -DERIV(1,i) * T;
              velo(2)  += pf  * -DERIV(2,i) * T;
           }
        
         // storing the computed velocity (checking the variable status flags)
         (*it)->Store( vD_key, velo );
        
         // storing the computed velocity (checking the variable status flags)
         const double volume_flux = velo.Length();
         (*it)->Store( vf_key, makeScalar(PLAIN,volume_flux) );
        
         // pore velocity
         const double pore_space = (*it)->Read( phi_key ) * (*it)->Read( thi_key );
         if ( pore_space > 0. ) velo /= pore_space;
         else {
              velo = 0.;
              ++without_pore_space;
           }
         (*it)->Store( vi_key, velo );
      }
   if ( without_pore_space > 0U )
     ErrorHandler::Instance().Note( WARNING, "k_equiv_qfqm_Analysis3D", to_string(without_pore_space)
                                    + " elements have zero porosity * thickness: their pore velocity was set to zero." );

} // end computeVelocityAndVolumeFlux


/// qf/qm as text: infinity means that the matrix carries no flow
string fluxRatioText( double ratio )
{
    if ( std::isinf(ratio) ) return "inf (the matrix carries no flow)";
    ostringstream oss;
    oss << ratio;
    return oss.str();
}

} // end anonymous namespace




/**
    fracture - matrix equivalent permeability analysis (see k_equiv_qfqm_Analysis3D.h)
    
    @attention: regions must consist out of discontiguous fracture subregions that
    do not include multiple sets.
    
    @attention: for lower-dimensional elements fracture aperture must an attribute stored
                in the variable called 'thickness'

    @attention  If there are bumps in the boundaries, then the calculation will not be correct; this is reported.

*/
int k_equiv_qfqm_Analysis3D( const char* model_name, bool with_vtk_output )
{ 
  double&  model_time( ModelTime::Instance().modelTime );
  ErrorHandler&  csmp_error( ErrorHandler::Instance() );

  cout <<"\n\nCSMP++ FRACTURE - MATRIX EQUIVALENT PERMEABILITY & FRACTURE-MATRIX FLUX RATIO ANALYZER"<< endl;
  printSpecifications();

  Standard_IO_Handler    stdio( model_name );
  csmp::Model<3U>        model(string{model_name});
  Region<3U>&            sgref(model.Region("Model"));
  const double         model_volume(sgref.Volume()),
                         pore_volume(sgref.Volume(true));
  printModelDimensions( model );
  cout <<"\nk_equiv_qfqm_Analysis3D: model volume: "<< model_volume <<" and pore volume: "<< pore_volume << endl;
  cout <<"\nk_equiv_qfqm_Analysis3D: model contains the unique regions: ";
  for ( Model<3>::regionConstIterator rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); rit++ )
    cout << (*rit).first <<"  ";
  cout <<"\n\n";

  // screening for surface bumps greater than 1% of the model dimensions
  if ( detectOutOfPlaneNodesAtBoxBoundaries( model, model_name, 0.01 ) )
    throw csmp::Exception( FATAL_ERROR, "k_equiv_qfqm_Analysis3D:", "model boundaries contain irregularities; check model before continuing." );

// ------------------------------------------------------------------------------------
// 1. Establishing initial & essential conditions for testing
// ------------------------------------------------------------------------------------
  // fluid volume source
  model.InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.) );

// hydrostatic fluid pressure gradient (g x rho_water) 
  const double farfield_pf_gradient(9806.65);
  
  list<string> integral_properties;  integral_properties.push_back("volume flux");
  list<string> range_properties;     range_properties.push_back("fluid pressure");

  RegionMonitor<3U>  monitor( model, integral_properties, range_properties );

// --------------------------------------------------------------------------------------
// 2. Combine configuration-file defined fracture sets into the region 'fractures'
// --------------------------------------------------------------------------------------
// tested:
  bool         with_matrix(false), with_fractures(false);
  set<string>  fracture_regions, matrix_regions;
  double     fracture_area(0.);
  // looping over all the unique regions that contain fractures and or matrix and combining thee
  for ( Model<3>::regionConstIterator rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); rit++ )
    {
       // if the region name contains 'FRACTURE' it is pooled into an non-unique region 'fractures'
       if ( (*rit).first.find("FRAC") != std::string::npos || (*rit).first.find("SET") != std::string::npos) {
            // recording the region name
            fracture_regions.insert((*rit).first);
            fracture_area += (*rit).second.Volume();
            if ( with_fractures == false ) {
                 model.CopyRegion( (*rit).first.c_str(), "fractures" );
                 with_fractures = true;
              }
            else model.AssimilateRegion( (*rit).first.c_str(), "fractures" );
         }
       // same for matrix
       if ( (*rit).first.find("MATRIX") != std::string::npos ) {
            // recording the region name
            matrix_regions.insert((*rit).first);
            if ( with_matrix == false ) {
                 model.CopyRegion( (*rit).first.c_str(), "matrix" );
                 with_matrix = true;
              }
            else model.AssimilateRegion( (*rit).first.c_str(), "matrix" );
         }
    }
  
  if ( fracture_regions.empty() )
    throw csmp::Exception( FATAL_ERROR, "k_equiv_qfqm_Analysis3D", "there is no region tagged 'FRACTURE' or 'SET' in the model; quitting.");

  if ( matrix_regions.empty() )
    throw csmp::Exception( FATAL_ERROR, "k_equiv_qfqm_Analysis3D", "there is no region tagged 'MATRIX' in the model; quitting.");
  
  if ( matrix_regions.size() > 1 ) {
       cout <<"\nk_equiv_qfqm_Analysis3D: Model contains multiple matrix regions: ";
       for ( set<string>::const_iterator it=matrix_regions.begin(); it!=matrix_regions.end(); it++ )
         cout << (*it) <<" ";
       cout <<"\n\n";
       throw csmp::Exception( ERROR, "k_equiv_qfqm_Analysis3D", "unfortunately, this tool can only handle single-valued matrix permeability");
    }
  const double matrix_k = matrixPermeability( model, "matrix" );

  // fracture properties per unit bulk volume (P32 is one-sided: fracture area / bulk volume)
  const double fracture_void_ratio      = fractureMatrixVoidRatio( model, "matrix", "fractures" );
  const double fracture_porosity        = fracturePoreVolume( model, "fractures" ) / model_volume;
  const double P32                      = fracture_area / model_volume;
  const double specific_interface_area  = 2. * fracture_area / model_volume;
  cout <<"\n\nk_equiv_qfqm_Analysis3D: Model has a fracture-matrix interface area, Af of: ";
  cout << fracture_area * 2. <<" (m2), and has a P32 of: "<< P32 <<"\n\n";
  cout <<"\n\nk_equiv_qfqm_Analysis3D: fraction of void space due to fractures: "<< fracture_void_ratio <<"\n\n";



// ------------------------------------------------------------------------------------
// 3. Calculating transmissivity T = k * thickness / mu
//    (thickness attribute is used to scale lower dimensional fractures)
// ------------------------------------------------------------------------------------
  VTK_Interface<3U>  vtk_output;
  if ( with_vtk_output ) vtk_output.OutputDataToVTK( model, "permeability", "permeability", 0 );
// tested:
  const csmp::Index k_key   = model.Database().StorageKey("permeability");
  const csmp::Index T_key   = model.Database().StorageKey("transmissivity");
  const csmp::Index thi_key = model.Database().StorageKey("thickness");
  printRangeOfVariable( model, stdio, "permeability" );
  printRangeOfVariable( model, stdio, "thickness" );
  cout <<"\nNote: 'thickness' here refers to 'fracture aperture'\n\n";
  const double  fluid_viscosity(1.6e-3); // Pa s
  for ( auto it=sgref.CellsBegin(); it!=sgref.CellsEnd(); it++ ) {
        const double T = ((*it)->Read(k_key) * (*it)->Read(thi_key)) / fluid_viscosity;
       (*it)->Store( T_key, makeScalar(PLAIN,T) );
    }
  printRangeOfVariable( model, stdio, "transmissivity" );




// ------------------------------------------------------------------------------------
// 4. Steady-state fluid pressure algorithm [K]{p} = {Q}
// ------------------------------------------------------------------------------------
  SteadyStateDiffusor<3U,Element>  fluid_pressure( model, "transmissivity", "fluid pressure", "fluid volume source" );

  // SAMG settings; with PETSc, SteadyStateDiffusor::AdjustSolverSettings() selects CG + GAMG
#ifdef CSMP_WITH_SAMG_SOLVER
  const bool verbose(false);
  // targeting SAMG DLL 1 for this pressure solver
  fluid_pressure.GetSolverSettings().SetSolverInstance(1);
  // iout
  fluid_pressure.GetSolverSettings().Set_iout1( 0 );
  fluid_pressure.GetSolverSettings().Set_iout2( 0 );
  if ( !verbose ) fluid_pressure.GetSolverSettings().Set_idmp( -1 );
  // one-time solver set-up: nothing is remembered for next try
  fluid_pressure.GetSolverSettings().Set_iswit(5); 
  // SAMG solution criteria
  fluid_pressure.GetSolverSettings().Set_eps(0.); // absolute criterion
  // Pre-adjust SAMG coarse matrix size relative to original size, based on solver output
  fluid_pressure.GetSolverSettings().Set_a_cmplx(2);
  // Pre-adjust SAMG mesh complexity, based on solver output
  fluid_pressure.GetSolverSettings().Set_g_cmplx(1.5);
  fluid_pressure.GetSolverSettings().Set_w_avrge(2);

#ifdef SAMG_OUTPUT_TO_FILE
  // trigger output to file
  fluid_pressure.GetSolverSettings().Set_idmp( 8 );
  // // define SAMG file output format for reduced file size, idmp > 1 is required
  fluid_pressure.GetSolverSettings().Set_ioform( "f" );
  // set filename for SAMG file output other than default "level", idmp > 1 is required
  fluid_pressure.GetSolverSettings().Set_filnam_dump( "ReservoirSimulator_steady_state_p" );
#endif
#endif // CSMP_WITH_SAMG_SOLVER



// ------------------------------------------------------------------------------------
// 5. Analysis of results (analyser is used in loop below)
// ------------------------------------------------------------------------------------
  StatisticalAnalyzer<3U>                                     flux_histogram( model );
  vector<pair<double,double> >                            bins;
  map<string,pair<vector<pair<double,double> >,size_t> >  results;
  // the histogram bins are optional: without the file 'flux_histogram.bins' no volume flux histograms are written
  if ( ifstream("flux_histogram.bins").good() )
    flux_histogram.DefineBins( "flux_histogram.bins", bins );
  else
    csmp_error.Note( WARNING, "k_equiv_qfqm_Analysis3D",
                     "file 'flux_histogram.bins' not found in the working directory: no volume flux histograms are written." );
            
  

// ------------------------------------------------------------------------------------
// 6. Loop over the three coordinate directions (0=x, 1=y, 2=z)
// ------------------------------------------------------------------------------------
  vector<double>  k_equivalent(3), total_flux(3), matrix_flux(3), fracture_flux(3), flux_ratio(3), matrix_permeability(3);
  const double  pmin(0.);
  string    monitor_file(model_name);
  monitor_file += "-monitored-regions";

  // single-phase solute advection-ONLY constructor, 1st-order method (needs the finite-volume stencils)
  model.InstantiateFiniteVolumes();
  NodeCenteredFiniteVolumeTransport<3U>  advector( "Model", model,
                                                   "porosity", "fluid pressure", "velocity",
                                                   "nodal fluid volume source", false, false, "thickness" );
                
  // cross-sectional areas normal to the direction of flow
  Point<3U>  min_xyx, max_xyz;
  sgref.MinMaxCoordinates( min_xyx, max_xyz );
  double xsec_area(0.);
 
  // x, y, and z direction
  for ( unsigned int i=0U; i<3U; i++ ) {
    // releasing any pre-assigned boundary conditions
    sgref.ChangePropertyStatus( "fluid pressure", PLAIN, COMPLETE );
	  // calculate fluid pressure in x direction
	  if ( i == 0 ) {
	       cout << "\n\n\nk_equiv_qfqm_Analysis3D: Computing 'fluid pressure' and 'velocity' in x-direction" << endl;
	       const double pmax = farfield_pf_gradient * fabs(max_xyz[0] - min_xyx[0]);
	       xsec_area = (max_xyz[1] - min_xyx[1]) * (max_xyz[2] - min_xyx[2]);
	       model.InputBoundaryValue( LEFT, "fluid pressure", makeScalar(DIRICH, pmax) );
	       model.InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH, pmin) );
	    }
	  // calculate fluid pressure in y direction
	  else if ( i == 1 ) {
	       cout << "\n\n\nk_equiv_qfqm_Analysis3D: Computing 'fluid pressure' and 'velocity' in y-direction" << endl;
	       const double pmax = farfield_pf_gradient * fabs(max_xyz[1] - min_xyx[1]);
	       xsec_area = (max_xyz[0] - min_xyx[0]) * (max_xyz[2] - min_xyx[2]);
	       model.InputBoundaryValue( BOTTOM,  "fluid pressure", makeScalar(DIRICH, pmax) );
	       model.InputBoundaryValue( TOP,     "fluid pressure", makeScalar(DIRICH, pmin) );
	    }
	  // calculate fluid pressure in z direction
	  else if ( i == 2 ) {
	       cout << "\n\n\nk_equiv_qfqm_Analysis3D: Computing 'fluid pressure' and 'velocity' in z-direction" << endl;
	       const double pmax = farfield_pf_gradient * fabs(max_xyz[2] - min_xyx[2]);
	       xsec_area = (max_xyz[0] - min_xyx[0]) * (max_xyz[1] - min_xyx[1]);
	       model.InputBoundaryValue( FRONT,  "fluid pressure", makeScalar(DIRICH, pmax) );
	       model.InputBoundaryValue( BACK,   "fluid pressure", makeScalar(DIRICH, pmin) );
	    }

	  // fluid pressure and velocity calculation
	  // ComputeSteadyState applies the solver settings for diffusion (CG + GAMG with PETSc), needed for high
	  // fracture-matrix transmissivity contrasts
	  fluid_pressure.ComputeSteadyState( sgref );
    computeVelocityAndVolumeFlux( model, "Model" );
	  printRangeOfVariable( model, stdio, "fluid pressure" );
	  printRangeOfVariable( model, stdio, "velocity" );

      if ( with_vtk_output ) {
           // dependent variable ranges in groups
           for ( map<string,Region<3U> >::const_iterator 
                 grit=model.RegionsBegin(); grit!=model.RegionsEnd(); grit++ ) {
                  printRangeOfVariable( model, stdio,(*grit).first.c_str(),  "fluid pressure" );
                  printRangeOfVariable( model, stdio, (*grit).first.c_str(), "velocity" );
                  printRangeOfVariable( model, stdio, (*grit).first.c_str(), "volume flux" );
                // output results for visualization using VTK
                vtk_output.OutputDataToVTK( model, (*grit).first.c_str(), "fluid-pressure", "fluid pressure", static_cast<size_t>(i), true );
                vtk_output.OutputDataToVTK( model, (*grit).first.c_str(), "velocity",  "velocity", static_cast<size_t>(i), true );
                vtk_output.OutputDataToVTK( model, (*grit).first.c_str(), "volume-flux", "volume flux", static_cast<size_t>(i), true );
             }
           // output results for visualization using VTK
           vtk_output.OutputDataToVTK( model, "permeability",   "permeability",    static_cast<size_t>(i), true );
           vtk_output.OutputDataToVTK( model, "velocity",       "velocity",        static_cast<size_t>(i), true );
           vtk_output.OutputDataToVTK( model, "fluid-pressure", "fluid pressure",  static_cast<size_t>(i), true );
        }
        
	  // monitor the group properties
	  monitor.ScalarPropertyIntegrals( model, model_time );
	  monitor.ScalarPropertyRanges( model, model_time );
	  if ( i == 0 )      monitor.Out( (monitor_file + "-x").c_str() );
	  else if ( i == 1 ) monitor.Out( (monitor_file + "-y").c_str() );
	  else               monitor.Out( (monitor_file + "-z").c_str() );
	  
	  // total flux q through the model from the finite-volume fluxes across the Dirichlet (in- and outflow) boundaries
	  double inflow, outflow;
	  advector.BoundaryFluxes( inflow, outflow, true, false, "no advected variable", "fluid pressure", PLAIN );
	  total_flux[i] = ( fabs(inflow) + fabs(outflow) ) / 2.;
	  if ( total_flux[i] > 0. && fabs(fabs(inflow) - fabs(outflow)) > 0.03 * total_flux[i] ) {
	       cerr <<"\ninflux versus outflux: "<< inflow <<" vs. "<< outflow <<" m3/s.";
	       csmp_error.Note( ERROR, "k_equiv_qfqm_Analysis3D", "in- and outflux differ by more than 3%; check integrity of boundary mesh." );
	    }
	  cout <<"\nk_equiv_qfqm_Analysis3D: total and specific cross-sectional flux through model: "<< total_flux[i];
	  cout <<", "<< total_flux[i] / xsec_area << endl;
	  // effective permeability
	  k_equivalent[i]  = total_flux[i] * fluid_viscosity / ( farfield_pf_gradient * xsec_area );
	  
	  if ( !bins.empty() ) {
	  flux_histogram.RegionPropertyHistograms( "volume flux", bins, results );
	  if      ( i == 0 ) flux_histogram.OutputRegionPropertyAbundancePolygonsMaple( "volume-flux-x", bins, results, true ); 
	  else if ( i == 1 ) flux_histogram.OutputRegionPropertyAbundancePolygonsMaple( "volume-flux-y", bins, results, true ); 
	  else               flux_histogram.OutputRegionPropertyAbundancePolygonsMaple( "volume-flux-z", bins, results, true ); 
	  }
	  

	// ------------------------------------------------------------------------------------
	// 7. the fracture flux qf and the matrix flux qm and their ratio qf/qm
	// ------------------------------------------------------------------------------------
	  matrix_flux[i]   = matrixFlux( matrix_k, fluid_viscosity, farfield_pf_gradient, xsec_area );
	  // fractures cannot reduce the total flux: a smaller total flux is a numerical error (see the in-/outflux check)
	  fracture_flux[i] = std::max( 0., total_flux[i] - matrix_flux[i] );
	  if ( matrix_flux[i] > 0. )        flux_ratio[i] = fracture_flux[i] / matrix_flux[i];
	  else if ( fracture_flux[i] > 0. ) flux_ratio[i] = numeric_limits<double>::infinity();
	  else                              flux_ratio[i] = 0.;

	  matrix_permeability[i] = equivalentMatrixPermeability( fracture_flux[i], fluid_viscosity, farfield_pf_gradient, xsec_area );
  } // end of loop over three coordinate directions
  
  
  // display effective properties to screen and write them to a file
  cout <<"\nk_equiv_qfqm_Analysis3D: The permeability range of the model was:"<< endl;
  printRangeOfVariable( model, stdio, "permeability" );

  ostringstream oss;
  const char* const direction[3] = { "x", "y", "z" };
  oss <<"\nk_equiv_qfqm_Analysis3D: model '"<< model_name <<"'";
  oss <<"\n\tP32 (one-sided fracture area / bulk volume): "<< P32 <<" (1/m)";
  oss <<"\n\tspecific fracture-matrix interface area (2 x fracture area / bulk volume; FractureMatrixUpscaled 'specific_fracture_matrix_interface_area'): "
      << specific_interface_area <<" (1/m)";
  oss <<"\n\tfracture porosity (fracture pore volume / bulk volume; FractureMatrixUpscaled 'phi_fracture'): "<< fracture_porosity;
  oss <<"\n\tfraction of void space due to fractures: "<< fracture_void_ratio;
  oss <<"\n\tmatrix permeability: "<< matrix_k <<" (m2), fluid viscosity: "<< fluid_viscosity <<" (Pa s), pressure gradient: "
      << farfield_pf_gradient <<" (Pa/m)\n";

  oss <<"\nk_equiv_qfqm_Analysis3D: The equivalent (flow-based upscaling derived) permeability [m2] of the model is: ";
  for ( size_t i=0; i<3; ++i ) oss <<"\nin the "<< direction[i] <<"-direction: " << k_equivalent[i];
  oss << endl;

  oss <<"\nk_equiv_qfqm_Analysis3D: Volume fluxes through the model [m3/s]: total q, matrix qm, cross-sectional fracture flux qf = q - qm: ";
  for ( size_t i=0; i<3; ++i )
    oss <<"\nin the "<< direction[i] <<"-direction: q = " << total_flux[i] <<", qm = "<< matrix_flux[i] <<", qf = "<< fracture_flux[i];
  oss << endl;

  oss <<"\nk_equiv_qfqm_Analysis3D: Fracture-matrix flux ratio qf/qm (input 'qfqm_ratio' of FractureMatrixUpscaled): ";
  for ( size_t i=0; i<3; ++i ) oss <<"\nin the "<< direction[i] <<"-direction: " << fluxRatioText( flux_ratio[i] );
  oss << endl;

  oss <<"\nk_equiv_qfqm_Analysis3D: The matrix would need to have a permeability of ";
  for ( size_t i=0; i<3; ++i ) oss <<"\nin the "<< direction[i] <<"-direction: " << matrix_permeability[i];
  oss <<"\nm2 in order to carry the same amount of flow as the fractures."<< endl;

  cout << oss.str();

  const string effective_properties_file_name = string(model_name) + "-k_equiv_qfqm-properties.text";
  ofstream  ofs( effective_properties_file_name.c_str(), ios::out|ios::trunc );
  if ( ofs ) ofs << oss.str();
  else csmp_error.Note( ERROR, "k_equiv_qfqm_Analysis3D", "cannot open file '" + effective_properties_file_name + "'" );
  
  cout <<"\nk_equiv_qfqm_Analysis3D: results written to '"<< effective_properties_file_name <<"'. That's it..."<< endl;
  return 0;
  
} // end k_equiv_qfqm_Analysis3D




/**
    compares how much flow you actually get as compared to a prediction
    based on average permeabilty: the user enters new permeabilities for the group (a negative value or the end of
    input ends the loop).
*/
template<uint32_t dim>
void  analyzeSensitivity( Model<dim>& sg, const char* group, Standard_IO_Handler& io, 
                          Interrelation<dim>& itr, PDE_Integrator<dim,Element>& algo )
 {
    for ( ;; ) {
          Region<dim>&  gref(sg.Region(group));
          double average_k = gref.Average( "permeability" ); 
          cout <<"\nanalyze_sensitivity: Current average permeability, k = "<< average_k;
          cout <<"; enter new k value (-1. to break loop): ";
          double perm;
          if ( !(cin >> perm) ) {
               if ( cin.eof() ) return;
               cin.clear();
               cin.ignore( numeric_limits<streamsize>::max(), '\n' );
               continue;
            }
          if ( perm < 0. ) return;
          gref.InputPropertyValue( "permeability", makeScalar(PLAIN,perm), COMPLETE );
          sg.Apply( itr );
          sg.Apply( algo );
          printRangeOfVariable( sg, io, group, "fluid pressure" );
          printRangeOfVariable( sg, io, group, "velocity" );
          printRangeOfVariable( sg, io, group, "volume flux" );
      }
 }
 
template
void  analyzeSensitivity( Model<2U>&, const char*, Standard_IO_Handler&, 
                          Interrelation<2U>&, PDE_Integrator<2U,Element>& );
template
void  analyzeSensitivity( Model<3U>&, const char*, Standard_IO_Handler&, 
                          Interrelation<3U>&, PDE_Integrator<3U,Element>& );
 
 
 


/** 
    WHO ???          works only for Surface element types

    Solves a Poisson problem in the (fracture) region: unit 'permeability' (which overwrites the region's
    permeability), uniform 'fluid volume source' of 0.001 and 'fluid pressure' = 0 on the region's perimeter.
    The result, an aperture-like profile that is zero at the fracture tips, is stored in 'fluid pressure'.
*/
void computeApertureDistribution( Model<3U>& sg, const char* groupname )
 {
    const ScalarVariable  bc(DIRICH,0.), perm(PLAIN, 1.), src(PLAIN, 0.001);
    Region<3U>&   gref(sg.Region(groupname));
    
    // 1. boundary conditions 
    gref.InputPropertyValue( "fluid pressure", bc, PERIMETER );
    gref.ChangePropertyStatus( "fluid pressure", DIRICH, PERIMETER );
    // an inflating source term
    gref.InputPropertyValue( "permeability",       perm, COMPLETE );
    gref.InputPropertyValue( "fluid volume source", src, COMPLETE );
    // 2. the computation (IntegrateOver assembles and solves the system)
    CSMP_DEFAULT_LINEAR_SOLVER  solver;
    PDE_Integrator<3U,Element>  aperture( solver );

    NumIntegral_dNT_op_dN_dV<3U>  conductance( sg.Database(), "permeability",   "fluid pressure", "fluid pressure" );
    NumIntegral_NT_rhsop_N_dV<3U> source( sg.Database(), "fluid volume source", "fluid pressure" );
    aperture.Add( &conductance );
    aperture.Add( &source );
    aperture.IntegrateOver( gref );
 
 } // end computeApertureDistribution



} // end namespace csmp
