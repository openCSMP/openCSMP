// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Geothermal_Example.h"
#include "Geothermal_Example_TOUGH_data.h"   // embedded TOUGH reference temperatures

#include "ModelTime.h"
#include "GlobalVerbose.h"
#include "Model.h"
#include "Boundary.h"
#include "VTU_Interface.h"
#include "ANSYS_Model2D.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Solver.h"
#else
#include "LinearSolver.h"
#endif

#include "CSMP_highLevelUtilities.h"
#include "ComputationalSettings.h"

// finite volumes 
#include "ExplicitMassBasedTransport.h"
#include "MassBasedStencilProcessor.h"

// finite elements
#include "PDE_Integrator.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_lhsop_N_dV.h"
#include "NumIntegral_SetRHS_to_Zero.h"
#include "PointSource_rhsop.h"
#include "VelocityAndVolumeFlux.h"

// visitors
//#include "ComputeGravityTermVisitor.h"
#include "ThermalVisitor.h"
#include "SourceVisitor.h"
#include "ConductivityVisitor.h"  /// @todo change name to something more specific
#include "PropertyAtPointVisitor.h"

// utilities and monitoring
#include "InputDataManager.h"


using namespace std;

namespace csmp {

void Geothermal_Example::Specifications()
{
  SetTitle( "Geothermal circulation in box-shaped model" );
  SetDifficulty( 2 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "Alina Yapparova" );
  AddDescription( "Heat transport with pressure-enthalpy-temperature scheme, see Yapparova et al. (2014). Realistic simulation of an aquifer thermal \
energy storage: Effects of injection temperature, well placement and groundwater flow. \
Energy, 76, 1011-1018." );
  AddDescription( "2D single-phase flow driven by Δp between LEFT (2.0265×10⁵ Pa, 80 °C) and RIGHT (1.01325×10⁵ Pa, 50 °C):" );
  AddDescription( "operator splitting per Δt = 1 year over 3000 years: implicit FEM heat conduction, explicit FV mass/enthalpy advection," );
  AddDescription( "H2O EOS update, implicit FEM pressure c_t ∂p/∂t − ∇·(ρk/μ ∇p) = Q; VTU output every 100 steps" );
  AddDescription( "Comparison with TOUGH temperatures at 1600, 1900 and 3000 years (verification case Geothermal_pseudo1D_VVCase;" );
  AddDescription( "the TOUGH reference data are embedded in Geothermal_Example_TOUGH_data.h)" );
  AddDescription( "source in: Geothermal_Example.cpp" );
  AddRequirement( "CSMP native format model '2000x1000_mesh' (prompted, default) in csmp_native_format_models" );
  AddRequirement( "  (generated from input_meshes/2000x1000_mesh.asc/.dat by 'Build CSMP native format models using various interfaces')" );
  AddRequirement( "variable file Geothermal_pseudo1D_VVCase.txt and Geothermal_pseudo1D_VVCase-configuration.txt" );
  AddRequirement( "  in variables_and_configuration_files" );
  AddRequirement( "H2OPropertiesLookupTableSinglePhase.bin in variables_and_configuration_files");
}


/**
Single-phase geothermal circulation in a box-shaped 2D model with a pressure-enthalpy-temperature scheme.
Per time step Δt (1 year, 3000 years in total; the run duration in the configuration file is not used):
  1. heat conduction (implicit FEM, lumped capacity):   (ρc)_t ∂T/∂t − ∇·(λ ∇T) = 0
  2. explicit finite-volume advection (Courant-limited sub-steps) of fluid mass and enthalpy,
     ∂(φρ)/∂t + ∇·(ρ v) = 0 ,   ∂(φρh)/∂t + ∇·(ρh v) = 0
  3. update of the p,T-dependent H2O properties (ThermalVisitor, SourceVisitor) and of the
     mass conductivity ρk/μ
  4. transient pressure (implicit FEM, lumped):         c_t ∂p/∂t − ∇·( (ρk/μ) ∇p ) = Q
     (Q = "nodal fluid volume source", mass correction term)
The initial pressure is the steady state −∇·((ρk/μ)∇p) = 0. Results are written to
Geothermal_pseudo1D_VVCase_Properties*.vtu at step 0 and every 100 steps.
At steps 1600, 1900 and 3000 the temperature is compared with TOUGH results (mean |ΔT| < 1 °C);
the TOUGH reference data of the verification case Geothermal_pseudo1D_VVCase are embedded in
Geothermal_Example_TOUGH_data.h (copies of examples/data/fixtures/Geothermal_pseudo1D_VVCase_Comparison_TOUGH_data_<n>yr.txt).

@todo: SKM: fix configuration file, it requests face properties that are not present in variables file
@todo: SKM: add gravity to the calculations

*/
void Geothermal_Example::Run()
{
  bool& globalVerbose( GlobalVerbose::Instance().globalVerbose );

  //! set as desired
  globalVerbose = true;

  /*
  //! -------------------------------------------------------
  //! 1. Model construction - modify to use alternative model
  //! -------------------------------------------------------
  const std::string geometry_name( "2000x1000_mesh" );
  const std::string regions_name( "2000x1000_mesh" );
  const std::string config_name( "Geothermal_Example" );
  const std::string vars_name( "Geothermal_Example-variables.txt" );

  ANSYS_Model2D model( geometry_name.c_str(), regions_name.c_str(), vars_name.c_str(), false, true, true );
   */


  // ------------------------------------------------------------
  // 1. Load CSMP native format model
  // ------------------------------------------------------------
  string model_name;
  cout<< "\nPlease enter the name of input model, or press ENTER to use the default model '2000x1000_mesh':"<<endl;
  cin.ignore();
  getline(cin, model_name);
  if (model_name.length() == 0) model_name = "2000x1000_mesh";

  //find the name of current example source file
  string file_name = GetExampleFileName(__FILE__);
  string variable_file = "Geothermal_pseudo1D_VVCase.txt";
  string config_name ="Geothermal_pseudo1D_VVCase";
  //create a working directory with current example name, go into this directory, and copy input files into it.
  CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file, config_name);
  //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
  Model<2U>  model(model_name, variable_file);
  model.InstantiateFiniteVolumes();

  const PropertyDatabase<DIM>&  pd_ref( model.Database() ); //reference to the models property database.
  printModelDimensions<DIM>( model, true );

  //copy in H2O Properties Lookup Table (H2OPropertiesLookupTableSinglePhase.bin) as it takes too long to compute
  string path = "../../example_inputs/variables_and_configuration_files/";
  string name = "H2OPropertiesLookupTableSinglePhase.bin";
  file_name = path + name;
  if (filesystem::exists(file_name)) filesystem::copy(file_name, "./");
  else {
    string error_message = "\n\nError: file '";
    string input_directory = (filesystem::current_path().parent_path().parent_path()).string();
    input_directory += "/example_inputs/variables_and_configuration_files/";
    error_message += (name + "' does not exist in directory "  + input_directory);
    error_message += (", example cannot run, please copy this file into this directory\n");
    throw std::runtime_error(error_message);
  }


  /*
  // Finite Element Mesh Construction
  string name = "Geothermal_pseudo1D_VVCase";
  std::string geometry_name ("2000x1000_mesh");
  std::string regions_name (name);
  std::string config_name (name);
  std::string vars_name (name +".txt");

  ANSYS_Model2D model(geometry_name.c_str(), regions_name.c_str(), vars_name.c_str() , false, true );
  model.InstantiateFiniteVolumes();
  const PropertyDatabase<DIM>&  pd_ref(model.Database()); //reference to the models property database.

  printModelDimensions<DIM>(model, true );
  */

  //! Assignment of material properties, initial conditions, and boundary
  InputDataManager<DIM>  model_configuration;
  ComputationalSettings  run_settings;

  // boolean flags set reading to: 2) default prop.values, 3) group prop.values, 4) essential conditions for box-shaped model
  model_configuration.ConfigureFromFile( model, config_name.c_str(), false,    // groupname from parameter range
                                         true,    // default property values
                                         true,    // regional property values
                                         true,    // boundary conditions for box-shaped model
                                         true,    // essential conditions for groups
                                         false,    // csmp::Boundary properties
                                         run_settings );

  //! node visitor for computation of equation of state and transport properties
  ThermalVisitor<DIM>   thermal_equilibrator( model );
  //! element visitor to calculate thermal contraction or expansion related source/sink terms
  SourceVisitor<DIM>    source_calculator( model );

  //! transform rock properties from the elements to the nodes (why is this needed?)
  model.ExtrapolateCellToNodeProperty( "porosity", "nodal porosity" );
  model.ExtrapolateCellToNodeProperty( "density rock", "nodal density rock" );
  model.ExtrapolateCellToNodeProperty( "heat capacity rock", "nodal heat capacity rock" );
  model.ExtrapolateCellToNodeProperty( "compressibility rock", "nodal compressibility rock" );

  //! to quickly replace SAMG with LU solver when necessary, uncomment
#ifdef CSMP_WITH_SAMG_SOLVER
  SAMG_Solver solver;
#else
  EigenSolver solver;
#endif

  //! --------------------------------------------------------
  //! 2. Setting up finite element algorithms for PT diffusion
  //! --------------------------------------------------------
  //! computation of initial steady-state fluid pressure
  PDE_Integrator<DIM,Element>  steady_state_pressure( solver );

  NumIntegral_dNT_lhsop_dN_dV<DIM>    p_conductance( pd_ref, "mass conductivity", "fluid pressure", "fluid pressure" );
  // replace if you want to work with fluid sources and sinks
  NumIntegral_SetRHS_to_Zero<DIM>  zero_fluid_src( pd_ref, "fluid pressure" );

  VelocityAndVolumeFlux<DIM>  velocity( model, "conductivity", "porosity", "fluid pressure", false );

  steady_state_pressure.Add( &p_conductance );
  steady_state_pressure.Add( &zero_fluid_src );
  steady_state_pressure.AddPostProcess( &velocity );


  //! finite element computation of transient pressure (implicit Euler, conductance multiplied by Δt):
  //! c_t pⁿ⁺¹ − Δt ∇·((ρk/μ)∇pⁿ⁺¹) = c_t pⁿ + Q
  PDE_Integrator<DIM,Element>  transient_pressure( solver );

  NumIntegral_dNT_lhsop_dN_dV<DIM>  pt_conductance( pd_ref, "mass conductivity", "fluid pressure", "fluid pressure" );
  pt_conductance.MultiplyWithTimeIncrement( true );

  NumIntegral_NT_lhsop_N_dV<DIM> pt_capacitance_lhs( pd_ref, "total compressibility", "fluid pressure", "fluid pressure" );
  pt_capacitance_lhs.LumpedFormulation( true );

  NumIntegral_NT_rhsop_N_dV<DIM> pt_capacitance_rhs( pd_ref, "total compressibility", "fluid pressure" );
  pt_capacitance_rhs.LumpedFormulation( true );

  //! nodal fluid volume source for mass correction term
  PointSource_rhsop <DIM> fluid_src( pd_ref, "nodal fluid volume source", "fluid pressure" );
  fluid_src.MultiplyWithTimeIncrement( false );
  fluid_src.LumpedFormulation( true );
  fluid_src.AddAccumulateLater();

  VelocityAndVolumeFlux<DIM>  t_velocity( model, "conductivity", "porosity", "fluid pressure", false );

  transient_pressure.Add( &pt_conductance );
  transient_pressure.Add( &pt_capacitance_lhs );
  transient_pressure.Add( &pt_capacitance_rhs );
  transient_pressure.Add( &fluid_src );
  transient_pressure.AddPostProcess( &t_velocity );

  //! transient thermal diffusion: ((ρc)_t/Δt) Tⁿ⁺¹ − ∇·(λ∇Tⁿ⁺¹) = ((ρc)_t/Δt) Tⁿ
  PDE_Integrator<DIM,Element>  temperature_diffusion( solver );

  NumIntegral_dNT_lhsop_dN_dV<DIM>   t_conductance( pd_ref, "thermal conductivity", "temperature", "temperature" );

  NumIntegral_NT_lhsop_N_dV<DIM>  t_capacitance_lhs( pd_ref, "total heat capacity", "temperature", "temperature" );
  t_capacitance_lhs.LumpedFormulation( true );
  t_capacitance_lhs.MultiplyWithTimeIncrement( true );

  NumIntegral_NT_rhsop_N_dV<DIM>  t_capacitance_rhs( pd_ref, "total heat capacity", "temperature" );
  t_capacitance_rhs.LumpedFormulation(true); //added
  t_capacitance_rhs.MultiplyWithTimeIncrement( true );

  temperature_diffusion.Add( &t_conductance );
  temperature_diffusion.Add( &t_capacitance_lhs );
  temperature_diffusion.Add( &t_capacitance_rhs );


  //! ----------------------------------------------------------------------
  //! 3. Setting up finite volume algorithms for mass and enthalpy advection
  //! ----------------------------------------------------------------------
  ExplicitMassBasedTransport<DIM, MassBasedStencilProcessor> mass_advection( "Model", model,
                                                                             "porosity",          //porosity    
                                                                             "fluid density",     //advected property lhs 
                                                                             "density liquid",    //advected property rhs 
                                                                             "velocity",          //transport velocity
                                                                             "nodal heat source", //nodal source
                                                                             false );              //second order in space

  ExplicitMassBasedTransport<DIM, MassBasedStencilProcessor> enthalpy_advection( "Model", model,
                                                                                 "porosity",                    //porosity    
                                                                                 "enthalpy content liquid",     //advected property lhs  
                                                                                 "volumetric enthalpy liquid",  //advected property  rhs
                                                                                 "velocity",                    //transport velocity
                                                                                 "nodal heat source",           //nodal source
                                                                                 false );                        //second order in space


  //! ------------------------------------------------------------------
  //! 4. Pressure, temperature, mass and enthalpy transfer computation
  //! ------------------------------------------------------------------
  //! time
  double max_time = 3.15e9 * 30; //3000 years (9.45×10¹⁰ s)
  double time_increment = 3.15e7; //1 year
  size_t time_step = 0;

  //! definition of output properties - comment out if not wanted
  list<string> output_props;
  list<string> region_names;

  output_props.push_back( "fluid pressure" );
  output_props.push_back( "velocity" );
  output_props.push_back( "temperature" );
  output_props.push_back( "fluid density" );
  output_props.push_back( "density liquid" );
  output_props.push_back( "volumetric enthalpy liquid" );
  output_props.push_back( "enthalpy content liquid" );
  output_props.push_back( "nodal fluid volume source" );
  output_props.push_back( "total compressibility" );
  output_props.push_back( "total heat capacity" );

  region_names.push_back( "Model" );


  //! Model-wide node-property initialisation including H2O-EOS calculation of fluid density etc.
  thermal_equilibrator.SetInitialProperties( &model );
  //! extrapolation of nodal heat capacity, compressibility and density to the element
  model.InterpolateNodeToCellProperty( "nodal total heat capacity", "total heat capacity" );
  model.InterpolateNodeToCellProperty( "nodal total compressibility", "total compressibility" );
  model.InterpolateNodeToCellProperty( "density liquid", "density liquid element" );

  //! computation of the mass conductivity λ_m = ρ k / μ (and "conductivity" = k/μ)
  ComputeMassConductivity( model );

  printRangeOfVariable( model, "conductivity" );
  printRangeOfVariable( model, "mass conductivity" );
  printRangeOfVariable( model, "porosity" );
  printRangeOfVariable( model, "fluid pressure" );

  //! initializing pressure in the model followed by a repeated fluid and rock property calculation
  model.Apply( steady_state_pressure );

  thermal_equilibrator.SetInitialProperties( &model );
  model.InterpolateNodeToCellProperty( "nodal total heat capacity", "total heat capacity" );
  model.InterpolateNodeToCellProperty( "nodal total compressibility", "total compressibility" );
  model.InterpolateNodeToCellProperty( "density liquid", "density liquid element" );

  //! setting mass transfer and enthalphy (advected properties) to Dirich at those boundaries where p, t are Dirichlet
  model.Boundary( "LEFT" ).ChangePropertyStatus( "fluid density", DIRICH );
  model.Boundary( "RIGHT" ).ChangePropertyStatus( "fluid density", DIRICH );
  model.Boundary( "LEFT" ).ChangePropertyStatus( "enthalpy content liquid", DIRICH );
  model.Boundary( "RIGHT" ).ChangePropertyStatus( "enthalpy content liquid", DIRICH );

  //! initial output of model state into timestep 0
  OutputToVTU( model, config_name, output_props, time_step );
  time_step++;

  //! ------------------------------------------------------------------
  //! 5. PT-equilibration loop
  //! ------------------------------------------------------------------
  double& global_time( ModelTime::Instance().modelTime );
  global_time = 0.;

  while ( global_time <= max_time )
  {
    //! thermal diffusion
    temperature_diffusion.TimeIncrement( 1. / time_increment );
    model.Apply( temperature_diffusion );

    //! enthalphy transport
    double time_advection( 0. );
    while ( time_advection < time_increment )
    {
      double time_increment_advection( mass_advection.AnisotropicCourantIncrement() );
      if ( time_advection + time_increment_advection > time_increment )
        time_increment_advection = time_increment - time_advection;

      mass_advection.AdvectVariable( time_increment_advection );
      enthalpy_advection.AdvectVariable( time_increment_advection );

      time_advection += time_increment_advection;
    }

    //! update of PT dependent properties
    model.Accept( thermal_equilibrator );
    model.Accept( source_calculator );
    model.InterpolateNodeToCellProperty( "nodal total heat capacity", "total heat capacity" );
    model.InterpolateNodeToCellProperty( "nodal total compressibility", "total compressibility" );
    model.InterpolateNodeToCellProperty( "density liquid", "density liquid element" );
    ComputeMassConductivity( model );

    //! pressure diffusion
    transient_pressure.TimeIncrement( time_increment );
    model.Apply( transient_pressure );

    //! output of results
    if ( time_step % 100 == 0 )
      OutputToVTU( model, config_name, output_props, time_step );

    //! comparison with the embedded TOUGH reference temperatures
    if ( time_step == 1600 )
      Compare( model, geothermal_tough_data::tough_1600yr, "1600 years" );
    else if ( time_step == 1900 )
      Compare( model, geothermal_tough_data::tough_1900yr, "1900 years" );
    else if ( time_step == 3000 )
      Compare( model, geothermal_tough_data::tough_3000yr, "3000 years" );

    global_time += time_increment;
    time_step++;
  }

  filesystem::current_path("../../example_inputs/");

} // end run



/**
computes "conductivity" = k/μ (ConductivityVisitor) and the
mass conductivity = ρ k / μ, where ρ is the (nodal) liquid density, μ the dynamic
viscosity of water and k the intrinsic permeability.
*/
void Geothermal_Example::ComputeMassConductivity( Model<DIM>& model )
{
  PropertyHandle<DIM> rho_ph( model, "density liquid", SCALAR, NODE );
  PropertyHandle<DIM> kappa_ph( model, "conductivity", SCALAR, ELEMENT );
  PropertyHandle<DIM> lambda_ph( model, "mass conductivity", SCALAR, ELEMENT );

  ConductivityVisitor<DIM> conductivity_visitor( model, "conductivity", "permeability", "fluid viscosity" );
  model.Accept( conductivity_visitor );

  lambda_ph = 0.;
  lambda_ph += rho_ph;
  lambda_ph *= kappa_ph;
}



/**
shorthand for the output of multiple variables to VTU
*/
void Geothermal_Example::OutputToVTU( Model<DIM>& model, string model_name, const list<string>& props, size_t timestep ) const
{
  static VTU_Interface<DIM> vtu( model );
  vtu.OutputDataToVTU( (model_name + "_Properties").c_str(), props, model.Region( "Model" ), timestep );
}



/**
Comparison between CSMP and TOUGH results.

@param reference  TOUGH results as (x, y, temperature) samples (see Geothermal_Example_TOUGH_data.h)
@param label      simulated time of the reference data, used in the printed message
@return true if the mean absolute temperature difference is below 1 °C
*/
bool Geothermal_Example::Compare( Model<DIM>& model, std::span<const std::array<double,3>> reference,
                                  const string& label ) const
{
  if ( reference.empty() ) return false;

  // TOUGH sample locations (x, y)
  map<size_t, std::vector<double> > points;
  for ( size_t i = 0; i < reference.size(); ++i )
    points[i] = { reference[i][0], reference[i][1] };

  // finds CSMP computed temperature values at given points
  PropertyAtPointVisitor<DIM> pAt( model, points, "temperature" );
  model.Accept( pAt );

  // mean absolute difference, Σ |T_CSMP − T_TOUGH| / n
  ScalarVariable result( PLAIN, 0.0 );
  double res{ 0. };
  for ( size_t i = 0; i < reference.size(); ++i ) {
    pAt.PropertyValueAt( i, result );
    res += fabs( result() - reference[i][2] );
  }
  res /= static_cast<double>( reference.size() );

  constexpr double tol{ 1. }; // °C
  const bool passed = res < tol;
  cout << "\nGeothermal_Example::Compare: TOUGH comparison at " << label
       << ": mean |T_CSMP - T_TOUGH| = " << res << " oC (tolerance " << tol << " oC) -> "
       << ( passed ? "OK" : "FAILED" ) << endl;
  return passed;
}


} //end csmp

