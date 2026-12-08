// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  PressureDependentBlackOilProperties_Example.cpp
//
//  Created by Lukas Mosser on 7/7/14.
//  Documentation of the example: see PressureDependentBlackOilProperties_Example.h
//

#include "PressureDependentBlackOilProperties_Example.h"

#include "Triangulator.h"

#include <filesystem>
#include <fstream>
#include "Model.h"
#include "Region.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#include "SAMG_Solver.h"
#else
#include "LinearSolver.h"
#endif

#include "PDE_Integrator.h"
#include "Integral_NT_op_N_dV.h"
#include "Integral_NT_lhsop_N_dV.h"
#include "Integral_dNT_op_dN_dV.h"
#include "VelocityAndVolumeFlux.h"

#include "VTK_Interface.h"
#include "MatlabInterface.h"
#include "VTU_Interface.h"
#include "CSMP_highLevelUtilities.h"

#include "ConstantFactor.h"
#include "ModelComparator.h"

// example specific include files
#include "UndersaturatedBOCorrelations.h"
#include "FluidPropertyLookupTable.h"
#include "PVT_TableBlackOil.h"
#include "Standard_IO_Handler.h"
#include "BO_LookupVisitor.h"

using namespace std;

namespace csmp {
  
void PressureDependentBlackOilProperties_Example::Specifications()
{
  SetTitle( "Calculating pressure-dependent black-oil properties from PVT tables or correlations" );
  SetDifficulty( 2 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "Lukas J. Mosser" );
  AddDescription( "transient single-phase flow of undersaturated oil whose density, viscosity and compressibility depend on pressure;" );
  AddDescription( "the non-linear pressure equation is solved by Picard iteration in each time step until steady state" );
  AddDescription( "oil properties from a PVT table (Petroleum Experts export) or from black-oil correlations initialised from it;" );
  AddDescription( "both apply above the bubble point only (no separate gas phase)" );
  AddDescription( "writes 'BlackOil_correlations_vs_PVT_table.csv' (plot: examples/tools/plot_BlackOil_correlations_vs_PVT_table.py) and VTU files" );
  AddDescription( "documentation: PressureDependentBlackOilProperties_Example.h; source: PressureDependentBlackOilProperties_Example.cpp, PVT_TableBlackOil.h" );
  AddRequirement( "PVT table: 'BlackOilProject.ptb' (in variables_and_configuration_files/)" );
  AddRequirement( "variables file: 'PressureDependentBlackOilProperties_Example-variables.txt'" );
  AddRequirement( "pixel file for the mesh: 'tutorial1_input' (in input_meshes/), model dimensions 100 x 80 m" );
}
 
  
void PressureDependentBlackOilProperties_Example::Run()
  {
    double model_time =  0.0; // simulated time in seconds

    // -----------------------------------------------------------------------
    // 1. Build the CSMP model from a colour-coded text (pixel) file:
    //    readTextPixelData() asks for the file name ('tutorial1_input') and
    //    the model dimensions (100 80), generates a uniform mesh of linear
    //    triangles and returns it as a VSet
    // -----------------------------------------------------------------------
    std::filesystem::current_path( "input_meshes" ); // contains the color-coded geometry files, e.g. 'tutorial1_input'
    auto       vset = readTextPixelData();
    std::filesystem::current_path( ".." );
    // output directory example_outputs/PressureDependentBlackOilProperties_Example/ with a copy of the variables file
    CreateWorkingDirectoryAndCopyInputFiles( GetExampleFileName(__FILE__),
                                             { "variables_and_configuration_files/PressureDependentBlackOilProperties_Example-variables.txt",
                                               "variables_and_configuration_files/BlackOilProject.ptb" } );
    Model<2U>  model( vset, "PressureDependentBlackOilProperties_Example-variables.txt" ); // txt file defines the physical variables to be used in the simulation
    // give the model dimensions
    printModelDimensions( model, true );
      
    
    // variables written to the VTU files (view them in ParaView)
    std::list<string> property_names;
    property_names.push_back("fluid pressure");
    property_names.push_back("viscosity oil");
    property_names.push_back("density oil");
    property_names.push_back("oil viscosity element");
    property_names.push_back("compressibility");
    property_names.push_back("conductivity");
    property_names.push_back("previous fluid pressure");
    property_names.push_back("trial fluid pressure");
    property_names.push_back("nodal compressibility");
    
    
    // -----------------------------------------------------------------------
    // 2. PVT table and the two sources of oil properties
    // -----------------------------------------------------------------------
    // PVT table exported from the PVT software of Petroleum Experts (field units; converted to SI units when read;
    // for the required layout see PVT_TableBlackOil.h)
    const string pvt_table_file = "BlackOilProject.ptb";
    FluidPropertyLookupTable  table( pvt_table_file.c_str() );
    
    // Both sources implement BO_PropertyCalculatorInterface: Update(p,T) computes density, viscosity and
    // compressibility of the undersaturated oil (SI units) and throws a csmp::Exception below the bubble point.
    // a) correlations (BO_PropertyCalculator) whose input properties are initialised from the PVT table:
    //    bubble-point pressure, Rsb, Bob and oil viscosity at the bubble point from the table; API and gas
    //    gravity such that the correlations reproduce Rs(Pb) and the oil density at Pb (see PVT_TableBlackOil.h)
    BO_InputProperties  bo_input_props = blackOilCorrelationInputsFromPVTTable( table );
    const double T = table.Temperature();          // temperature of the PVT table in degrees C
    cout << "\nBlack-oil correlation inputs initialised from '" << pvt_table_file << "':"
         << "\n  bubble-point pressure Pb = " << bo_input_props.Pb << " psia (" << table.BubblePointPressure() << " Pa)"
         << "\n  Rsb = " << bo_input_props.Rsb << " scf/STB, Bob = " << bo_input_props.Bob << " bbl/STB, oil viscosity at Pb = "
         << bo_input_props.my_ob << " cP"
         << "\n  API gravity = " << bo_input_props.gamma_API << ", gas gravity = " << bo_input_props.gamma_g
         << ", oil specific gravity = " << bo_input_props.gamma_o
         << "\n  separator: " << bo_input_props.P_sep << " psia, " << bo_input_props.T_sep << " F"
         << "\n  temperature of the table: " << T << " C" << endl;
    BO_PropertyCalculator  bo_correlations( bo_input_props );

    // b) the PVT table itself, through the same interface
    PVT_TableBO_PropertyCalculator  bo_table( table );

    // -----------------------------------------------------------------------
    // 3. Comparison of the correlations with the PVT table above the bubble point (SI units)
    // -----------------------------------------------------------------------
    {
      std::ofstream ofs( "BlackOil_correlations_vs_PVT_table.csv" );
      ofs << "pressure [Pa],table oil density [kg/m3],correlation oil density [kg/m3],"
             "table oil viscosity [Pa s],correlation oil viscosity [Pa s],"
             "table oil compressibility [1/Pa],correlation oil compressibility [1/Pa]\n";
      ofs.precision( 8 );
      for ( size_t i = 0; i < table.BOLookup[PVT_PRESSURE].size(); ++i ) {
           const double pi = table.BOLookup[PVT_PRESSURE][i];
           if ( pi <= table.BubblePointPressure() * 1.0001 ) continue;   // undersaturated oil only
           bo_correlations.Update( pi, T );
           bo_table.Update( pi, T );
           ofs << pi <<","<< bo_table.getUndersaturatedOilDensity()         <<","<< bo_correlations.getUndersaturatedOilDensity()
                     <<","<< bo_table.getUndersaturatedOilViscosity()       <<","<< bo_correlations.getUndersaturatedOilViscosity()
                     <<","<< bo_table.getUndersaturatedOilCompressibility() <<","<< bo_correlations.getUndersaturatedOilCompressibility() <<"\n";
        }
      cout << "\nPVT table vs. correlations written to 'BlackOil_correlations_vs_PVT_table.csv'" << endl;
    }

    // -----------------------------------------------------------------------
    // 4. Choice of the oil properties used in the simulation (see "PVT table or correlations?" in the .h file)
    // -----------------------------------------------------------------------
    Standard_IO_Handler  stdio;
    const bool use_pvt_table = stdio.YesNo( "Use the oil properties of the PVT table directly (y) or the correlations initialised from it (n)?" );
    BO_PropertyCalculatorInterface&  bo_calculator = use_pvt_table ? static_cast<BO_PropertyCalculatorInterface&>( bo_table )
                                                                   : static_cast<BO_PropertyCalculatorInterface&>( bo_correlations );
    cout << "\nOil properties from " << ( use_pvt_table ? "the PVT table" : "the correlations" ) << endl;
  
    // -----------------------------------------------------------------------
    // 5. Material properties, initial and boundary conditions (SI units)
    // -----------------------------------------------------------------------
    // water properties (compressibility [Pa⁻¹], density [kg/m³], viscosity [Pa·s]), required by BO_LookupVisitor;
    // they are stored but not used in the single-phase oil pressure equation of this example
    ConstantReservoirWaterProperties  water_input_properties( 1.e-09,  1000.0,    0.0001 );

    // visitor that stores the oil (and water) properties at the nodes for the current fluid pressure and temperature
    BO_LookupVisitor<2>  bovisit( model, bo_calculator, water_input_properties );

    // material properties; the oil properties below are only starting values: they are replaced by the
    // pressure-dependent values of the PVT table or correlations before the first time step
    model.InputPropertyValue( "porosity",         makeScalar(PLAIN,0.1) );     // fraction
    model.InputPropertyValue( "permeability",     makeScalar(PLAIN,1.0e-15) ); // m² (uniform)
    model.InputPropertyValue( "compressibility",  makeScalar(PLAIN,5.0e-10) ); // Pa⁻¹; replaced by the oil compressibility
    model.InputPropertyValue( "nodal compressibility",  makeScalar(PLAIN,5.0e-10) );
    model.InputPropertyValue( "viscosity oil", makeScalar(PLAIN,1e-03));        // Pa·s
    model.InputPropertyValue( "oil viscosity element", makeScalar(PLAIN,1e-03));
    model.InputPropertyValue( "density oil", makeScalar(PLAIN,1e03));           // kg/m³
    model.InputPropertyValue( "conductivity", makeScalar(PLAIN, 1.0E-15/1.0E-03)); // k/μ in m²/(Pa·s)
    // initial conditions: 25 MPa everywhere, i.e. above the bubble point (22.3 MPa); temperature of the PVT table
    model.InputPropertyValue( "fluid pressure",      makeScalar(PLAIN,2.5e+07) );     // Pa
    model.InputPropertyValue( "previous fluid pressure", makeScalar(PLAIN,2.5e+07) ); // pressure at the previous time step
    model.InputPropertyValue( "trial fluid pressure", makeScalar(PLAIN,2.5e+07) );    // pressure of the previous Picard iteration
    model.InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.0) );         // no sources or sinks (wells)
    model.InputPropertyValue( "fluid temperature", makeScalar(PLAIN,T) );             // degrees C, read by BO_LookupVisitor
    // boundary conditions: 35 MPa on the LEFT and 25 MPa on the RIGHT model boundary, so that a pressure front
    // moves from left to right until a steady, linear pressure profile is reached
    model.InputBoundaryValue( LEFT,  "fluid pressure", makeScalar(DIRICH,3.5e+07) );
    model.InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,2.5e+07) );
    model.InputBoundaryValue( LEFT,  "previous fluid pressure", makeScalar(DIRICH,3.5e+07) );
    model.InputBoundaryValue( RIGHT, "previous fluid pressure", makeScalar(DIRICH,2.5e+07) );
    model.InputBoundaryValue( LEFT,  "trial fluid pressure", makeScalar(DIRICH,3.5e+07) );
    model.InputBoundaryValue( RIGHT, "trial fluid pressure", makeScalar(DIRICH,2.5e+07) );
    
    csmp::Index fluid_pressure_key = model.Database().StorageKey("fluid pressure");
    csmp::Index previous_fluid_pressure_key = model.Database().StorageKey("previous fluid pressure");
    csmp::Index trial_fluid_pressure_key = model.Database().StorageKey("trial fluid pressure");
    csmp::Index conductivity_key = model.Database().StorageKey("conductivity");
    csmp::Index oil_viscosity_element_key = model.Database().StorageKey("oil viscosity element");
    csmp::Index compressibility = model.Database().StorageKey("compressibility");
    csmp::Index permeability_key = model.Database().StorageKey("permeability");
    csmp::Index nodal_compressibility_key = model.Database().StorageKey("compressibility");
    
    // initial oil properties for the initial pressure: oil viscosity and compressibility are interpolated from the
    // nodes to the elements, where the conductivity k/μ and the compressibility of the pressure equation are needed
    model.Accept( bovisit );
    
    Region<2U>& model_domain = model.Region("Model");
    
    double visc_temp = 0.0;
    double permeab_temp = 0.0;
    double cond_temp = 0.0;
    
    model_domain.InterpolateNodeToCellProperty( "viscosity oil", "oil viscosity element" );
    model.CopyReplace( "compressibility oil", "nodal compressibility" );  // oil compressibility from table or correlations
    model_domain.InterpolateNodeToCellProperty( "nodal compressibility", "compressibility");
    
    for( auto itel = model_domain.CellsBegin(); itel!=model_domain.CellsEnd(); ++itel )
    {
      visc_temp = (*itel)->Read(oil_viscosity_element_key);
      permeab_temp = (*itel)->Read(permeability_key);
      cond_temp = permeab_temp/visc_temp;
      (*itel)->Store(conductivity_key, makeScalar(PLAIN,cond_temp));
    }

    // -----------------------------------------------------------------------
    // 6. Finite-element assembly of  c ∂p/∂t − ∇·( k/μ ∇p ) = q  and time loop
    //    backward Euler: ([C]/Δt + [K]){p}ⁿ⁺¹ = [C]/Δt {p}ⁿ + {Q}; the mass matrices are multiplied with the
    //    integrator's time increment, which is set to 1/Δt below
    // -----------------------------------------------------------------------
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Settings settings;
    SAMG_Solver   solver(&settings);
#else
    CSMP_DEFAULT_LINEAR_SOLVER solver;
#endif
    PDE_Integrator<2U,Element>  fluid_pressure(solver);
    
    // LHS stiffness matrix                              operand         basis function    test function
    Integral_dNT_op_dN_dV<2U>  stiffness_matrix( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
    
    // LHS mass matrix
    Integral_NT_lhsop_N_dV<2U> mass_matrix_lhs( model.Database(), "compressibility", "fluid pressure", "fluid pressure" );
    
    // RHS mass vector
    Integral_NT_op_N_dV<2U>    mass_matrix_rhs( model.Database(), "compressibility", "fluid pressure" );
    
    // RHS mass vector for integrating source term
    Integral_NT_op_N_dV<2U>    source_term( model.Database(), "fluid volume source", "fluid pressure" );
    
    // mass matrices for ∂p/∂t term must be divided by time increment Δt
    mass_matrix_lhs.MultiplyWithTimeIncrement(true);
    mass_matrix_rhs.MultiplyWithTimeIncrement(true);
    
    // use lumped formulation for all mass matrices (i.e., diagonalise matrices)
    mass_matrix_lhs.LumpedFormulation(true);
    mass_matrix_rhs.LumpedFormulation(true);
    source_term.LumpedFormulation(true);
    
    // evaluate source term last
    source_term.AddAccumulateLater();
    
    // now add each FE operation (i.e., PDE Operator) to the FE algorithm
    fluid_pressure.Add( &stiffness_matrix );
    fluid_pressure.Add( &source_term );
    fluid_pressure.Add( &mass_matrix_lhs );
    fluid_pressure.Add( &mass_matrix_rhs );
    
    // time stepping
    const double     hour(3600.0);
    double           time_increment = 2 * hour; // timestep 2 hours
    long	           time;
    
    // set the time increment for the FE algorithm
    fluid_pressure.TimeIncrement( 1.0/time_increment );

    cout << "Output to VTU File" << endl;
    VTU_Interface<2U> vtu(model);
    vtu.OutputDataToVTU("Model",property_names,"Model",model_time);
    
    
    cout << "Before Picard iteration loop" << endl;
    double error    = 0.;
    double l2norm   = 1.0;
    double l2steady = 1000.0;
    double epsilon  = 1E-5;                  // Picard iteration converged: L2 norm of the pressure change < 10⁻⁵ Pa
    double steady_state_criterion = 1.0E+02; // steady state: L2 norm of the pressure change in a time step < 100 Pa
    
    bool converged          = false;
    size_t total_iterations = 0;
    size_t iteration        = 0;
    
    // transient loop: in each time step, Picard iterations update the pressure-dependent oil properties
    while ( l2steady > steady_state_criterion )
    {
      model.CopyReplace("fluid pressure", "previous fluid pressure");
      converged = false;
      
      while(converged == false)
      {
        error = 0.;
        l2norm = 0.;
        
        model.CopyReplace("previous fluid pressure", "fluid pressure");
        model.Apply(fluid_pressure);
        
        //Update the Properties
        model.Accept(bovisit);
        model_domain.InterpolateNodeToCellProperty( "viscosity oil", "oil viscosity element" );
        model.CopyReplace( "compressibility oil", "nodal compressibility" );  // oil compressibility from table or correlations
        model_domain.InterpolateNodeToCellProperty( "nodal compressibility", "compressibility");
        
        //Iterate over the elements to update conductivity at each element from oil viscosity and permeability
        for(auto itel = model_domain.CellsBegin(); itel!=model_domain.CellsEnd(); ++itel )
        {
          visc_temp = (*itel)->Read(oil_viscosity_element_key);
          permeab_temp = (*itel)->Read(permeability_key);
          cond_temp = permeab_temp/visc_temp;
          (*itel)->Store(conductivity_key, makeScalar(PLAIN,cond_temp));
        }
        //end Update properties
        
        // pressure change between this and the previous Picard iteration
        for(auto itnod = model_domain.NodesBegin(); itnod!=model_domain.NodesEnd(); ++itnod )
        {
          error += std::pow(std::fabs((*itnod)->Read(fluid_pressure_key) - (*itnod)->Read(trial_fluid_pressure_key)),2);
        }
        l2norm = std::sqrt( error );
        cout << "l2 norm: " << l2norm << endl;
        //End Error Calculation
        
        
        //Check for Convergence
        if(l2norm > epsilon){
          model.CopyReplace("fluid pressure", "trial fluid pressure");
          cout << "Iteration: "<< iteration << endl;
          ++iteration;
        }
        else{
          cout << "CONVERGED L2Norm: " << l2norm << endl;
          total_iterations += iteration;
          iteration  = 0;
          converged = true;
        }
      }
      vtu.OutputDataToVTU("TransientModel",property_names,"Model",model_time);
      
      // steady state reached? (pressure change during the time step)
      error = 0.;
      l2steady = 1.0E+3;
      for( auto itnod = model_domain.NodesBegin(); itnod!=model_domain.NodesEnd(); ++itnod )
      {
        error += std::pow(std::fabs((*itnod)->Read(fluid_pressure_key) - (*itnod)->Read(previous_fluid_pressure_key)),2);
      }
      l2steady = std::sqrt( error );
      cout << "Steady State Norm: " << l2steady << endl;
      time = static_cast<long>(model_time/hour);
      model_time += time_increment;
    }
    
    cout <<"\nmain: That's it..."<< endl;
  }
  
} // csmp
