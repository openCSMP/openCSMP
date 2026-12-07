// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  Experimental_Example.cpp
//  CSMP_API_library2014
//
//  Created by Stephan Matthai on 1/27/14.
//

#include "Experimental_Example.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Solver.h"
#include "SAMG_Settings.h"
#else
#include "LinearSolver.h"
#endif

// TODO: include the declarations that you need here !
#include "ErrorHandler.h"
#include "Standard_IO_Handler.h"

#include "ANSYS_Model2D.h"
#include "Model.h"
#include "Region.h"
#include "Boundary.h"
#include "RegionMonitor.h"

#include "InputDataManager.h"
#include "ComputationalSettings.h"
#include "ConstantFactor.h"            // interrelation to calculate hydraulic conductivity

#include "LinearSolver.h"
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"  // conductance matrix (LHS)
#include "NumIntegral_NT_op_N_dS.h"    // boundary integral
#include "NumIntegral_NT_lhsop_N_dV.h" // capacitance matrix LHS
#include "NumIntegral_NT_rhsop_N_dV.h" // capacitance matrix (lumped) RHS

#include "VelocityAndVolumeFlux.h"     // post-processing of Darcy velocity

#include "VTU_Interface.h"


using namespace std;

namespace csmp {

void Experimental_Example::Specifications()
  {
     SetTitle( "Experimental_Example" );
     SetDifficulty( 1 );
     SetCategory( "Simulation of Physical Processes" );
     AddAuthor( "You!" );
     AddDescription( "source in: Experimental_Example.cpp" );
     AddDescription( "sandbox: loads the 2D CSMP native model 'Jura-slope1', prints its dimensions, regions," );
     AddDescription( "boundaries and the range of 'fluid pressure'; extend Run() to experiment" );
     AddRequirement( "CSMP native format model 'Jura-slope1' in csmp_native_format_models" );
     AddRequirement( "  (generated from input_meshes/Jura-slope1.asc by 'Build CSMP native format models using various interfaces')" );
     AddRequirement( "CSMP_field_scale_mechanics_variables.txt and Jura-slope1-configuration.txt (copied only, not read)" );
     AddRequirement( "  in variables_and_configuration_files" );
  }
  

// total system compressibility, c_t (Pa⁻¹) = (confined aquifer) storativity, S, but in pressure form:
//   c_t = φ·β_f + (1 − φ)·β_r   (φ porosity, β_f fluid and β_r rock compressibility)
// (helper for experimenting; not called by Run())
double storativity( double phi, double beta_f, double beta_r ) {
   return phi * beta_f + (1.-phi) * beta_r;
}

/**
      Use this Experimental_Example to experiment with the functionality of csmp.
      Currently it loads the 2D native model 'Jura-slope1' (variables from
      CSMP_field_scale_mechanics_variables.txt), prints dimensions, regions, boundaries
      and the range of "fluid pressure".
      TODO: write your code into the following Run() member function of 'Experimental_Example'
 */
void Experimental_Example::Run()
{
  constexpr uint32_t dim{2};
  string example_name  = "Experimental_Example";
  string model_name    = "Jura-slope1";
  string variable_file = "CSMP_field_scale_mechanics_variables.txt";
  string config_file = model_name;
  //find the name of this current example source file
  string file_name = GetExampleFileName(__FILE__);
  //create of directory with current example name, go into this directory, and copy input files into it.
  CreateWorkingDirectoryAndCopyInputModelFiles(example_name, model_name, variable_file, config_file);

  Model<dim>  model( model_name, variable_file );
  printModelDimensions(model);
  model.RegionsOut();
  model.BoundariesOut();


    cout <<"\nmain: That's it..."<< endl;

    // Output the initial range of the variables
    // ---------------------------------------------
    printRangeOfVariable( model, "fluid pressure" );
    
    cout <<"\n end of program"<< endl;
 
 } // end run


} // csmp
