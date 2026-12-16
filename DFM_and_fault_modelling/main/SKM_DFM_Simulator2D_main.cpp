// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

// ANALYSIS OF DISCRETE FRACTURE AND (ROCK)MATRIX MODELS
// SKM, December 2025
#include <cstdlib>
#include <list>
#include <string>
#include "Model.h"
#include "Exception.h"
#include "ErrorHandler.h"
#include "GlobalVerbose.h"
#include "ModelTime.h"
#include "Standard_IO_Handler.h"
#include "convertANSYS_to_CSMP_model.h"
#include "fracturePropertyModelling.h"
#include "pointPropertyMapping.h"
#include "DFM_PermeabilityAndFluxRatioAnalyzer.h"
#include "VTU_Interface.h"
#ifdef CSMP_WITH_PETSC_SOLVER
#include <petscsys.h>
#endif

using namespace std;
using namespace csmp;

namespace csmp {
      /// Siroos' implementation of Durlofsky's velocity-volume averaging technique
      template<uint32_t> bool fullTensorPermeability_Durlofsky( const char* model_name ); ///< false if the user quit or input ended
      // TODO: write method that checks modelling assumptions (dim-1 fracs), meaningful input prop ranges,
      // TODO: write method that checks that binary model is there and intact
   }

namespace {

/// options of the main menu are 1..last_menu_option (extend the menu, the switch in main() and this constant together)
constexpr long last_menu_option(6L);

/**
    Option 6: output of 'thickness' (=fracture aperture) and 'permeability' of user-selected regions to VTU files
    '<model name>-mechanical_characteristics_<region>_(REGION).vtu'.
    @return false if the number of regions is not in 1..(number of regions of the model), a region does not exist,
            or a VTU file could not be written
*/
template<uint32_t dim>
bool outputRegionsToVTU( const string& model_name, Standard_IO_Handler& stdio )
 {
    const list<string>  result_vars{ "thickness",       // volume modifier for lower dimensional fractures
                                     "permeability" };
    Model<dim>          model(model_name);
    VTU_Interface<dim>  vtk_output( model, "DFM_modeling" );

    const long n_regions = stdio.RecordIntChoice("CSMP++ DFM_Simulator: Enter the number of regions for which 'thickness' and 'permeability' shall be output to VTU files:");
    if ( n_regions < 1L || n_regions > static_cast<long>(model.Regions()) ) {
         cout <<"\nCSMP++ DFM_Simulator: the number of regions must be between 1 and "<< model.Regions()
              <<" (the number of regions of model '"<< model_name <<"'), not "<< n_regions <<"."<< endl;
         return false;
      }
    for ( long i=0L; i<n_regions; ++i ) {
         const string region = stdio.RecordLiteralChoice("CSMP++ DFM_Simulator: Enter the name of the region:");
         if ( !model.ContainsRegion(region) ) {
              cout <<"\nCSMP++ DFM_Simulator: model '"<< model_name <<"' has no region '"<< region <<"'."<< endl;
              model.RegionsOut();
              return false;
           }
         if ( !vtk_output.OutputDataToVTU( model_name + "-mechanical_characteristics",
                                           result_vars, region, static_cast<int>(0) ) )
           return false;
      }
    return true;

 } // end outputRegionsToVTU

} // anonymous namespace

/**
     2D flow-based upscaling tools including determination of relative permeabilities
     
     @todo:  ANSYS model conversation: add option to deal with different configuration files 
 
     @todo:  integrate Shaho's simulator to carry our relative permeability measurements.
     
     @attention fractures should be significantly smaller than the bouding box of the model; give user some feedback

     @return EXIT_SUCCESS, or EXIT_FAILURE if the input was invalid or the chosen option failed
*/
int main()
 {
    cout <<"____________________________________________________________________________________________________\n\n";
    cout <<"\tCSMP++ Discrete Fracture & Matrix (DFM) Simulator, 2D version 2025 alpha.\n";
    cout <<"____________________________________________________________________________________________________\n\n";
#ifdef NDEBUG
    cout <<"\n\trunning in RELEASE mode."<< endl;
#else
    cout <<"\n\trunning in DEBUG mode."<< endl;
#endif
    // PETSc is the default linear solver unless SAMG is built too, see LinearSolver.h
#ifdef CSMP_WITH_PETSC_SOLVER
    PetscInitializeNoArguments();
#endif
    // CURRENT PHYSICAL VARIABLES FILE
    const string  simulation_variable_dataset("CSMP_k_analysis_variables.txt");
   
    cout <<"\nmain: What would you like to do? - simulation options: "<< endl
         <<"\t(1) COMPULSORY: read and convert ANSYS model into CSMP native binary format (all other options require this as input)."<< endl

         <<"\t(2) map properties from region-specific point clouds to CSMP model."<< endl

         <<"\t(3) calculate failure criteria, fracture apertures, and permeabilities for a given in situ stress, mechanical rock properties and fluid pressure."<< endl
   
         <<"\t(4) analyse diagonal-only tensor k_equiv, qfqm, and velocity spectra."<< endl

         <<"\t(5) analyse full-tensor k_equiv."<< endl

         <<"\t(6) output 'thickness' and 'permeability' of selected regions to VTU file."<< endl;

//         <<"\t(6) analyse imbibition relative permeability in 2D using experimentally determined matrix properties (Shaho's simulator)."<< endl

    int exit_code(EXIT_FAILURE);

    // TODO: let CSMP detect whether the CSMP binary model is already there
    try {
          Standard_IO_Handler  stdio;
          const long choice = stdio.RecordIntChoice("CSMP++ DFM_Simulator2D: Enter option:");
          if ( choice < 1L || choice > last_menu_option )
            throw csmp::Exception( FATAL_ERROR, "CSMP++ DFM_Simulator2D",
                                   "option " + to_string(choice) + " is not one of the options 1-" + to_string(last_menu_option) + " of the menu." );

          // tested with 'test_data/Irregular2D-2-frac-model' (model UnitSquareFracs_irregular), with s1 in NE-SW orientation
          const string model_name = stdio.RecordLiteralChoice("CSMP++ DFM_Simulator2D: Enter name of simulation two-dimensional model:");

          switch ( choice ) {
            // 1. Input mesh from ICEMCFD-ANSYS: reading ANSYS-CSP input file set + regions + configuration file,
            //    assign permeability and porosity and setup the model the data from the configuration file.
            // =============================================================================================
            //    (this step is needed if there is not already a 2D DFM model in CSMP native format)
            case 1:
                 if ( convertANSYS2DToCSMPModel( model_name.c_str(), simulation_variable_dataset.c_str() ) )
                   exit_code = EXIT_SUCCESS;
                 break;

            // 2. Assign permeability and porosity data from a point cloud to the CSMP native model
            // =============================================================================================
            // (use this method to model an inhomgeneous or even heterogeneous matrix)
            case 2:
                 cout <<"\nCSMP++ DFM_Simulator2D: mapping property values from points in specific regions to CSMP binary. ";
                 pointPropertyMapping( model_name );
                 exit_code = EXIT_SUCCESS;
                 break;

            // 3. Calculate effective stress and evaluate failure criteria for the fractures
            // =============================================================================================
            case 3:
                 // descends into calculation option submenu
                 fracturePropertyModelling<2>( model_name.c_str() );
                 exit_code = EXIT_SUCCESS;
                 break;

            // 4. Compute Cartesian equivalent permeability & fracture matrix flux ratio (using bfluxes)
            // =============================================================================================
            case 4: {
                 const bool verbose(false), with_vtk_output(true); // verbose: solver diagnostics, not VTK output
                 DFM_PermeabilityAndFluxRatioAnalyzer<2>  analyzer( model_name.c_str(), verbose );
                 analyzer.DiagonalTensorAnalysis( model_name.c_str(), with_vtk_output );
                 exit_code = EXIT_SUCCESS;
                 break;
              }

            // 5. Compute the equivalent permeability & fracture matrix flux ratio (using Durlofsky's method)
            // =============================================================================================
            //    (the output will be a full permeability tensor and directional fracture matrix flux ratio
            case 5:
                 if ( fullTensorPermeability_Durlofsky<2>( model_name.c_str() ) )
                   exit_code = EXIT_SUCCESS;
                 break;

            // 6. Output of 'thickness' (=fracture aperture) and 'permeability for selected regions lower-dim fractures
            // ========================================================================================================
            case 6:
                 if ( outputRegionsToVTU<2>( model_name, stdio ) )
                   exit_code = EXIT_SUCCESS;
                 break;

            default: // excluded by the range check above
                 throw csmp::Exception( FATAL_ERROR, "CSMP++ DFM_Simulator2D", "option " + to_string(choice) + " is not implemented." );
            }
      }

      // catching all possible standard and csmp::Exceptions
      catch( bad_alloc& ba ) {
           cout <<"\nbad_alloc: Memory allocation error caused by: "<< ba.what() << endl;
        }
      catch( bad_cast& ba ) {
           cout <<"\nbad_cast: Type casting error caused by: "<< ba.what() << endl;
        }
      catch( bad_exception& ba ) {
           cout <<"\nbad_exception: Exception error caused by: "<< ba.what() << endl;
        }
      catch( bad_typeid& ba ) {
           cout <<"\nbad_typeid: Type ID error caused by: "<< ba.what() << endl;
        }
      catch( ios_base::failure& ba ) {
           cout <<"\nios_base::failure: Probable I/O error caused by: "<< ba.what() << endl;
        }
      // standard logic errors
      catch( domain_error& ba ) {
           cout <<"\ndomain_error: Logic error caused by: "<< ba.what() << endl;
        }
      catch( invalid_argument& ba ) {
           cout <<"\ninvalid_argument: Logic error caused by: "<< ba.what() << endl;
        }
      catch( length_error& ba ) {
           cout <<"\nlength_error: Logic error caused by: "<< ba.what() << endl;
         }
      catch( out_of_range& ba ) {
           cout <<"\nout_of_range: Logic error caused by: "<< ba.what() << endl;
        }
      // runtime errors
      catch( overflow_error& ba ) {
           cout <<"\noverflow_error: Runtime error caused by: "<< ba.what() << endl;
        }
      catch( range_error& ba ) {
           cout <<"\nrange_error: Runtime error caused by: "<< ba.what() << endl;
        }
      catch( underflow_error& ba ) {
           cout <<"\nunderflow_error: Runtime error caused by: "<< ba.what() << endl;
        }
      catch( Exception& ba ) {
           cout <<"\nException: Exception raised by: "<< ba.What() << endl;
           cout <<"\nDiagnostics:"<< endl;
           ba.Out();
        }
      // any other exception (std::exception after csmp::Exception, which is derived from it)
      catch( const exception& ba ) {
           cout <<"\nexception: Error caused by: "<< ba.what() << endl;
        }
      catch( ... ) {
           cout <<"\nmain: unknown exception."<< endl;
        }

    // exit_code is EXIT_SUCCESS only if the chosen option completed (every exception handler above leaves EXIT_FAILURE)
    if ( exit_code == EXIT_SUCCESS ) cout <<"\nmain: That's it."<< endl;
    else                             cout <<"\nmain: ended with an error."<< endl;
#ifdef CSMP_WITH_PETSC_SOLVER
    PetscFinalize();
#endif
    return exit_code;
    
 } // end main (2D version)
