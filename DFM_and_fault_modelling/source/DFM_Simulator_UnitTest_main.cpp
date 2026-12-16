// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  DFM_Simulator_UnitTest_main.cpp
//  CSMP_DFM_Analyzer
//
//  usage: csmp_DFM_unit_tests [input directory]
//  The ANSYS input files of the test model, CSMP_k_analysis_variables.txt and flux_histogram.bins are copied from the
//  input directory (e.g. DFM_and_fault_modelling/test_data/box_hrz_fault_model2) into the working directory, where
//  all outputs are written. Without argument the files must already be in the working directory.
//  Returns 0 if all tests pass, 1 otherwise.
//

#include "DFM_PermeabilityAndFluxRatioAnalyzer_Test.h"
#include "TestSuite.h"

#ifdef CSMP_WITH_PETSC_SOLVER
#include <petscsys.h>
#endif

#include <filesystem>
#include <iostream>

using namespace std;
using namespace csmp;

int main( int argc, char** argv )
{
#ifdef CSMP_WITH_PETSC_SOLVER
  PetscInitializeNoArguments();
#endif
  const string model_name("box_hrz_fault");
  if ( argc > 1 ) {
       const filesystem::path input_dir( argv[1] );
       for ( const string& file : { model_name + ".asc", model_name + ".dat", model_name + "-regions.txt",
                                    model_name + "-configuration.txt", string("CSMP_k_analysis_variables.txt"),
                                    string("flux_histogram.bins") } ) {
            error_code ec;
            filesystem::copy_file( input_dir / file, file, filesystem::copy_options::overwrite_existing, ec );
            if ( ec ) {
                 cerr <<"\nDFM unit tests: cannot copy "<< (input_dir / file) <<": "<< ec.message() << endl;
                 return 1;
              }
         }
    }

  long failed{0};
  {
    TestSuite s("DFM equivalent permeability tests", &cout );
    s.addTest( new StatisticalDistributionGenerator_Test() );
    s.addTest( new DFM_PermeabilityAndFluxRatioAnalyzer_Test( model_name ) );
    s.run();
    failed = s.report();
    s.free();
  }
#ifdef CSMP_WITH_PETSC_SOLVER
  PetscFinalize();
#endif
  return failed == 0 ? 0 : 1;
 
} // end testing
