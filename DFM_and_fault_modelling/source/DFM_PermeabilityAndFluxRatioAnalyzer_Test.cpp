// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  DFM_PermeabilityAndFluxRatioAnalyzer_Test.cpp
//  CSMP_DFM_Analyzer
//
//

#include "DFM_PermeabilityAndFluxRatioAnalyzer_Test.h"
#include "DFM_PermeabilityAndFluxRatioAnalyzer.h"
#include "StatisticalDistributionGenerator.h"
#include "convertANSYS_to_CSMP_model.h"
#include "k_equiv_qfqm_Analysis3D.h"
#include "TestSuite.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace std;

namespace csmp {

/** Unit Testing of StatisticalDistributionGenerator

    1. histogram counts (lower <= x < upper, last bin inclusive), repeated calls, degenerate input
    2. major axis of a 2x2 tensor from the eigen decomposition (as EquivalentPermeabilityTensor::TensorPrincipals)
    3. mean of lognormal random numbers
*/
void StatisticalDistributionGenerator_Test::run()
{
   StatisticalDistributionGenerator stat;
   // 1. ten values 0..9 in five bins of width 1.8: two values per bin
   vector<double> values{ 0., 1., 2., 3., 4., 5., 6., 7., 8., 9. };
   stat.Histogram( values, 5 );
   _test( stat.Frequencies().size() == 5 );
   for ( size_t i=0; i<stat.Frequencies().size(); ++i ) _test( stat.Frequencies()[i] == 2 );
   _equal( stat.Bins().front(), 0.9, 1e-12 );
   _equal( stat.Bins().back(),  8.1, 1e-12 );
   // a second call replaces the results of the first one
   stat.Histogram( values, 2 );
   _test( stat.Frequencies().size() == 2 && stat.Frequencies()[0] == 5 && stat.Frequencies()[1] == 5 );
   // all values equal: one bin; empty input: empty histogram
   vector<double> same( 4, 3.5 ), none;
   stat.Histogram( same, 10 );
   _test( stat.Frequencies().size() == 1 && stat.Frequencies()[0] == 4 );
   stat.Histogram( none, 10 );
   _test( stat.Frequencies().empty() && stat.Bins().empty() );

   // (_equal compares with an absolute tolerance: relative comparisons are made as ratios)

   // 2. tensor [[2,1],[1,2]]: eigenvalues 1 and 3, major axis at 45 degrees
   Matrix A(2,2), Q(2,2);
   A(0,0) = 2.; A(0,1) = 1.; A(1,0) = 1.; A(1,1) = 2.;
   vector<double> w(2, 0.);
   StatisticalDistributionGenerator::EigenDecomposition( A, Q, w );
   _equal( w[0], 1., 1e-10 );
   _equal( w[1], 3., 1e-10 );
   double theta = atan2( Q(1,1), Q(0,1) ) * 180. / M_PI;
   if ( theta < 0. ) theta += 180.;
   _equal( theta, 45., 1e-8 );

   // 3. lognormal deviates with mean 2 and standard deviation 1 (the former 1/2 integer division gave a mean of 2.24)
   srand( 1 );
   double sum = 0.;
   const size_t n = 20000;
   for ( size_t i=0; i<n; ++i ) sum += StatisticalDistributionGenerator::RandomLogNormal( 2., 1. );
   _equal( sum / static_cast<double>(n), 2., 0.03 );

} // run()




DFM_PermeabilityAndFluxRatioAnalyzer_Test::DFM_PermeabilityAndFluxRatioAnalyzer_Test( const string& model_name )
 : model_name_( model_name )
 {
 }


/** Unit Testing
   
    1. conversion of the ANSYS input into a CSMP binary model (non-interactive)
    2. integrity of test model: all perimeter nodes on the box boundaries
    3. conservative and accurate measurement of flux through the model: k_equiv and qf/qm against the analytical solution
    4. correct determination of the fracture void space
    5. k_equiv_qfqm_Analysis3D on the same model
*/
void DFM_PermeabilityAndFluxRatioAnalyzer_Test::run()
{
   // 1. the conversion asks whether to rotate the model and to partition regions: answering 'n' from a string
   istringstream answers( "n\nn\nn\nn\n" );
   streambuf* cin_buffer = cin.rdbuf( answers.rdbuf() );
   const bool converted = convertANSYS3DToCSMPModel( model_name_.c_str(), "CSMP_k_analysis_variables.txt" );
   cin.rdbuf( cin_buffer );
   _test( converted );
   if ( !converted ) return;

   // analytical solution
   const double k_m = 1.0e-21, k_f = 8.33e-8, a = 1.0e-3, H = 100.;
   const double k_parallel = k_m + k_f * a / H;
   const double k_normal   = H / ( (H - a) / k_m + a / k_f );
   const double qfqm       = k_f * a / ( k_m * H );

   {
     DFM_PermeabilityAndFluxRatioAnalyzer<3U>  analyzer( model_name_.c_str(), false );

     // 2. all perimeter nodes of the region "Model" are identified
     _test( analyzer.TestBoundaryIntegrity() );

     // 3. diagonal tensor analysis without VTK output (and hence without questions)
     analyzer.DiagonalTensorAnalysis( model_name_.c_str(), false );
     _equal( analyzer.ResultEquivalentPermeability(0) / k_parallel, 1., 1e-3 );
     _equal( analyzer.ResultEquivalentPermeability(1) / k_normal,   1., 1e-3 );
     _equal( analyzer.ResultEquivalentPermeability(2) / k_parallel, 1., 1e-3 );
     _equal( analyzer.ResultFluxRatio(0) / qfqm, 1., 1e-3 );
     _test(  analyzer.ResultFluxRatio(1) < 1e-3 );
     _equal( analyzer.ResultFluxRatio(2) / qfqm, 1., 1e-3 );
     // total flux = matrix flux + fracture flux; the matrix flux A k_m / mu |grad p| for x: A = 100 x 200 m2
     _equal( analyzer.ResultMatrixFlux(0) / (2.0e4 * (k_m / 1.6e-3) * 9806.65), 1., 1e-3 );
     _equal( analyzer.ResultTotalFlux(0) / (analyzer.ResultMatrixFlux(0) * (1. + qfqm)), 1., 1e-3 );

     // 4. fracture pore volume 10 m3 (1e4 m2 x 1 mm), matrix pore volume 1e5 m3
     _equal( analyzer.FractureVolume(), 10., 1e-6 );
     _equal( analyzer.FractureMatrixVoidRatio() / (10. / (1.0e5 + 10.)), 1., 1e-6 );
   }

   // 5. the stand-alone 3D analysis: qf/qm in the x-direction from its results file
   _test( k_equiv_qfqm_Analysis3D( model_name_.c_str(), false ) == 0 );
   ifstream results( (model_name_ + "-k_equiv_qfqm-properties.text").c_str() );
   _test( results.good() );
   string line;
   double qfqm_x = -1.;
   while ( getline( results, line ) )
     if ( line.find("Fracture-matrix flux ratio") != string::npos ) {
          getline( results, line ); // "in the x-direction: <value>"
          const size_t colon = line.find(':');
          if ( colon != string::npos ) qfqm_x = atof( line.substr(colon+1).c_str() );
          break;
       }
   _equal( qfqm_x / qfqm, 1., 1e-3 );

} // run()


} // end csmp
