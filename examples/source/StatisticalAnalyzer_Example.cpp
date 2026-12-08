// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "StatisticalAnalyzer_Example.h"

#include "CSMP_definitions.h"
#include "ANSYS_Interface.h"
#include "ModelTopology.h"
#include "VSet.h"
#include "StatisticalAnalyzer.h"
#include "Model.h"
#include "Region.h"

using namespace std;

namespace csmp{

void StatisticalAnalyzer_Example::Specifications()
{
  SetTitle( "StatisticalAnalyzer: creation of porosity histograms" );
  SetDifficulty( 2 );
  SetCategory( "Software Functionality" );
  AddAuthor( "Shaho" );
  AddDescription( "source in: StatisticalAnalyzer_Example.cpp" );
  AddDescription( "assigns a random, normally distributed element porosity (mean 0.5, σ = 0.1, truncated to [0,1]) and generates per-region histograms (30 equal bins on [0,1]) with csmp::StatisticalAnalyzer" );
  AddDescription( "output: Maple abundance polygons <region>_porosity.txt (e.g. M_LEFT_porosity.txt, M_RIGHT_porosity.txt)" );
  AddRequirement( "LeftRight (CSMP native format files)" );
  AddRequirement( "variable file (StatisticalAnalyzer_Example-variables.txt)" );
}



/**
    Reads the 2D CSMP native model (default 'LeftRight'), assigns a normally distributed
    random porosity to each element and outputs porosity histograms for each region.
*/
void StatisticalAnalyzer_Example::Run()
{
  /*
  const bool          isoparametric(true);
  ANSYS_Interface     mesh_interface(isoparametric);
  VSet<2U>            mesh_container;
  ModelTopology       mesh_topology(isoparametric);


  string model_name("undefined");
  cout << "Enter name of model: ";
  cin >> model_name;

  const bool binary_file( true );
  mesh_interface.Read_ANSYS_Mesh( model_name.c_str(), mesh_container, mesh_topology, binary_file, true );

  Model<2U> reservoir_model( mesh_topology, mesh_container, "StatisticalAnalyzer_Example-variables.txt", true );
  */

  string model_name;
  cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'LeftRight':"<<endl;
  cin.ignore();
  getline(cin, model_name);
  if (model_name.length() == 0) model_name = "LeftRight";

  //find the name of current example source file
  string file_name = GetExampleFileName(__FILE__);
  string variable_file = "StatisticalAnalyzer_Example-variables.txt";
  //create of directory with current example name, go into this directory, and copy input files into it.
  CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file);  // no configuration file needed
  //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
  Model<2U>  reservoir_model(model_name, variable_file);

  Region<2>& regionref = reservoir_model.Region("Model");

  Index porosity_key = reservoir_model.Database().StorageKey("porosity");

  for ( auto it=regionref.CellsBegin(); it!=regionref.CellsEnd(); it++ )
  {
      double porosity = NormalDistributionGenerator(0.5, 0.1, 0, 1);
      (*it)->Store( porosity_key, makeScalar(PLAIN, porosity) );
  }


  StatisticalAnalyzer<2U>                  porosity_histogram(reservoir_model);
  HistogramBins                            bins;
  map<string,pair<HistogramBins,size_t> >  porosity_results;

  /*
  option 1
  this method reads a histogram bin file with the following format

  'myfile.bins'
  8
  1.0e-5
  2.0e-5
  4.0e-5
  6.0e-5
  8.0e-5
  1.0e-4
  2.0e-4
  6.0e-4

  flux_histogram.DefineBins( "porosity_histogram.bins", bins );
  */

  // option 2
  porosity_histogram.DefineBins( 0., 1., 30, bins );

  //                                               input property
  porosity_histogram.RegionPropertyHistogramsElement( "porosity", bins, porosity_results );
  //                                                             output file name                   log10_of_bin_values
  porosity_histogram.OutputRegionPropertyAbundancePolygonsMaple( "porosity", bins, porosity_results, false );

  filesystem::current_path("../../example_inputs/");

} // Run()






/**
     Generates a normally distributed random value (Box–Muller transform,
     z = √(−2 ln x₁)·cos(2π x₂) or sin(2π x₂)), result = mean + z·sd,
     redrawn until minimum ≤ result ≤ maximum.
*/
double StatisticalAnalyzer_Example::NormalDistributionGenerator( double mean, double sd,
                                                                  double minimum, double maximum )
{
  static unsigned int counter( 1U );
  double result( 0. );

  do
  {
      double x1 ( (double)rand() / (double)RAND_MAX );
      double x2 ( (double)rand() / (double)RAND_MAX );

      if ( ( counter % 2 ) == 0 )
          result = sqrt(-2. * log(x1)) * sin(2 * 3.14159265 * x2);
      else
          result = sqrt(-2. * log(x1)) * cos(2 * 3.14159265 * x2);

      result = mean + result * sd;
      counter++;

  } while ( ( result < minimum ) || ( result > maximum ) );

  return result;
}

} // csmp
