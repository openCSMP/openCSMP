// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Averaging_Example.h"

#include "ANSYS_Model2D.h"
#include "Region.h"
#include "VTU_Interface.h"
#include "PL_Utilities.h"

#include <map>
#include <utility>

using namespace std;

namespace csmp {

void Averaging_Example::Specifications()
  {
    SetTitle( "Extrapolation & Averaging" );
    SetDifficulty( 2 );
    SetCategory( "Software Functionality" );
    AddAuthor( "P. Lang" );
    AddDescription( "Comparison of element to node extrapolation approaches: inverse-distance weighting vs. element-volume weighting" );
    AddDescription( "the element field 'fluid volume source' (constant 1, then randomly perturbed by up to 20 %) is extrapolated to the nodes" );
    AddDescription( "'ExtrapolationByCount': arithmetic average of the adjacent element values (equal weights)" );
    AddDescription( "Illustration of VTU Interface" );
    AddDescription( "source in: Averaging_Example.cpp" );
    AddRequirement( "file set: 'LeftRight'");
    AddRequirement( "CSMP-1phase-variables.txt");
  }



/**
    Visualisation of element-to-node extrapolation options within csmp.

    Steps: read the model (default 'LeftRight'), set "fluid volume source" = 1 in all elements, extrapolate it to the
    nodes by inverse distance (vₙ = Σₑ (vₑ/dₑₙ) / Σₑ (1/dₑₙ)) and by element volume (vₙ = Σₑ (vₑ Vₑ) / Σₑ Vₑ), write VTU files
    (time index 0); then subtract a uniform random value in [0, 0.2·max] from each element value (randomPerturb), repeat the
    extrapolation and write VTU files with time index 1. "nodal fluid volume source count" is the arithmetic average of the adjacent element values.
*/
/// arithmetic average of the values of the elements sharing a node (equal weights, "by count")
static void extrapolateByCount( Model<2U>& model, Region<2U>& region, const char* eprop, const char* nprop )
{
    const csmp::Index e_key( model.Database().StorageKey( eprop ) );
    const csmp::Index n_key( model.Database().StorageKey( nprop ) );
    std::map<const Node<2U>*, std::pair<double,size_t>> sums;
    for ( auto& e : region.CellVector() )
      for ( uint32_t i{0U}; i < e->Nodes(); ++i ) {
           auto& s = sums[ e->N(i) ];
           s.first += e->Read( e_key );
           ++s.second;
        }
    for ( auto& n : region.NodeVector() ) {
         const auto it = sums.find( n );
         if ( it != sums.end() && it->second.second > 0 )
           n->Store( n_key, makeScalar( n->Status( n_key ), it->second.first / static_cast<double>( it->second.second ) ) );
      }
}


void Averaging_Example::Run()
{
  string model_name;

#ifdef USE_ANSYS_INPUT_FILE
  // choose an input model with large variations in element size to maximise the difference between the different
  // extrapolation approaches
  cout<< "\nPlease enter the name of ANSYS input model: "<<endl;
  cin >> model_name;
  // initializing model and properties
  ANSYS_Model2D model( model_name.c_str(), "CSMP-1phase-variables.txt", true );
#else
  cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'LeftRight':"<<endl;
  cin.ignore();
  getline(cin, model_name);
  if (model_name.length() == 0) model_name = "LeftRight";

  //find the name of current example source file
  string file_name = GetExampleFileName(__FILE__);
  string variable_file = "CSMP-1phase-variables.txt";
  //create of directory with current example name, go into this directory, and copy input files into it.
  CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file);
  //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
  Model<2U>  model(model_name, variable_file);
#endif
  PropertyHandle<2U> sourceSink( model, "fluid volume source", SCALAR, ELEMENT );
  PropertyHandle<2U> nodalSourceSinkByDistance( model, "nodal fluid volume source distance", SCALAR, NODE );
  PropertyHandle<2U> nodalSourceSinkByVolume( model, "nodal fluid volume source volume", SCALAR, NODE );
  PropertyHandle<2U> nodalSourceSinkByCount( model, "nodal fluid volume source count", SCALAR, NODE );

  // resetting target variables
  nodalSourceSinkByDistance = 0.;
  nodalSourceSinkByVolume = 0.;
  nodalSourceSinkByCount = 0.;

  // setting source variables
  sourceSink = 1.;

  // setting up VTU interface for visualization
  VTU_Interface<2U> vtu( model, "Extrapolation Comparison" );

  // creating a reference to the model region
  Region<2U>& region( model.Region( "Model" ) );

  // using the ModelSubDomain methods to extrapolate single-valued field (default by_distance=true: inverse-distance weighting;
  // false: element-volume weighting)
  region.ExtrapolateCellToNodeProperty( "fluid volume source", "nodal fluid volume source distance" );
  region.ExtrapolateCellToNodeProperty( "fluid volume source", "nodal fluid volume source volume", false );
  // arithmetic average of the adjacent element values (equal weights)
  extrapolateByCount( model, region, "fluid volume source", "nodal fluid volume source count" );

  // output
  vtu.OutputDataToVTU( "ExtrapolationByDistance", "nodal fluid volume source distance", "Model", static_cast<int>(0) );
  vtu.OutputDataToVTU( "ExtrapolationByVolume", "nodal fluid volume source volume", "Model", static_cast<int>(0) );
  vtu.OutputDataToVTU( "ExtrapolationByCount", "nodal fluid volume source count", "Model", static_cast<int>(0) );

  // creating a perturbed field and extrapolating this: each element value is reduced by a uniform random value in [0, 0.2·max]
  randomPerturb( model, "fluid volume source", 20. );

  // weighting each element value by the inverse distance 1/d from its barycentre to the node
  const bool by_distance{true};
  region.ExtrapolateCellToNodeProperty( "fluid volume source", "nodal fluid volume source distance", by_distance );
  // weighting by element area (volume in 2D) (opposite effect: large elements dominate)
  region.ExtrapolateCellToNodeProperty( "fluid volume source", "nodal fluid volume source volume", false );
  // equal weights for all adjacent elements
  extrapolateByCount( model, region, "fluid volume source", "nodal fluid volume source count" );

  vtu.OutputDataToVTU( "PerturbedFluidVolumeSource", "fluid volume source", "Model", static_cast<int>(1) );
  vtu.OutputDataToVTU( "ExtrapolationByDistance", "nodal fluid volume source distance", "Model", static_cast<int>(1) );
  vtu.OutputDataToVTU( "ExtrapolationByVolume", "nodal fluid volume source volume", "Model", static_cast<int>(1) );
  vtu.OutputDataToVTU( "ExtrapolationByCount", "nodal fluid volume source count", "Model", static_cast<int>(1) );

  filesystem::current_path("../../example_inputs/");

}

} // csmp
