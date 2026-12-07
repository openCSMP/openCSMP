// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Interfaces_Example.h"

// for creating and changing directories etc.
#include <filesystem>
using namespace std::filesystem;

// CSMP Interfaces
#include "ANSYS_Model2D.h"
#include "ANSYS_Model3D.h"
#include "TRIANGLE_Interface.h"
#include "Triangulator.h"
#include "Quadrilaterator.h"
#include "VSetConverter.h"
#include "ModelTopology.h"
#include "SKUA_InputCheck.h"
#include "EclipseModel.h"
#include "IntrepidInterface.h"
#include "RhinoSurfaceReader.h"
#include "Exception.h"

#include "Standard_IO_Handler.h"
#include "VTU_Interface.h"
#include "TextInterface.h"
#include "convertColorToPermeability.h"


using namespace std;

namespace csmp{

void Interfaces_Example::Specifications()
{
  SetTitle( "Build CSMP native format models using various interfaces");
  SetDifficulty( 1 );
  SetCategory( "Input / Output Interfaces" );
  AddAuthor( "Qi Shao" );
  AddDescription( "Build CSMP native format models (binary files) using various interfaces, including ANSYS, SKUA, ECLIPSE, RHINO, TRIANGLE, etc.");
  AddDescription( "These CSMP native format models are to be used in other examples");
  AddDescription( "Interactive menu: choose an interface and model, or 10 = build all models (Eclipse and GeoModeller" );
  AddDescription( "models are excluded as they currently fail; Rhino only via option 9); optional region-id VTU output." );
  AddDescription( "Native models (*.vset, *_boundaries.dat, *_regions.dat, *_variables.dat) are written to example_inputs/csmp_native_format_models/" );
  AddRequirement( "input mesh files in example_inputs/input_meshes/ (ANSYS .asc/.dat, Triangle .node/.ele/..., SKUA, .grdecl, .mesh, .raw, pixel images)" );
  AddRequirement( "initial-variables.txt and SKUA_model-variables.txt in example_inputs/input_meshes/" );
} 


/**
    Builds CSMP native format models (binary files) using various interfaces, including ANSYS, SKUA, ECLIPSE, RHINO, TRIANGLE, etc.
    User can select which model to build or build all the models that shall be used in other examples.
    For this purpose, existing "default" files from the directory example_inputs/ will be used.
    
    @attention To run the OpenCSMP examples, please copy the 'example_inputs/' directory to a location outside of the open-csmp repository
    as you do not want the repository to track your experimentation with the examples..
    Set this new directory as the working directory of your IDE (CLion, XCode, QT_Creator, MS Vis Studio etc.).
    Look at the sub directories of example_inputs/ after running the example. They should contain:

	- "input_meshes/" contains mesh files that can be read by OpenCSMP interfaces;

	- 'csmp_native_format_models/' that contains OpenCSMP native format binary files (*.vset and *.dat files);

	- 'variables_and_configuration_files/' (*.txt files) containing variable lists and model configuration files.

 - 'bitmaps_and_other/' contains misc files that can serve the creation of CSMP native models

  @note Typically the name of these files represents the name of the model with an argument like '-variables.txt' of '-configuration.txt' see CSMP users guide.

  Unlike the other examples, this Run() function does not create an 'example_outputs/<example_name>/' directory.
  It will:

	1) change into 'example_inputs/input_meshes/' and read the selected mesh files there
     (using 'initial-variables.txt', or 'SKUA_model-variables.txt' for SKUA models, from the same directory);

	2) write the native model files (<model>.vset, <model>_boundaries.dat, <model>_regions.dat, <model>_variables.dat)
     to 'example_inputs/csmp_native_format_models/' (created if needed; existing files are overwritten);

	3) optionally write '<model>-region_id_Model_(REGION).vtu' there to visualise the unique regions.

  The other examples (e.g. ErrorMetric, LinearElasticity, ParallelPlateFracture, Geothermal) then create
  'example_outputs/<example_name>/' and copy these native model files into it.

  @note to use your own inputs, please copy the input files into corresponding sub directories of 'example_inputs/'
  
  @attention Again: do not create your working directory anywhere inside the cloned open-csmp repository!

*/
void Interfaces_Example::Run()
{
  // checking working directory and illustrating C++ exception handling
  try {
      // set path to current directory 'input_meshes/'
      if(!is_directory("input_meshes")) {
        string message("\nInterfaces_Example::Run(): 'input_meshes/' directory is missing from your current working directory: '");
        message += (current_path()).string();
        message += "'\n\nPlease start the examples with  --workspace <directory that contains example_inputs/>  or set the working directory to that 'example_inputs/' directory \n\t (refer to openCSMP/examples/README.md)\n";
        throw std::runtime_error(message);
      } else current_path("input_meshes");
    }
  catch( const std::exception& ex ) {
      cerr <<"\nInterfaces_Example::Run: caught runtime error: "<< ex.what() << endl;
      throw csmp::Exception( FATAL_ERROR, "Interfaces_Example::Run", "Terminating examples program.");
    }

  Standard_IO_Handler  stdio;
  output_vtu_ = stdio.YesNo("\nDo you want to output vtu files for visualisation?");
  cout.flush();

  do {
    cout << "\nPlease select from the following options (-1 to get back):" << endl;
    cout << "  Build CSMP native format models from: " << endl;
    cout << "    1.) ANSYS 2D model" << endl;
    cout << "    2.) ANSYS 3D model" << endl;
    cout << "    3.) TRIANGLE" << endl;
    cout << "    4.) Triangulator" << endl;
    cout << "    5.) Quadrilaterator" << endl;
    cout << "    6.) gOcad_SKUA" << endl;
    cout << "    7.) Eclipse" << endl;
    cout << "    8.) GeoModeller" << endl;
    cout << "    9.) Rhinoceros" << endl;
    cout << "    10.) Build all models" << endl;

    int option(0U);
    cin >> option;

    //ANSYS 2D models
    if (option == 1) {
      do {
        cout << "\nPlease choose from the following ANSYS 2D models (-1 to get back)" << endl;
        cout << "      1.) box2d_fault" << endl;
        cout << "      2.) pores" << endl;
        cout << "      3.) 2000x1000_mesh" << endl;
        cout << "      4.) Jura-slope1" << endl;
        cout << "      5.) LeftRight" << endl;
        cout << "      6.) fractured_slate" << endl;
        cout << "      7.) build all above models" << endl;
        cout << "      8.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromANSYS2DModel("box2d_fault");
        else if (sub_option == 2) BuildFromANSYS2DModel("pores");
        else if (sub_option == 3) BuildFromANSYS2DModel("2000x1000_mesh");
        else if (sub_option == 4) BuildFromANSYS2DModel("Jura-slope1");
        else if (sub_option == 5) BuildFromANSYS2DModel("LeftRight");
        else if (sub_option == 6) BuildFromANSYS2DModel("fractured_slate");
        else if (sub_option == 7) {
          BuildFromANSYS2DModel("box2d_fault");
          BuildFromANSYS2DModel("pores");
          BuildFromANSYS2DModel("2000x1000_mesh");
          BuildFromANSYS2DModel("Jura-slope1");
          BuildFromANSYS2DModel("LeftRight");
          BuildFromANSYS2DModel("fractured_slate");
        } else if (sub_option == 8) {
          cerr << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromANSYS2DModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
    //ANSYS 3D models
    else if (option == 2) {
      do {
        cout << "\nPlease choose from the following ANSYS 3D models (-1 to get back)" << endl;
        cout << "      1.) hex2_3" << endl;
        cout << "      2.) prism_test" << endl;
        cout << "      3.) fracs4" << endl;
        cout << "      4.) one_sphere_0.45_tetra" << endl;
        cout << "      5.) FracBox" << endl;
        cout << "      6.) 3D_box" << endl;
        cout << "      7.) tubes_quadra_linearized" << endl;
        cout << "      8.) build all above models" << endl;
        cout << "      9.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromANSYS3DModel("hex2_3");
        else if (sub_option == 2) BuildFromANSYS3DModel("prism_test");
        else if (sub_option == 3) BuildFromANSYS3DModel("fracs4");
        else if (sub_option == 4) BuildFromANSYS3DModel("one_sphere_0.45_tetra");
        else if (sub_option == 5) BuildFromANSYS3DModel("FracBox");
        else if (sub_option == 6) BuildFromANSYS3DModel("3D_box");
        else if (sub_option == 7) BuildFromANSYS3DModel("tubes_quadra_linearized");
        else if (sub_option == 8) {
          BuildFromANSYS3DModel("hex2_3");
          BuildFromANSYS3DModel("prism_test");
          BuildFromANSYS3DModel("fracs4");
          BuildFromANSYS3DModel("one_sphere_0.45_tetra");
          BuildFromANSYS3DModel("FracBox");
          BuildFromANSYS3DModel("3D_box");
          BuildFromANSYS3DModel("tubes_quadra_linearized");
        } else if (sub_option == 9) {
          cerr << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromANSYS3DModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
    //TRIANGLE models
    else if (option == 3) {
      do {
        cout << "\nPlease choose from the following TRIANGLE models (-1 to get back)" << endl;
        cout << "      1.) well.1" << endl;
        cout << "      2.) veins_20k.1" << endl;
        cout << "      3.) frac30.1" << endl;
        cout << "      4.) blunt30deg.1" << endl;
        cout << "      5.) topo.1" << endl;
        cout << "      6.) example21.1" << endl;
        cout << "      7.) build all above models" << endl;
        cout << "      8.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromTRIANGLEModel("well.1");
        else if (sub_option == 2) BuildFromTRIANGLEModel("veins_20k.1");
        else if (sub_option == 3) BuildFromTRIANGLEModel("frac30.1");
        else if (sub_option == 4) BuildFromTRIANGLEModel("blunt30deg.1");
        else if (sub_option == 5) BuildFromTRIANGLEModel("topo.1");
        else if (sub_option == 6) BuildFromTRIANGLEModel("example21.1");
        else if (sub_option == 7) {
          BuildFromTRIANGLEModel("well.1");
          BuildFromTRIANGLEModel("veins_20k.1");
          BuildFromTRIANGLEModel("frac30.1");
          BuildFromTRIANGLEModel("blunt30deg.1");
          BuildFromTRIANGLEModel("topo.1");
          BuildFromTRIANGLEModel("example21.1");
        } else if (sub_option == 8) {
          cerr << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromTRIANGLEModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
    //Triangulator models
    else if (option == 4) {
      do {
        cout << "\nPlease choose from the following Triangulator models (-1 to get back)" << endl;
        cout << "      1.) tutorial1_input" << endl;
        cout << "      2.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromTriangulatorModel("tutorial1_input", 100., 80.);
        else if (sub_option == 2) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          double x, y;
          cout << "\n        Please type in the x- and y-dimensions of your model (in m): " << endl;
          cin >> x;
          cin >> y;
          BuildFromTriangulatorModel(model_name, x, y);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
    //Quadrilaterator models
    else if (option == 5) {
      do {
        cout << "\nPlease choose from the following Quadrilaterator models (-1 to get back)" << endl;
        cout << "      1.) tutorial2_input" << endl;
        cout << "      2.) tutorial2_input_20x20" << endl;
        cout << "      3.) build all above models" << endl;
        cout << "      4.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromQuadrilateratorModel("tutorial2_input", 10., 10.);
        else if (sub_option == 2) BuildFromQuadrilateratorModel("tutorial2_input_20x20", 20., 20.);
        else if (sub_option == 3) {
          BuildFromQuadrilateratorModel("tutorial2_input", 10., 10.);
          BuildFromQuadrilateratorModel("tutorial2_input_20x20", 20., 20.);
        }
        else if (sub_option == 4) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          double x, y;
          cout << "\n        Please type in the x- and y-dimensions of your model (in m): " << endl;
          cin >> x;
          cin >> y;
          BuildFromQuadrilateratorModel(model_name, x, y);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
    //gOcad_SKUA models
    else if (option == 6) {
      do {
        cout << "\nPlease choose from the following SKUA models (-1 to get back)" << endl;
        cout << "      1.) SKUA_boundary_and_split_boundary" << endl;
        cout << "      2.) SKUA_box_shaped_with_split_boundary" << endl;
        cout << "      3.) SKUA_cross_bedded_xsmall" << endl;
        cout << "      4.) SKUA_intersecting_split_boundary_surfaces" << endl;
        cout << "      5.) SKUA_model" << endl;
        cout << "      6.) SKUA_split_boundary_layer" << endl;
        cout << "      7.) SKUA_split_boundary_layer_with_well" << endl;
        cout << "      8.) SKUA_split_boundary_surface" << endl;
        cout << "      9.) SKUA_box_snowflake_split_boundaries" << endl;
        cout << "      10.) build all above models" << endl;
        cout << "      11.) specify another model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromSKUAModel<3U>("SKUA_boundary_and_split_boundary");
        else if (sub_option == 2) BuildFromSKUAModel<3U>("SKUA_box_shaped_with_split_boundary");
        else if (sub_option == 3) BuildFromSKUAModel<3U>("SKUA_cross_bedded_xsmall");
        else if (sub_option == 4) BuildFromSKUAModel<3U>("SKUA_intersecting_split_boundary_surfaces");
        else if (sub_option == 5) BuildFromSKUAModel<3U>("SKUA_model");
        else if (sub_option == 6) BuildFromSKUAModel<3U>("SKUA_split_boundary_layer");
        else if (sub_option == 7) BuildFromSKUAModel<3U>("SKUA_split_boundary_layer_with_well");
        else if (sub_option == 8) BuildFromSKUAModel<3U>("SKUA_split_boundary_surface");
        else if (sub_option == 9) BuildFromSKUAModel<3U>("SKUA_box_snowflake_split_boundaries");
        else if (sub_option == 10) {
          BuildFromSKUAModel<3U>("SKUA_boundary_and_split_boundary");
          BuildFromSKUAModel<3U>("SKUA_box_shaped_with_split_boundary");
          BuildFromSKUAModel<3U>("SKUA_cross_bedded_xsmall");
          BuildFromSKUAModel<3U>("SKUA_intersecting_split_boundary_surfaces");
          BuildFromSKUAModel<3U>("SKUA_model");
          BuildFromSKUAModel<3U>("SKUA_split_boundary_layer");
          BuildFromSKUAModel<3U>("SKUA_split_boundary_layer_with_well");
          BuildFromSKUAModel<3U>("SKUA_split_boundary_surface");
          BuildFromSKUAModel<3U>("SKUA_box_snowflake_split_boundaries");
        } else if (sub_option == 11) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromSKUAModel<3U>(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
      //Eclipse model
    else if (option == 7) {
      do {
        cout << "\nPlease choose from the following options (-1 to get back)" << endl;
        cout << "      1.) create CSMP native model from Eclipse model 'NPD5.grdecl'" << endl;
        cout << "      2.) specify another Eclipse model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromEclipseModel("NPD5");
        else if (sub_option == 2) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromEclipseModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
      //GeoModeller
    else if (option == 8) {
      do {
        cout << "\nPlease choose from the following options (-1 to get back)" << endl;
        cout << "      1.) create CSMP native model from GeoModeller model 'Mansfield_H8_NoOrphans.mesh'" << endl;
        cout << "      2.) specify another GeoModeller model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromGeoModellerModel("Mansfield_H8_NoOrphans.mesh");
        else if (sub_option == 2) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromGeoModellerModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
      //Rhino model
    else if (option == 9) {
      do {
        cout << "\nPlease choose from the following options (-1 to get back)" << endl;
        cout << "      1.) create CSMP native model from Rhino model 'example20.raw'" << endl;
        cout << "      2.) specify another Rhino model name" << endl;
        int sub_option(0U);
        cin >> sub_option;
        if (sub_option == 1) BuildFromRhinoModel("example20");  // RhinoSurfaceReader appends ".raw"
        else if (sub_option == 2) {
          cout << "\n        Please type in a model name" << endl;
          string model_name;
          cin >> model_name;
          BuildFromRhinoModel(model_name);
        } else if (sub_option == -1) break;
        else {
          cerr << "Wrong number, please type in a right number from the following options" << endl;
          continue;
        }
      } while(true);
      continue;
    }
      //Build all models
    else if (option == 10) {
      BuildFromANSYS2DModel("box2d_fault");
      BuildFromANSYS2DModel("pores");
      BuildFromANSYS2DModel("2000x1000_mesh");
      BuildFromANSYS2DModel("Jura-slope1");
      BuildFromANSYS2DModel("LeftRight");
      BuildFromANSYS2DModel("fractured_slate");

      BuildFromANSYS3DModel("hex2_3");
      BuildFromANSYS3DModel("prism_test");
      BuildFromANSYS3DModel("fracs4");
      BuildFromANSYS3DModel("one_sphere_0.45_tetra");
      BuildFromANSYS3DModel("FracBox");
      BuildFromANSYS3DModel("3D_box");
      BuildFromANSYS3DModel("tubes_quadra_linearized");

      BuildFromTRIANGLEModel("well.1");
      BuildFromTRIANGLEModel("veins_20k.1");
      BuildFromTRIANGLEModel("frac30.1");
      BuildFromTRIANGLEModel("blunt30deg.1");
      BuildFromTRIANGLEModel("topo.1");
      BuildFromTRIANGLEModel("example21.1");

      BuildFromTriangulatorModel("tutorial1_input", 100., 80.);

      BuildFromQuadrilateratorModel("tutorial2_input", 10., 10.);
      BuildFromQuadrilateratorModel("tutorial2_input_20x20", 20., 20.);

      BuildFromSKUAModel<3U>("SKUA_boundary_and_split_boundary");
      BuildFromSKUAModel<3U>("SKUA_box_shaped_with_split_boundary");
      BuildFromSKUAModel<3U>("SKUA_cross_bedded_xsmall");
      BuildFromSKUAModel<3U>("SKUA_intersecting_split_boundary_surfaces");
      BuildFromSKUAModel<3U>("SKUA_model");
      BuildFromSKUAModel<3U>("SKUA_split_boundary_layer");
      BuildFromSKUAModel<3U>("SKUA_split_boundary_layer_with_well");
      BuildFromSKUAModel<3U>("SKUA_split_boundary_surface");
      BuildFromSKUAModel<3U>("SKUA_box_snowflake_split_boundaries");

// TODO:      BuildFromEclipseModel("NPD5"); // fails to build NPD5 in ConstructPillarsAndColumns()

// TODO:      BuildFromGeoModellerModel("Mansfield_H8_NoOrphans.mesh"); // fails in MeshManager::Initialise()

// TODO:      BuildFromRhinoModel("example20"); // works again via menu option 9 (CreateNeighborPData fixed); not yet part of 'build all'

      break;
    }
    //quit
    else if (option == -1) break;
    //re-select
    else {
      cerr << "Wrong number, please type in a right number from the following options" << endl;
      continue;
    }
  } while(true);

} // Run()



/**
   helper function that navigates to input_meshes/ directory to retrieve input files

  @note getting info where we are in the directory tree
  path currrentPath = current_path();
  cout << "exists() = " << exists(currrentPath) << "\n"
     << "root_name() = " << currrentPath.root_name() << "\n"
     << "root_path() = " << currrentPath.root_path() << "\n"
     << "relative_path() = " << currrentPath.relative_path() << "\n"
     << "parent_path() = " << currrentPath.parent_path() << "\n"
     << "filename() = " << currrentPath.filename() << "\n"
     << "stem() = " << currrentPath.stem() << "\n"
     << "extension() = " << currrentPath.extension() << "\n";
*/
static bool stayInInputMeshes() {
    if ( current_path().filename() != "input_meshes" ) {
         assert( current_path().filename() == "example_inputs" );
         if ( exists(current_path()) && is_directory(current_path()) ) {
              // switching into input_meshes/  directory
              const bool directory_existed_before = !create_directory("input_meshes");
              if ( !directory_existed_before )
                throw runtime_error("Interfaces_Example::BuildFromANSYS2DModel: directory 'input_meshes/' did not exist but was now created.");
              current_path("input_meshes");
              cerr <<"\nBuildFromANSYS2DModel: currently in directory: "<< current_path().string();
           }
      }
    return true;
 }


/// helper function that creates output subdirectory at the same level as 'input_meshes' to store native model files
static void createAndMoveToNativeBinaryFileDirectory() {
    current_path("../");
    create_directory("csmp_native_format_models");
    current_path("csmp_native_format_models");
 }



void Interfaces_Example::BuildFromANSYS2DModel(const string& model_name) {
  cout<<"\nStart building ANSYS 2D model '"<<model_name<<"'..."<<endl;
  const string variables_file = "initial-variables.txt";
  stayInInputMeshes();
  
  ANSYS_Model2D model( model_name.c_str(), variables_file.c_str() );
  
  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nANSYS 2D model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


void Interfaces_Example::BuildFromANSYS3DModel(const string& model_name) {
  cout<<"\nStart building ANSYS 3D model '"<<model_name<<"'..."<<endl;
  const string variables_file = "initial-variables.txt";
  stayInInputMeshes();
  
  ANSYS_Model3D model( model_name.c_str(), variables_file.c_str() );

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nANSYS 3D model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


void Interfaces_Example::BuildFromTRIANGLEModel(const string& model_name) {
  cout<<"\nStart building TRIANGLE model '"<<model_name<<"'..."<<endl;
  TRIANGLE_Interface  mesh_interface;
  VSet<2U>            mesh_container;
  VSetConverter       mesh_converter;
  stayInInputMeshes();

  mesh_interface.ReadTriangle2DMesh( model_name.c_str(), mesh_container );
  mesh_converter.ConvertLinearToQuadraticTriangles( mesh_container );
  const string variables_file = "initial-variables.txt";
  
  Model<2U>   model( mesh_container, variables_file.c_str() );

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  model.Name(model_name.c_str());
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nTRIANGLE model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


void Interfaces_Example::BuildFromTriangulatorModel(const string& model_name, double extent1, double extent2) {
  cout << "\nStart building Triangulator model '" << model_name << "'..." << endl;
  stayInInputMeshes();

  // 0.1 Reading a pixelated permeability image ASCII file into the new Matrix 'pixelcolors'
  size_t m, n;
  TextInterface().SizeofPixelTextImage256( model_name.c_str(), m, n );
  cout <<"\nreadTextPixelData: The size (in pixels) of the input image is: "<< n <<"h x "<< m;
  cout <<"v"<< endl;
  Matrix  pixelcolors(m,n);
  TextInterface().ReadPixelTextImage256( model_name.c_str(), pixelcolors );

  // 0.2 Converting the 256-color values into permeabilities
  convertColorToPermeability( 1., pixelcolors );

  // 0.3 Building a 2d mesh of triangular elements, incorporating the
  //    permeability data and the boundary conditions. The mesh is
  //    stored in the VSet object 'vset'
  VSet<2U>  vset;
  Triangulator().TrianglesFromRegularGrid( pixelcolors, vset );

  // 0.4 Scaling the geometrical input object that will become the Region
  //    The origin of the object is assumed to be zero.
  double zero(0.);
  vset.ScaleCoordinateToRange( 'x', zero, extent1 );
  vset.CoordinateRange( 'x', zero, extent1 );
  cout <<"\nAssigned X range: "<< zero <<" to "<< extent1 << " meter." << endl;
  vset.ScaleCoordinateToRange( 'y', zero, extent2 );
  vset.CoordinateRange( 'y', zero, extent2 );
  cout <<"\nAssigned Y range: "<< zero <<" to "<< extent2 << " meter." << endl;

  const string variables_file = "initial-variables.txt";
  
  Model<2U> model( vset, variables_file.c_str() );

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  model.Name(model_name.c_str());
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nTriangulator model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


void Interfaces_Example::BuildFromQuadrilateratorModel(const string& model_name, double x, double y) {
  cout << "\nStart building Quadrilaterator model '" << model_name << "'..." << endl;
  stayInInputMeshes();

  Quadrilaterator    quadrilaterator; // simple FE mesher
  VSet<2U>           mesh_container;  // container to store the input mesh

  // read in file and generate mesh
  quadrilaterator.QuadrilateralsFromRegularGrid( mesh_container, model_name.c_str(), x, y );
  const string variables_file = "initial-variables.txt";
  
  Model<2U> model( mesh_container, variables_file.c_str() ); // Quadrilaterator makes isoparametric FEs

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  model.Name(model_name.c_str());
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nQuadrilaterator model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


template<uint32_t dim>
void Interfaces_Example::BuildFromSKUAModel(const string& model_name) {
  cout<<"\nStart building SKUA model '"<<model_name<<"'..."<<endl;
  stayInInputMeshes();

  VSet<dim> vset;
  double model_time = 0.0;
  vset.InputFrom( model_name.c_str(), model_time );
// neighbor connectivity already contained in SKUA model:  vset.EstablishElementConnectivity3D();

  // Read ModelTopology file generated by SKUA
  ModelTopology model_topology(true);
  model_topology.InputFromTextFile( model_name.c_str() );
  // terminates with diagnostics if the SKUA data are inconsistent (see SKUA_InputCheck.h)
  CheckSKUAInputConsistency( vset, model_topology, model_name );
  RepairSKUAInput( vset, model_topology, model_name );  // known deficiencies of SKUA adapter output

  // Build Model using variables file generated by SKUA
  //const string variables_file = "initial-variables.txt";
  //const string variables_file = model_name + "-variables.txt";
  const string variables_file = "SKUA_model-variables.txt";
  if (!exists(variables_file)) {
    string error_message = "\n\nError: file '";
    string path = (current_path()).string();
    error_message += (variables_file + "' does not exist in directory " + path);
    error_message += (", example cannot run, please check.\n");
    throw std::runtime_error(error_message);
  }
  Model<dim>  model( model_topology, vset, variables_file.c_str(), false );

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nSKUA model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");

}
template void Interfaces_Example::BuildFromSKUAModel<1U>(const string&);
template void Interfaces_Example::BuildFromSKUAModel<2U>(const string&);
template void Interfaces_Example::BuildFromSKUAModel<3U>(const string&);


void Interfaces_Example::BuildFromEclipseModel(const string& model_name) {
  cout<<"\nStart building Eclipse model '"<<model_name<<"'..."<<endl;
  stayInInputMeshes();
  
  // Setup mesh
  std::string regions_file(model_name);
  bool exclude_inactive_cells(true);
  bool tetra_mesh(false);
  const bool create_boundaries(false);
  EclipseModelSettings settings(model_name);
  settings.MeshSetup(regions_file,
                     exclude_inactive_cells,
                     tetra_mesh,
                     create_boundaries);
  // Setup properties
  // porosity
  std::string   porosity_name("porosity");
  VARIABLE_TYPE porosity_type(SCALAR);
  PLACEMENT     porosity_place(ELEMENT);
  settings.PoroPropertySetup(porosity_name,porosity_type,porosity_place);
  // permeability
  std::string   permeability_name("tensor permeability");
  VARIABLE_TYPE permeability_type(TENSOR);
  PLACEMENT     permeability_place(ELEMENT);
  std::string   permeability_unit("mD"); // other options m²,D
  settings.PermPropertySetup(permeability_name,permeability_type,
                             permeability_place,permeability_unit);
  // rock type
  std::string   rocktype_name("rock type");
  VARIABLE_TYPE rocktype_type(SCALAR);
  PLACEMENT     rocktype_place(ELEMENT);
  settings.RockNumPropertySetup(rocktype_name,rocktype_type,rocktype_place);

  const string variables_file = "initial-variables.txt";
  EclipseModel modelOut(settings, model_name, variables_file);

  // Get Fault Regions
  std::vector<std::string> faults;
  modelOut.GetFaults(faults);

  // Get Well Regions
  std::vector<std::string> wells;
  modelOut.GetWells(wells);

  // We are in the process of rewriting the Eclipse interface, and the
  // following part is not yet fully ported.  - AJB

  auto&  model_domain(modelOut.Region("Model"));
  modelOut.Region("Model").UpdateMemberIndexes();

  // eliminating any potentially dysfunctional elements / cells from the model
  // ----------------------------------------------------------------------------
  // elements that have a negative Jacobian determinant are assumed to be degenerate and flagged for deletion
  vector<size_t> degenerate_elements;
  int volume_e_removed(0U), surface_e_removed(0U), line_e_removed(0U);
  for (auto it = model_domain.CellsBegin(); it != model_domain.CellsEnd(); ++it) {
    // find broken elements
    // (an element is regarded as broken if the determinant of its Jacobian inverse is negative at least
    //  at one of the integration points; here det J ≤ 0 is tested)
    bool broken_elmt(false);
    for (uint32_t ipoint = 0U; ipoint<(*it)->IntegrationPoints(); ++ipoint)
      if ((*it)->det_J_AtIntegrationPoint(ipoint) <= 0.) {
        broken_elmt = true;
        break;
      }
    if (broken_elmt) {
      if ((*it)->IsVolume()) volume_e_removed++;
      else if ((*it)->IsSurface()) surface_e_removed++;
      else if ((*it)->IsLine()) line_e_removed++;
      degenerate_elements.push_back((*it)->Idx());
      auto eclipseCoord = modelOut.EclipseCoordinates(*it);
      std::cerr << "Broken element at " << eclipseCoord.i << ' ' << eclipseCoord.j << ' ' << eclipseCoord.k << ' '
                << parseFiniteElementType((*it)->FE()->ElementType())
                << '\n';
#if 0
      for (auto nit = (*it)->NodesBegin(); nit != (*it)->NodesEnd(); ++nit) {
					std::cerr << (*nit)->Coordinate() << '\n';
				}
				std::cerr << "Done\n";
#endif
    }
  }
  if (volume_e_removed > 0 || surface_e_removed > 0 || line_e_removed > 0) {
    cout << "\nread_and_configure_ECLIPSE_model: removing degenerate elements:\n";
    cout << "\n\tvolume elements removed:  " << volume_e_removed;
    cout << "\n\tsurface elements removed: " << surface_e_removed;
    cout << "\n\tline elements removed:    " << line_e_removed;
  }

  createAndMoveToNativeBinaryFileDirectory();
  modelOut.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(modelOut);
  cout<<"\nEclipse model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}



void Interfaces_Example::BuildFromGeoModellerModel(const string& model_name) {
  cout<<"\nStart building GeoModeller model '"<<model_name<<"'..."<<endl;
  stayInInputMeshes();

  IntrepidInterface  geomodel;
  VSet<3U>           vset;
  ModelTopology      model_topology(true);
  geomodel.Read( model_name.c_str(), vset, model_topology );

  const string variables_file = "initial-variables.txt";
  
  Model<3U>  model(model_topology, vset, variables_file.c_str(), false );

  createAndMoveToNativeBinaryFileDirectory();
  model.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(model);
  cout<<"\nGeoModeller model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");

}

void Interfaces_Example::BuildFromRhinoModel(const string& model_name) {
  cout<<"\nStart building Rhino model '"<<model_name<<"'..."<<endl;
  stayInInputMeshes();

  //  reading in '.raw' meshes that were written to file as labeledentities
  RhinoSurfaceReader  rhino_surface( model_name.c_str() );

  VSet<3U>  mesh_container;
  rhino_surface.OutputObjectTo( "fault1", mesh_container );
  // setting to a numerically integrated element as this is later needed for the transport calculation
  mesh_container.SingleElementType(ISOPARAMETRIC_LINEAR_TRIANGLE);

  PropertyData  permdata( ELEMENT, SCALAR, 3U );
  permdata.Reserve( mesh_container.Elements() );
  for ( auto i{0}; i<mesh_container.Elements(); ++i )
    pushBack( permdata, makeScalar( PLAIN, 1.0e-12 ) );
  mesh_container.AddData( "permeability", permdata );

  const string variables_file = "initial-variables.txt";
  
  Model<3U>  model3D( mesh_container, variables_file.c_str() );

  createAndMoveToNativeBinaryFileDirectory();
  model3D.OutputToBinaryFile( model_name.c_str() );
  if(output_vtu_) OutputRegionIDToVTU(model3D);
  cout<<"\nRhino model '"<<model_name<<"' saved to disk"<<endl;
  current_path("../");
}


template<uint32_t dim>
void Interfaces_Example::OutputRegionIDToVTU (Model<dim>& model)
{
  if(!model.Database().IsDefined("region id"))
    model.CreateProperty( "region id", "rid", "none", SCALAR, ELEMENT, 1, 0, 1000);

  model.InputPropertyValue("region id", makeScalar( PLAIN,0.0));

  uint32_t region_id(1U);
  for(auto rit=model.UniqueRegionsBegin(); rit != model.UniqueRegionsEnd(); rit++) {
    (*rit).second.InputPropertyValue("region id", makeScalar( PLAIN, region_id));
    region_id++;
  }
  VTU_Interface<dim>  vtu(model);
  string output_file = model.Name();
  output_file += "-region_id";
  vtu.OutputDataToVTU( output_file, "region id", "Model", 0 );
  model.DeleteProperty("region id");
}
template void Interfaces_Example::OutputRegionIDToVTU (Model<1U>& model);
template void Interfaces_Example::OutputRegionIDToVTU (Model<2U>& model);
template void Interfaces_Example::OutputRegionIDToVTU (Model<3U>& model);

} // csmp
