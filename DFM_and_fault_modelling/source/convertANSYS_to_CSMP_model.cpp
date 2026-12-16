// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  convertANSYS_to_CSMP_model.cpp
//  CSMP_DFM_Upscaling
//
//

#include "convertANSYS_to_CSMP_model.h"
#include <cassert>
#include <iterator>
#include <set>
#include <string>
#include "ANSYS_Model2D.h"
#include "ANSYS_Model3D.h"
#include "RegionInterface.h"
#include "ModelTime.h"
#include "InputDataManager.h"
#include "Standard_IO_Handler.h"
#include "Exception.h"
#include "ErrorHandler.h"
#include "ComputationalSettings.h"
#include "GlobalVerbose.h"
#include "Node.h"
#include "VTK_Interface.h"
#include "CSMP_highLevelUtilities.h"

/** read_and_configure_ANSYS_model

    1. Reads an ANSYS model that was output by ANSYS in CSMP format,
      (an enormous number of checks are performed here to make sure 
       that the input mesh is fit for purpose, also, the user has the 
       option to rotate coordinate axis to make the model match CSMP,
       which assumes that Y axis points upward, X from W to E, and 
       Z towards us, from N to S),
    
    2. using the information provided by the "-regions.txt' file,
       selects the mesh regions that shall be kept for the simulation
      (ANSYS outputs every curve, surface and volume that was part of the original CAD model,
       but many of these elements are not needed for the CSMP-based simulations)
       
    3. assigns material properties to regions, fluid properties to nodes, and 
       essential and initial conditions from "-configuration.txt" file
      (these can later be overwritten)
      
    4. gets a preliminary set-up for the simulation run, regarding duration,
       output time steps and time-stepping strategy. This is stored as ComputationalSettings object.
       
    @attention If the variable 'run duration' is defined in the var_file, this info is stored in the model
 
    @test option 1 of the 2D and 3D DFM simulators on test_data/Irregular2D-2-frac-model (2D),
          test_data/aperture_20_frac and box_hrz_fault_model2 (3D)
*/

//#define convertANSYS_to_CSMP_model_TESTING

using namespace std;

namespace csmp {

namespace {

/**
    Reads the configuration file '<model name>-configuration.txt' into the model.
    If the variable 'run duration' is defined in the variables file, the computational settings
    (block 8 of the configuration file) are read as well and 'run duration', 'default time increment'
    and 'output times' are stored in the model.

    @return false if the 'output times' of the configuration file do not fit into the array of the variables file
*/
template<uint32_t dim>
bool configureModel( Model<dim>& ansys_model, const char* ansys_model_name )
  {
      ErrorHandler&  csmp_error( ErrorHandler::Instance() );

      // without time stepping information
      if ( !ansys_model.Database().IsDefined("run duration") )
        return InputDataManager<dim>().ConfigureFromFile( ansys_model,
                                                          ansys_model_name,
                                                          false,
                                                          true,    // 2) default prop.values
                                                          true,    // 3) group prop.values
                                                          false,   // 4) essential box-boundary conditions
                                                          false ); // 5) essential flags

      ComputationalSettings  run_settings;
      if ( !InputDataManager<dim>().ConfigureFromFile( ansys_model,
                                                       ansys_model_name,
                                                       false,
                                                       true,   // 2) default prop.values
                                                       true,   // 3) group prop.values
                                                       false,  // 4) essential box-boundary conditions
                                                       true,   // 5) essential flags
                                                       true,   // 6) boundary conditions
                                                       run_settings ) )
        return false;

      // saving time-stepping parameters to model
      // ('time increment' of the configuration file; ComputationalSettings' default of 60 s if it is not given there)
      const csmp::Index duration_key = ansys_model.Database().StorageKey("run duration");
      ansys_model.Store( duration_key, makeScalar(PLAIN,run_settings.Duration()) );
      const csmp::Index dt_key = ansys_model.Database().StorageKey("default time increment");
      ansys_model.Store( dt_key, makeScalar(PLAIN,run_settings.TimeIncrement()) );
      const csmp::Index tout_key = ansys_model.Database().StorageKey("output times");
      ArrayVariable  output_times(tout_key); // array is automatically initialized to size of array in variables file
      if ( output_times.Size() < distance( run_settings.OutputTimesBegin(), run_settings.OutputTimesEnd() ) ) {
           csmp_error.Note( ERROR, "configureModel", ansys_model_name,
                            "number of 'output times' exceeds maximum defined in '-variables.txt' file." );
           return false;
        }
      uint32_t counter(0U);
      for ( auto it=run_settings.OutputTimesBegin(); it!=run_settings.OutputTimesEnd(); ++it )
        output_times(counter++) = (*it);
      ansys_model.Store( tout_key, output_times );

      return true;

  } // end configureModel


/// if the user wishes so, partitions every region (except "Model") into contiguous subregions
template<uint32_t dim>
void partitionRegionsIntoContiguousSubRegions( Model<dim>& ansys_model, Standard_IO_Handler& stdio )
  {
      if ( !stdio.YesNo("convertANSYS_to_CSMP_model: Do you want to partition disconnected regions into contiguous subregions") )
        return;

      set<string>  original_region_names;
      for ( auto it=ansys_model.UniqueRegionsBegin(); it!=ansys_model.UniqueRegionsEnd(); ++it )
        if ( (*it).first != "Model" ) original_region_names.insert( (*it).first );

      // partitioning regions without revisiting new partitions that can inserted into region map
      for ( const auto& name : original_region_names )
        ansys_model.PartitionRegionIntoContiguousSubRegions( name.c_str() );

  } // end partitionRegionsIntoContiguousSubRegions


#ifdef convertANSYS_to_CSMP_model_TESTING
/// region-by region check of partitioning: marking the perimeter nodes=10 and the interior ones 0
template<uint32_t dim>
void outputPartitioningToVTK( Model<dim>& ansys_model, const char* ansys_model_name )
  {
      ansys_model.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,0.) );
      const csmp::Index f_key(ansys_model.Database().StorageKey("fluid pressure"));
      for ( auto it=ansys_model.UniqueRegionsBegin(); it!=ansys_model.UniqueRegionsEnd(); it++ )
        for ( auto nit=(*it).second.PerimeterNodesBegin(); nit!=(*it).second.NodesEnd(); ++nit )
          (*nit)->Store( f_key, makeScalar(FIELD_DATA,10.) );

      VTK_Interface<dim>().OutputRegionByRegionToVTK( ansys_model, ansys_model_name, "fluid pressure", 0L );
  }
#endif


/**
    Fracture regions of a 2D DFM model must consist of line elements, and the neighbors of each fracture element
    must be line elements as well (lower-dimensional DFM approach).

    Fracture regions are identified by the same rule as in DFM_PermeabilityAndFluxRatioAnalyzer
    ('FRAC' or 'SET' in the region name), plus 'frac', 'FAULT' and 'fault'.

    @return false if any fracture region violates these requirements
*/
bool checkNeighborConnectivityOfElementsInFractureRegion( const Model<2>& model )
 {
    bool everything_OK{true};

    cout <<"\ncheckNeighborConnectivityOfElementsInFractureRegion: checking model '"<< model.Name() <<"'"<< endl;
    for ( auto rit=model.UniqueRegionsBegin(); rit!=model.UniqueRegionsEnd(); ++rit ) {
         const string& name( (*rit).first );
         if ( !( contains(name, "FRAC") || contains(name, "SET") || contains(name, "frac") ||
                 contains(name, "FAULT") || contains(name, "fault") ) )
           continue;

         long errors{0};
         cout <<"\n\t"<<"checking region '"<< name <<"'";
         for ( const auto& eit : (*rit).second.CellVector() ) {
               assert( eit != nullptr );
               // are the frac elements line elements? (must be for this DFM approach to work)
               if ( !eit->IsLine() ) { cout <<"  elmt "<< eit->Idx() <<": is a "<< parseFiniteElementType( eit->FE_Type() ) <<", "; errors++; }
               // are the neighbors of each fracture element of the same dimensionality?
               for ( uint32_t i{0u}; i<eit->Neighbors(); ++i )
                 if ( eit->Neighbor(i) != nullptr && !eit->Neighbor(i)->IsLine() ) {
                      cout <<"  elmt "<< eit->Idx() <<": neighbor "<< i <<": is a "<< parseFiniteElementType( eit->Neighbor(i)->FE_Type() ) <<", ";
                      errors++;
                   }
           }
         if ( errors > 0 ) {
              everything_OK = false;
              cout <<" failed.";
           }
         else cout <<" OK.";
      }
    cout << endl;

    return everything_OK;

 } // end checkNeighborConnectivityOfElementsInFractureRegion

} // anonymous namespace


/**
    Converts ANSYS -> CSP input deck into the CSMP native file format and writes this to disk.
    There are 2 options.
    
    1) the model can be rotated to match the coordinate system that is standard to the oil industry
    where y points downward.
    
    2) Each region of the model can be partitioned into contiguous subregions.
    If this results into multiple subregions per region, these are distinguished by the extensions
    1..n, as appended to the region name.

    @attention neighbor ambiguity of lower-dimensional elements (which may have multiple neighbors
    per face, but only one neighbor pointer per face) is not resolved here. This requires the user to avoid such
    manifolds by appropriate partitioning of the regions in the ANSYS model.

    @return true if the CSMP binary was written; false if the rotation choice is invalid or the configuration failed
*/
bool convertANSYS3DToCSMPModel( const char* ansys_model_name, const char* var_file_name )
  {
      ErrorHandler&  csmp_error( ErrorHandler::Instance() );
      Standard_IO_Handler  stdio( ansys_model_name );
      long choice(0);
    
      if ( stdio.YesNo("convertANSYS3DToCSMPModel: Do you want to rotate the coordinate system") ) {
           choice = stdio.RecordIntChoice("\tRotate from ANSYS (1) or SKUA (2) to CSMP coordinate system ?");
           if ( choice != 1 && choice != 2 ) {
                csmp_error.Note( ERROR, "convertANSYS3DToCSMPModel", ansys_model_name,
                                 "rotation choice must be 1 (ANSYS) or 2 (SKUA); nothing was converted." );
                return false;
             }
        }

      ANSYS_Model3D  ansys_model( ansys_model_name, var_file_name );
      Region<3U>&    mref(ansys_model.Region("Model"));
     
      printModelDimensions( ansys_model );
      cout <<"\nconvertANSYS3DToCSMPModel: model volume:       "<< mref.Volume() << endl;
      cout <<"\nconvertANSYS3DToCSMPModel: model surface area: "<< mref.SurfaceArea() << endl;

      // 1. reading only selected blocks
      // ------------------------------------------------------
      if ( !configureModel( ansys_model, ansys_model_name ) ) {
           csmp_error.Note( ERROR, "convertANSYS3DToCSMPModel", ansys_model_name, "configuration failed; no CSMP binary was written." );
           return false;
        }

      // 2. rotating model if so required by user
      // ------------------------------------------------------
      if ( choice == 1 ) { // the y-coordinate needs to become z and z=-y
          cout <<"\n\tTransforming ANSYS coordinate system to CSMP: turning y-coordinate into z and z into -y..."<< endl;
          for ( auto nit=mref.NodesBegin(); nit!=mref.NodesEnd(); ++nit ) {
               double old_y = (*nit)->y();
               (*nit)->y( (*nit)->z() );
               (*nit)->z( -old_y );
            }
        }
      else if ( choice == 2 ) {
          cout <<"\n\tTransforming SKUA coordinate system to CSMP: Nothing is done because this operation would violate righthand rule..."<< endl;
        }
          
      // 3. partitioning regions into contiguous subregions
      // --------------------------------------------------
      partitionRegionsIntoContiguousSubRegions( ansys_model, stdio );

#ifdef convertANSYS_to_CSMP_model_TESTING
      outputPartitioningToVTK( ansys_model, ansys_model_name );
#endif
    
      // 4. writing the CSMP binary
      // ------------------------------------------
      ansys_model.OutputToBinaryFile( ansys_model_name );
    
      return true;
    
  } // end convertANSYS3DToCSMPModel



/**
       FOR TWO-DIMENSIONAL ANSYS MODELS

       As convertANSYS3DToCSMPModel(), but without the rotation option: a 2D model lies in the x-y plane with y
       pointing upward, as CSMP assumes, and has no z-coordinate that could be swapped with y.
       Before the binary is written, the fracture regions are checked to consist of line elements with line-element
       neighbors (see checkNeighborConnectivityOfElementsInFractureRegion()).

       @return true if the CSMP binary was written; false if the configuration or the fracture check failed
 */
bool convertANSYS2DToCSMPModel( const char* ansys_model_name, const char* var_file_name )
  {
      ErrorHandler&  csmp_error( ErrorHandler::Instance() );
      Standard_IO_Handler  stdio( ansys_model_name );

      ANSYS_Model2D  ansys_model( ansys_model_name, var_file_name );
      Region<2U>&    mref(ansys_model.Region("Model"));
     
      printModelDimensions( ansys_model );
      cout <<"\nconvertANSYS2DToCSMPModel: model area:      "<< mref.Volume() << endl;
      cout <<"\nconvertANSYS2DToCSMPModel: model perimeter: "<< mref.SurfaceArea() << endl;
      ansys_model.RegionsOut();
      ansys_model.BoundariesOut();

      // 1. reading only selected blocks
      // ------------------------------------------------------
      if ( !configureModel( ansys_model, ansys_model_name ) ) {
           csmp_error.Note( ERROR, "convertANSYS2DToCSMPModel", ansys_model_name, "configuration failed; no CSMP binary was written." );
           return false;
        }

      // 2. partitioning regions into contiguous subregions
      // --------------------------------------------------
      partitionRegionsIntoContiguousSubRegions( ansys_model, stdio );

#ifdef convertANSYS_to_CSMP_model_TESTING
      outputPartitioningToVTK( ansys_model, ansys_model_name );
#endif

      // 3. checking that all fractures consist of line elements with valid neighbors
      // ------------------------------------------------------------------------------
      if ( !checkNeighborConnectivityOfElementsInFractureRegion( ansys_model ) ) {
           csmp_error.Note( ERROR, "convertANSYS2DToCSMPModel", ansys_model_name,
                            "fracture regions must consist of line elements with line-element neighbors; no CSMP binary was written." );
           return false;
        }

      // 4. writing the CSMP binary
      // ------------------------------------------
      ansys_model.OutputToBinaryFile( ansys_model_name );
    
      return true;
    
  } // end convertANSYS2DToCSMPModel

} // end csmp
