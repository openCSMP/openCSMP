// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  fracturePropertyModelling.cpp
//
//

#include "Model.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"
#include "PropertyHandle.h"
#include "ErrorHandler.h"
#include "MechanicalProperties.h"
#include "FaultFlowPropertyCalculator.h"
#include "FFSA_Aperture.h"
#include "ErrorHandler.h"
#include "Exception.h"
#include "ModelTime.h"
#include "VTU_Interface.h"
#include "Standard_IO_Handler.h"
#include "InputDataManager.h"
#include "fracturePropertyModelling.h"
#include "faultPermeabilityModelling.h"
#include "CSMP_highLevelUtilities.h"
#include "compareFloats.h"
#include "geometricCalculations.h"

using namespace std;

/* USER INTERFACE DESIGN CONSIDERATIONS

Implemented approach
--------------------

1. First guess of minimum aperture is provided, set-by-set, via the configuration file

2. For a given state of stress and fluid pressure, an analysis is performed of which
   fractures are critically stressed and what their failure mode is

3. Based on the failure mode, user can choose 3 different flavours of the Cruikshank
   model to compute apertures for the critically stressed fracture segments.
 
   - these apertures get assigned only if they are greater than the original apertures 
     which are taken as lower bounds
   
4. A further option allows to reduce the aperture of fracture segments that experienced
   compressive failure
   
5. After examination of generated aperture distributions, user can impose upper and lower
   bounds on the computed apertures before saving the model to disk.


Revision
--------

- user has no idea what the right aperture should be 
- the in situ stress state may be uncertain
  
  -> User wants to experiment with the tool, creating different aperture
     patterns, keeping the ones that seem geologically plausible

- missing: the Olson & Laubach models which impose linear- or sublinear
  relationships between fracture length and aperture

*/

namespace csmp {

template<uint32_t dim>
void imposeUpperLimit( Model<dim>& model, const char* fracture_region, const char* property, double limit );

template<uint32_t dim>
void parallelPlatePermeabilityFromAperture( Model<dim>& model, const char* fracture_region );

/** 
    restricts value range of scalar element property.
*/
template<uint32_t dim>
void imposeUpperLimit( Model<dim>& model, const char* fracture_region, const char* property, double limit )
 {
     Region<dim>&  gref(model.Region(fracture_region));

     const csmp::Index  key(model.Database().StorageKey(property));
     assert( key.place == ELEMENT );
     assert( key.type == SCALAR );
   
     for ( auto it=gref.CellsBegin(); it!=gref.CellsEnd(); ++it )
       if ( (*it)->Read(key) > limit )
         (*it)->Store( key, makeScalar( (*it)->Status(key), limit ) );
   
 } // end imposeUpperLimit
 
template void imposeUpperLimit( Model<3>&, const char*, const char*, double );
template void imposeUpperLimit( Model<2>&, const char*, const char*, double );





/**
     FRACTURE PERMEABILITY MODELING

     Driving all options provided:
     
     - Cruishank et al. (2001) aperture model for critically stressed fractures
     
     - dilatation of fractures in shear
     
     - fractures treated like small faults
     
     - compaction of closed fractures due to compressive failure
 
Names of discretized variables used in the fracture modeling.
 
thickness                     h	m	1	1.00E-06	1.00E+03	element
porosity                      PHI	X	1	1.00E-05	1.00E+00	element
failure					FF	X	1	-1.		4.		element   - integer -1 to 4, 0= stable / intact
normal stress				SN	Pa m2	1	-1.00E+08	1.00E+08	element
shear stress				SS	Pa m2	1	-1.00E+08	1.00E+08	element
overburden stress			OS	Pa m2	1	0.		1.00E+08	element
tipline distance			DTL	m	1	0.		1.00E+05	node
centerline distance			DCL	m	1	0.		1.00E+05	node

parameters needed when fractures are treated as faults:

fault size				FS	m	1	1.		1.00E+05	region
slip patch area				AS	m2	1	0.1		1.00E+10	region
effective stress			SSE	Pa m2	1	-1.00E+08	1.00E+08	element
dilatation				DIL	X	1	-1.		1.		element
fracture permeability         KFR	m2	1	1.00E-25	1.00E+00	element
fault breccia permeability		KBR	m2	1	1.00E-25	1.00E+00	element

upscaling parameters obtained at this step (that should be output)
P32
fracture matrix interface area		FMA	m2	1	1.00E-20	1.00E+08	element
fracture porosity			PHIF	X	1	1.00E-20	1.00E+08	element
fracture intensity			FI	1/m	1	0.		1000.		element
block radius				BR	m	1	1.00E-20	1.00E+08	element
fracture matrix flux ratio		QFQM	X	1	1.00E-20	1.00E+08	element

*/
template<uint32_t dim>
void fracturePropertyModelling( const char* model_name )
 {
    // 0. Model initialization from CSMP binary file
    // ______________________________________________________________________________________________

    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
    double& model_time( ModelTime::Instance().modelTime );
    model_time = 0.;

    // reading model with assigned properties etc. from CSMP native binary format
    string  report = string(model_name) + "-user-choices";
    report +="-";
    report +="fracturePropertyModelling";
    Standard_IO_Handler  stdio( report.c_str() );

    string  fracture_modeling_data(model_name);
    fracture_modeling_data +="-permeability-modeling-data";

    Model<dim>   model(string{model_name});
    set<string>  fractures; // non-unique region for property modeling


    // 1. checking input properties that are relevant to the property modeling
    // ______________________________________________________________________________________________

    // porosity
    double var_min, var_max;
    model.Database().RangeOf( "porosity", var_min, var_max );
    cout <<"\nfracturePropertyModelling: testing ranges of input variables..."<< endl;
    if ( printRangeOfVariable( model, "porosity", false ) < var_min ) {
         cout <<"\n\tValue(s) below minimum 'porosity' (phi_min="<< var_min <<") detected\n";
         if ( stdio.YesNo("fracturePropertyModelling: replace by minimum value from PropertyDatabase") )
           {
              csmp::Index phi_key = model.Database().StorageKey("porosity");
              Region<dim>&  mref=model.Region("Model");
              for ( auto it=mref.CellsBegin(); it!=mref.CellsEnd(); it++ )
                if ( (*it)->Read(phi_key) < var_min )
                  (*it)->Store( phi_key, makeScalar( (*it)->Status(phi_key),var_min) );
           }
      }
    printRangeOfVariable( model, "shear modulus", false );
    printRangeOfVariable( model, "tensile strength", false );
    printRangeOfVariable( model, "unconfined compressive strength", false );
    printRangeOfVariable( model, "cohesion", false );
    printRangeOfVariable( model, "joint roughness coefficient", false );


    // 2. reading region data, in situ stress, and fluid pressure either from file or from screen
    // __________________________________________________________________________________________
    //    (format and conventions: see faultPermeabilityModelling.h)

    double depth(NAN), rdensity(NAN), overburden(NAN), Sv(NAN), SH(NAN), Sh(NAN), trend(NAN);
    vector<double>  sample_location;
    // 2.1 fracture set and stress state input from file
    if ( stdio.YesNo("fracturePropertyModelling: do you have a fracture-set and a stress data file (*-permeability-modeling-data.txt)?") )
      inputFromFile( model, std::string(fracture_modeling_data+".txt").c_str(), fractures, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
    // 2.2 input of the fracture sets and the state of stress from the console
    else
      inputFromConsole( model, fractures, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );

    // 2.3 Splitting input regions if they are discontigouos
    bool discontiguous_regions(false);
    for ( auto it=fractures.begin(); it!=fractures.end(); ++it )
      if ( !model.Region((*it).c_str()).IsContiguous() ) {
           cerr <<"\n\tfracturePropertyModelling: discovered discontiguous region: "<< (*it);
           discontiguous_regions = true;
        }
    if ( discontiguous_regions )
      if ( !stdio.YesNo("fracturePropertyModelling: discontiguous regions may compromise aperture estimates; do you want to continue?") )
        throw Exception( ERROR, "fracturePropertyModelling", "user chose not to proceed with discontiguous fracture regions.");

    // 2.4 forming a joint fracture region for visualisation (with a name that does not collide with existing regions)
    const string  fractures_region = unusedRegionName( model, "fractures" );
    model.MergeRegions( fractures, fractures_region.c_str() );
    cout <<"\n\n\nfracturePropertyModelling: the following fracture(s) / fracture sets will be considered in the property modeling:\n\n";
    for ( set<string>::const_iterator i=fractures.begin(); i!=fractures.end(); i++ ) cout << (*i) <<" "; cout <<"\n\n";
   
    // 2.5 in situ stress state initialization (sample location: from file / console, else model barycenter) and output to file
    const InSituStress stress = inSituStressForModel( model, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
    outputToFile( std::string( fracture_modeling_data + "-contiguous-regions-revised.txt").c_str(), fractures, stress.Depth(),
                  stress.Density(), stress.OverburdenPressure(), Sv, SH, Sh, stress.Trend(), sample_location );
    cout <<"\n\n\nfracturePropertyModelling: SHmax azimuth (clockwise from north looking down): "<< stress.Trend() << endl;
    string  stress_file_name(model_name);
    stress_file_name +="-stress_tensor";
    // the principal stress vectors are drawn at the sample location (by default the model barycenter)
    Point<dim> xyz_min, xyz_max;
    model.MinMaxCoordinates( xyz_min, xyz_max );
    double max_dimension{1.};
    if constexpr ( dim == 3 )
      max_dimension = (std::max(xyz_max[0U]-xyz_min[0U],std::max(xyz_max[1U]-xyz_min[1U],xyz_max[2U]-xyz_min[2U])));
    else if constexpr ( dim == 2 )
      max_dimension = ( std::max(xyz_max[0U]-xyz_min[0U], xyz_max[1U]-xyz_min[1U]) );
    stress.OutStressTensorToVTK( stress_file_name, max_dimension/5. );
   
   
    // 3. Calculating geometrical fracture characteristics
    // ______________________________________________________________________________________________

    // 'tipline distance', 'centerline distance', 'fault size'

    // TODO: Add option to calculate tipline distance by solving Laplace equation with homogeneous boundary conditions

    FaultFlowPropertyCalculator<dim>  calculator;
    cout <<"\n\n\nfracturePropertyModelling: calculating geometrical properties of fractures...\n";
    // initial values are needed here else nan will be printed when range is queried since not all of the model consists of faults
    model.InputPropertyValue( "tipline distance", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "centerline distance", makeScalar(PLAIN,0.) );
    // using the term fault size here because it is more general than 'fracture'
    // (a fracture that has beeen sheared is considered as a fault)
    model.InputPropertyValue( "fault size", makeScalar(PLAIN,0.) );
    calculator.CalculateTipAndCenterLineDistances( model, fractures );

    // reporting
    list<string>  fracture_vars;
    fracture_vars.push_back("tipline distance");
    fracture_vars.push_back("centerline distance");
    printRangeOfVariable( model, fractures_region.c_str(), "tipline distance" );
    printRangeOfVariable( model, fractures_region.c_str(), "centerline distance" );
    const double max_fault_size = printRangeOfVariable( model, "fault size", true );
    if ( max_fault_size > printModelDimensions( model, false ) / 2. ) {
          csmp_error.Note( WARNING, "fracturePropertyModelling:",
                            "largest fracture is greater than 1/2 of the long axis of model.");
          if ( !stdio.YesNo("fracturePropertyModelling: calculations with models smaller than the REV may lead to erratic values; do you want to proceed?") )
             throw Exception( ERROR, "fracturePropertyModelling", "attempted computation with a model that is too small to capture fracture statistics.");
      }
    list<string>  result_vars;
    result_vars.push_back("thickness");
    result_vars.push_back("permeability");
   
   
    // 4. Evaluating failure criteria for fracture aperture modeling
    // ______________________________________________________________________________________________

    cout <<"\n\n\nfracturePropertyModelling: Entering fracture-aperture calculation in model '" << model_name;
    cout <<"', input variable ranges:\n";
    printRangeOfVariable( model, fractures_region.c_str(), "fluid pressure" );
    if ( dim == 3 && stdio.YesNo("fracturePropertyModelling: Do you want to replace fluid pressure by a depth-based hydrostatic pressure gradient?") ) {
          cout <<"To compute vertical variation of pressure values; enter fluid pressure at model top (Pa) and average fluid density (kg/m3): ";
          double pf_model_top(100325.), fluid_density(1000.);
          cin >> pf_model_top >> fluid_density;
          calculator.CalculateLinearFluidPressure( model, pf_model_top, fluid_density );
          cout <<"\n\n\tRecomputed 'fluid pressure' assuming it is hydrostatic (rho_f=1000kg/m3).\n";
          printRangeOfVariable( model,"fluid pressure", true );
      }
    //  criteria: 1 to 5, for a value of zero, the fracture is stable
    calculator.EvaluateStressesAndFailurePotential( model, fractures, stress );
    // allowing the user to increase fluid pressure to trigger failure
    {
        double fmin{0.}, fmax{0.};
        model.MinMaxOf("failure", fmin, fmax );
        // failure did not occur yet
        if ( approximatelyEqual(fmin,fmax) && approximatelyEqual(fmax,0.) ) {
             if ( stdio.YesNo("fracturePropertyModelling: no failure thus far, do you want to increase fluid pressure?") ) {
                    cout <<"\n"<<"fracturePropertyModelling: Enter pressure (Pa) to add to existing values: ";
                    const csmp::Index pkey = model.Database().StorageKey("fluid pressure");
                    double p_increment{0.};
                    cin >> p_increment;
                    for ( auto& nit : model.Region("Model").NodeVector() )
                      nit->Store( pkey, makeScalar( nit->Status(pkey), nit->Read(pkey) + p_increment ) );
                    cout <<"\n\n\tRecomputed 'fluid pressure' after adding "<< p_increment <<" Pa.\n";
                    printRangeOfVariable( model,"fluid pressure", true );
               }
             calculator.EvaluateStressesAndFailurePotential( model, fractures, stress );
          }
    }

    // TODO: allow incremental rotation of the stress tensor to calculate an ensemble of potential aperture patterns

    cout <<"\n\n\nfracturePropertyModelling: 'failure' and 'effective stress' ranges after dilatation calculation:\n";
    fracture_vars.push_back("normal stress");
    fracture_vars.push_back("shear stress");
    fracture_vars.push_back("effective stress");
    fracture_vars.push_back("overburden stress"); 
    fracture_vars.push_back("failure");
    printRangeOfVariable( model, fractures_region.c_str(), "failure" );
    printRangeOfVariable( model, fractures_region.c_str(), "effective stress" );

    VTU_Interface<dim>  vtk_output( model, "DFM_modeling");
    cout <<"\n\nfracturePropertyModelling: in situ 'stress' is output as 3 vectors representing the principal stresses; scale and invert these for display.\n";
    vtk_output.OutputDataToVTU( (string(model_name) + "-mechanical_characteristics").c_str(), fracture_vars, fractures_region.c_str(), static_cast<int>(0) );

   
    // 5. Computing fracture permeability from aperture and distance from fault tip
    // ______________________________________________________________________________________________

    cout <<"\n\nfracturePropertyModelling: fracture aperture (='thickness') and permeability modelling loop:";
    cout <<"\n\t(suggestion: calculate the aperture of the critically stressed fractures first; then deal with the closure apertures)\n";
      {
         double max_aperture(0.);
         // range of 'failure' on the fractures, re-evaluated before each option since options 4 and 7 change 'failure'
         double param_min(0.), param_max(0.);
         auto updateFailureRange = [&]() { model.Region(fractures_region.c_str()).MinMaxOf( "failure", param_min, param_max ); };
         long choice(0);
         while ( (choice=stdio.RecordIntChoice("\tChoose option:\
                                               \n\t\t(1) Elliptic fracture (Cruikshank 91') effective stress- and fracture radius-dependent single-valued maximum aperture\
                                               \n\t\t(2) Elliptic fracture (Cruikshank 91') with aperture variations across fracture plane\
                                               \n\t\t(3) Rectangular fracture (Matthai 06') for elliptic/rectangular fractures open along their side boundaries\
                                               \n\t\t(4) Sheared fracture (Barton 85') shear-displacement and dilation from JRC_mobilised\
                                               \n\t\t(5) Assign lower limit of aperture to fractures undergoing compressional failure\
                                               \n\t\t(6) Apply upper limit of aperture to all fractures\
                                               \n\t\t(7) Treat fractures like faults with internal structure (use to compute k of sheared fractures)\
                                               \n\t\t(8) Re-read configuration file (with fracture and matrix data)\
                                               \n\t\t(9) exit from loop.\n")) < 8 )
           {
              updateFailureRange();
              switch( choice ) {
                 case 1: // CRUIKSHANK CONSTANT APERTURE
                     // --------------------------------
                     // aperture is reported via the variable 'thickness'
                     cout <<"\ncalculating fracture-wise constant maximum apertures using an elliptical crack model...\n";
                     cout <<"\ninput variables:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "failure" );
                     printRangeOfVariable( model, "Youngs modulus", false );
                     printRangeOfVariable( model, "Poissons ratio", false );
                     printRangeOfVariable( model, "fluid pressure", false );
                     cout <<"\naperture distribution BEFORE calculation:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                     if ( param_max < 1 ) {
                          csmp_error.Note( INFO, "fracturePropertyModelling:", "none of the fractures was critically stressed; nothing was done" );
                          parallelPlatePermeabilityFromAperture( model, fractures_region.c_str() );
                       }
                     else {
                          calculator.ConstantFractureApertureFromCruikshankModel( model, fractures );
                          cout <<"\nAperture distribution AFTER calculation:\n";
                          max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                       }
                     if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                       vtk_output.OutputDataToVTU( (string(model_name) + "-Cruikshank_constant_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                   break;
                  
                 case 2: // CRUIKSHANK VARIABLE APERTURE
                     // --------------------------------
                     // aperture varies across fracture as a function of distance from tipline (a=0)
                     cout <<"\ncalculating apertures varying across the fracture planes using an elliptical crack model...\n";
                     cout <<"\ninput variables:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "failure" );
                     printRangeOfVariable( model, "shear modulus", false );
                     printRangeOfVariable( model, "Poissons ratio", false );
                     printRangeOfVariable( model, "fluid pressure", false );
                     cout <<"\nAperture distribution BEFORE calculation:\n";
                     max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                     if ( param_max < 1 ) {
                          csmp_error.Note( INFO, "fracturePropertyModelling:", "none of the fractures was critically stressed; nothing was done" );
                          parallelPlatePermeabilityFromAperture( model, fractures_region.c_str() );
                       }
                     else {
                          calculator.VariableFractureApertureFromCruikshankModel( model, fractures );
                          cout <<"\naperture distribution AFTER calculation:\n";
                          max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                       }
                     if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                       vtk_output.OutputDataToVTU( (string(model_name) + "-Cruikshank_variable_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                   break;

                 case 3: // ELONGATED FRACTURES WITH VARIABLE APERTURE
                     // ----------------------------------------------
                     // aperture varies across fracture as a function of distance from centerline (a=a_max)
                     cout <<"\ncalculating apertures varying across the planes of elongated fractures...\n";
                     cout <<"\ninput variables:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "failure" );
                     printRangeOfVariable( model, "shear modulus", false );
                     printRangeOfVariable( model, "Poissons ratio", false );
                     printRangeOfVariable( model, "fluid pressure", false );
                     cout <<"\naperture distribution BEFORE calculation:\n";
                     max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                     if ( param_max < 1 ) {
                          csmp_error.Note( INFO, "fracturePropertyModelling:", "none of the fractures was critically stressed; nothing was done" );
                          parallelPlatePermeabilityFromAperture( model, fractures_region.c_str() );
                       }
                     else {
                          calculator.VariableApertureForElongatedFractures( model, fractures );
                          cout <<"\naperture distribution AFTER calculation:\n";
                          max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                       }
                     if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                       vtk_output.OutputDataToVTU( (string(model_name) + "-elongated_fracture_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                   break;
                 case 4: // DILATION DURING SHEAR using Barton et al. 1985
                     // --------------------------------------------------
                     // aperture is uniform across fracture
                     cout <<"\ncalculating fracture aperture inferring shear displacement from far-field stress...\n";
                     cout <<"\ninput variables:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "failure" );
                     printRangeOfVariable( model, "shear modulus", false );
                     printRangeOfVariable( model, "Poissons ratio", false );
                     printRangeOfVariable( model, "fluid pressure", false );
                     cout <<"\naperture distribution BEFORE calculation:\n";
                     max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                     
                     if constexpr ( dim == 2 ) {
                          // demoFFSA();
                          fractureApertureFromShearAndNormalStress( model, fractures, stress );
                          cout <<"\naperture distribution AFTER calculation:\n";
                          max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                       }
                     else throw csmp::Exception( ERROR, "fracturePropertyModelling", "shear-dilation not implemented in 3D yet" );

                     if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                       vtk_output.OutputDataToVTU( (string(model_name) + "-sheared_fracture_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                   break;

                 case 5: // CLOSURE APERTURE TODO: test this compression option
                     // --------------------
                     cout <<"\ncalculating apertures of fracture segments failed under compression (seff >= UCS)...\n";
                     cout <<"\naperture distribution BEFORE calculation:\n";
                     printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                     // compressive failure is coded -1: none failed in compression if the minimum is >= 0
                     if ( param_min >= 0 )
                       csmp_error.Note( INFO, "fracturePropertyModelling:", "none of the fractures failed in compression. Nothing was done." );
                     else {
                         const double minimum_aperture = stdio.RecordChoice("Enter desired aperture for closed fractures (failure=-1)");
                         calculator.CompressiveFailureAperture( model, fractures, minimum_aperture );
                         cout <<"\naperture distribution AFTER calculation:\n";
                         max_aperture = printRangeOfVariable( model, fractures_region.c_str(), "thickness" );
                         if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                           vtk_output.OutputDataToVTU( (string(model_name) + "-compacted_fracture_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                      }
                   break;
                  
                 case 6: // UPPER LIMIT IMPOSED ON FRACTURE APERTURE
                      {  // ----------------------------------------
                         cout <<"\n\n\nfracturePropertyModelling: current maximum fracture aperture, a = "<< max_aperture;
                         cout <<" m; imposing an upper limit on fracture aperture...\n";
                         const double maximum_aperture = stdio.RecordChoice("\tEnter desired maximum fracture aperture:");
                         imposeUpperLimit( model, fractures_region.c_str(), "thickness", maximum_aperture );
                         parallelPlatePermeabilityFromAperture( model, fractures_region.c_str() );
                         if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU?") )
                           vtk_output.OutputDataToVTU( (string(model_name) + "-capped_aperture").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
                      }
                   break;
                  
                 case 7: // FAULTS
                      {  // --------------------------------
                         // fractures are treated like faults
                         cout <<"\n\n\nfracturePropertyModelling: treating fractures as dilating faults ";
                         cout <<"using average mechanical properties of model (only permeability is modeled)...\n";
                         const Region<dim>&  mref = model.Region("Model");
                         assert( model.Database().Placement("Youngs modulus") == REGION );
                         const double  E  = mref.Read( model.Database().StorageKey("Youngs modulus") );
                         const double  nu = mref.Read( model.Database().StorageKey("Poissons ratio") );
                         const double  B  = E / (3. * (1. - 2. * nu)); // bulk modulus from E and nu (e.g. Mavko et al.)
                         const double  Ts = mref.Read( model.Database().StorageKey("tensile strength") );
                         // region properties of the model if defined, else defaults (friction 0.5, UCS 0.1 E, C 10 kPa)
                         auto regionValue = [&]( const char* name, double default_value ) {
                              if ( model.Database().IsDefined(name) and model.Database().Placement(name) == REGION ) return mref.Read( model.Database().StorageKey(name) );
                              cout <<"\tvariable '"<< name <<"' is not defined: using "<< default_value <<"\n";
                              return default_value;
                           };
                         const double  cfs = regionValue( "friction coefficient", 0.5 ); // coefficient of frictional sliding

                         MechanicalProperties  rock_props( E, B, nu, Ts, cfs );
                         rock_props.UCS_ = regionValue( "unconfined compressive strength", rock_props.UCS_ );
                         rock_props.C_   = regionValue( "cohesion", rock_props.C_ );
                         if ( model.Database().IsDefined("shear modulus") and model.Database().Placement("shear modulus") == REGION )
                           rock_props.G_ = mref.Read( model.Database().StorageKey("shear modulus") );

                         const bool recompute_hydrostatic_pf(false);
                         PropertyHandle<dim>  fracture_intensity( model, "fracture intensity", SCALAR, ELEMENT );
                         // assigning constant fracture intensity fractures per meter to fault zone
                         const double f_intensity = stdio.RecordChoice("\tEnter fracture intensity (fracs-per-m) within fault zones:");
                         model.Region(fractures_region.c_str()).InputPropertyValue( "fracture intensity", makeScalar(PLAIN,f_intensity) );
                         PropertyHandle<dim>  dilation( model, "dilatation", SCALAR, ELEMENT );
                   
                         calculator.EvaluateFailureAndDilatation( model, fractures, rock_props, stress, recompute_hydrostatic_pf );
                   
                         cout <<"', input parameter ranges:\n";
                         printRangeOfVariable( model, fractures_region.c_str(), "fault size" );
                         printRangeOfVariable( model, fractures_region.c_str(), "fracture intensity" );
                         printRangeOfVariable( model, fractures_region.c_str(), "centerline distance" );
                         printRangeOfVariable( model, fractures_region.c_str(), "dilatation" );
                         cout <<"\npermeability distribution BEFORE calculation:\n";
                         printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
                   
                         PropertyHandle<dim>  frac_perm( model, "fracture permeability", SCALAR, ELEMENT );
                         PropertyHandle<dim>  brec_perm( model, "fault breccia permeability", SCALAR, ELEMENT );
                   
                         const double tortuosity(1.5);
                         const bool compute_halo_permeability(false);
                         // cap on the average fracture aperture in the fault zone (max_aperture is 0 unless an aperture option was run)
                         cout <<"\n\tlargest fracture aperture computed so far: "<< max_aperture <<" m";
                         const double aperture_cap = stdio.RecordChoice("\tEnter the maximum aperture (m) of the fractures within the fault zones:", 1.0e-6, 1. );
 
                         calculator.PermeabilityFromStressAndDilatation( model, fractures, stress, aperture_cap, tortuosity, compute_halo_permeability );

                         cout <<"\npermeability distribution AFTER calculation:\n";
                         printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
                   
                         result_vars.push_back("fracture permeability");
                         result_vars.push_back("fault breccia permeability");
                   
                         if ( stdio.YesNo("fracturePropertyModelling: Do you want to output results to VTU") )
                           vtk_output.OutputDataToVTU( (string(model_name) + "-fractures_treated_as_faults").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );

                         // fault permeability options
                         if ( !stdio.YesNo("fracturePropertyModelling: Continue with new fault permeability? (if not, you can use fracture- or breccia k)?") )
                           {
                              Region<dim>&  fref(model.Region(fractures_region.c_str()));
                              if ( stdio.YesNo("\tDo you want to replace the composite fault permeability with 'fault breccia permeability'?") )
                                fref.CopyReplace("fault breccia permeability","permeability");
                              else if ( stdio.YesNo("\tDo you want to replace the composite fault permeability with 'fracture permeability'?") )
                                fref.CopyReplace("fracture permeability","permeability");
                           }
                      }
                   break;
                  
                 case 8: // RE-READ CONFIGURATION FILE
                   // --------------------------------
                     cout <<"\n\nfracturePropertyModelling: If you partitioned fracture sets their new names in config file may no longer be recognized.";
                     if ( stdio.YesNo("\tDo you still want to re-read the configuration file") )
                        InputDataManager<dim>().ConfigureFromFile( model, model_name, false,
                                                                  true,    // 2) default prop.values
                                                                  true,    // 3) group prop.values
                                                                  false,   // 4) essential box-boundary conditions
                                                                  false ); // 5) essential flags
                   break;
                
                 default:
                   csmp_error.Note( ERROR, "fracturePropertyModelling:", "fracture aperture option was not recognized; only fracture permeability is computed");
                   parallelPlatePermeabilityFromAperture( model, fractures_region.c_str() );
               }
           }
        
      } // end fracture property modeling
   

    // 6. smooth the result variables if so desired by user
    // ______________________________________________________________________________________________

    if ( stdio.YesNo("fracturePropertyModelling: Do you want to smooth the computed permeability values?") ) {
         // using fluid pressure1 as a temporary variable
         smoothElementVariable( model, fractures_region.c_str(), "permeability", "fluid pressure1", 1 );
         printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties1_k_smoothed").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
      }

    // 7. scale the result variable if so desired
    // ______________________________________________________________________________________________

    if ( stdio.YesNo("fracturePropertyModelling: Do you want to scale the computed permeability values?") ) {
         double scale_factor = stdio.RecordChoice("\t\tEnter scale factor: ");
         csmp::Index k_key     = model.Database().StorageKey("permeability");
         Region<dim>& fref      = model.Region(fractures_region.c_str());
         ScalarVariable  sc;
         for ( auto it=fref.CellsBegin(); it!=fref.CellsEnd(); ++it ) {
              (*it)->Read( k_key, sc );
              (*it)->Store( k_key, sc *= scale_factor );
           }
         printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties2_k_scaled").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
      }

   
    // 8. bracket the result variable if so desired
    // ______________________________________________________________________________________________

    printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
    if ( stdio.YesNo("fracturePropertyModelling: Do you want to manually impose upper- and lower limits on fracture permeability?") ) {
         double k_max    = stdio.RecordChoice("\t\tEnter desired upper pemeability limit (m2): ");
         double k_min    = stdio.RecordChoice("\t\tEnter desired lower pemeability limit (m2): ");
         csmp::Index k_key = model.Database().StorageKey("permeability");
         Region<dim>& fref  = model.Region(fractures_region.c_str());
         ScalarVariable  sc;
         for ( auto it=fref.CellsBegin(); it!=fref.CellsEnd(); ++it ) {
              (*it)->Read( k_key, sc );
              if      ( sc() < k_min ) sc = k_min;
              else if ( sc() > k_max ) sc = k_max;
              (*it)->Store( k_key, sc );
           }
         printRangeOfVariable( model, fractures_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties3_k_limited").c_str(), result_vars, fractures_region.c_str(), static_cast<int>(0) );
      }

   
    // 9. saving model to disk
    // ______________________________________________________________________________________________

    if ( stdio.YesNo("fracturePropertyModelling: Do you want to save the computed 'thickness'and 'permeability' values overwriting the former ones?") )
      model.OutputToBinaryFile( model_name );
   
    stdio.Out();
    cout <<"\n\nfracturePropertyModelling: That's it!"<< endl;
   
 } // end fracturePropertyModelling
 
template void fracturePropertyModelling<3>( const char* );
template void fracturePropertyModelling<2>( const char* );










/** 
    for all surface elements, the parallel plate permeability is calculated from thickness.
*/
template<uint32_t dim>
void parallelPlatePermeabilityFromAperture( Model<dim>& model, const char* fracture_region )
 {
     Region<dim>&  gref(model.Region(fracture_region));

    const csmp::Index  thi_key(model.Database().StorageKey("thickness"));
    const csmp::Index  k_key(model.Database().StorageKey("permeability"));
   
     for ( auto it=gref.CellsBegin(); it!=gref.CellsEnd(); ++it )
       if ( (*it)->IsSurface() ) {
            double aperture = (*it)->Read( thi_key );
            (*it)->Store( k_key, makeScalar( (*it)->Status(k_key),  (aperture*aperture)/12. ) );
         }
   
 } // end parallelPlatePermeabilityFromSurfaceThickness

template void parallelPlatePermeabilityFromAperture( Model<3>&, const char* );
template void parallelPlatePermeabilityFromAperture( Model<2>&, const char* );





namespace {

/// angle (degrees, [0,180)) of the normal n from the x-axis, counter-clockwise; n and -n give the same angle
double normalAngleToXAxis( const Point<2>& n )
 {
    double alpha = std::atan2( n[1], n[0] ) * 180. / std::numbers::pi;
    alpha = std::fmod( alpha, 180. );
    if ( alpha < 0. ) alpha += 180.;
    return alpha;
 }

} // end anonymous namespace


/**
      Fracture-by-fracture calculation of input parameters to FFSA algorithm of M. Liem, based on Barton's model.
      The computed fracture parameters are collected into FFSA_InputParameters vector.

      Orientation conventions (2D map view, x = east, y = north): the fracture normal angle alpha is measured from
      the x-axis counter-clockwise in [0,180) (signed orientation: fractures at +30 and -30 degrees differ), the
      orientation beta of SHmax passed to FFSA is measured from the y-axis counter-clockwise, i.e.
      beta = 180 - InSituStress::Trend() (the trend is clockwise from north).

      The resulting aperture is written to 'thickness' and the parallel-plate permeability a^2/12 to 'permeability'
      of all elements of the fracture; 'failure' is set to FRICTIONAL_SLIDING where the fracture slips and dilates,
      to COMPRESSIVE where it is compacted, and to TENSILE_OPENING where the effective normal stress is tensile
      (these fractures keep their aperture, see FFSA_DebugResults::tensile_opening_).
*/
void fractureApertureFromShearAndNormalStress( Model<2>& model, const set<string>& fracture_regions, const InSituStress& stress )
 {
     // 1. collecting data from the fracture regions
     // --------------------------------------------
     FFSA_InputParameters ffsa_params( fracture_regions.size() );

     long N_fracture{0}; // fracture number
     for ( const auto& region : fracture_regions ) {
           Region<2>& frac = model.Region( region.c_str() );

           // 1. Find unit normal to average fracture plane and calculating angle between
           //    fracture normal and x-axis
           vector<Point<2>> fracture_pts; fracture_pts.reserve( frac.Nodes() );
           for ( const auto& node : frac.NodeVector() ) fracture_pts.push_back( node->Coordinate() );
           const Point<2> unrml = normalToAveragePlaneThroughPointCloud( fracture_pts );
           if ( model.Database().IsDefined("fracture normal") )
             frac.Store( model.Database().StorageKey("fracture normal"), makeVector(ANY,ANY,unrml[0],unrml[1]) );
           // signed angle between fracture plane normal and x-axis [0,180)
           ffsa_params.alpha_[N_fracture] = normalAngleToXAxis( unrml );
 
           // 2. initialising far-field stress analysis parameters
           ffsa_params.L_[N_fracture]         = frac.Volume(); ///< = length of a line element region
           ffsa_params.p_f_[N_fracture]       = frac.Average("fluid pressure") * 1.0e-6; // converting into MPa
           ffsa_params.JRC_[N_fracture]       = frac.Read( model.Database().StorageKey("joint roughness coefficient") );     ///< JRC 0-20 [-]
           ffsa_params.sigma_c_[N_fracture]   = frac.Read( model.Database().StorageKey("unconfined compressive strength") ) * 1.0e-6; ///< UCS [MPa]
           // NB: Barton and co-workers treat JCS as a degraded or scale-modified UCS to account for:
           // weathering of joint walls, microcracking, gouge infill, asperity damage scale effects; here I set it to 0.9 UCS
           ffsa_params.JCS_[N_fracture]       = 0.9 * ffsa_params.sigma_c_[N_fracture]; ///< Joint wall compressive strength, JCS [MPa]
           // slope of the stress closure curve at very low stress (~joint compressibility = elastic compliance of asperities)
           // (TODO: correlate K_ni with asperity height, hr: kn0 proportional to UCS / hr)
           ffsa_params.K_ni_[N_fracture]      = 1000.;  ///< Initial normal stiffness [MPa/mm] guestimate
           // maximum closure v_m = vm_factor a_0, i.e. delta_n,max ~ (0.6-1.0) hr: dimensionless fraction of the initial aperture
           ffsa_params.vm_factor_[N_fracture] = 0.7;    ///< Factor for maximum possible joint closure [-]
           // Residual friction angle (of the fractured rock) should be estimater from from direct shear tests (with roughness removed)
           // hard crystalline rocks (30-35°), sandstone (28-32°), limestone(25-30°), shale and other weak rocks (20-25°)
           ffsa_params.phi_r_[N_fracture]     = 25.;       ///< Residual friction angle [°]
           ffsa_params.E_mod_[N_fracture]     = frac.Read( model.Database().StorageKey("Youngs modulus") ) * 1.0e-6; ///< E-modulus of fractured rock [MPa]
           ffsa_params.nu_[N_fracture]        = frac.Read( model.Database().StorageKey("Poissons ratio") );          ///< Poisson's ratio of fractured rock [-]
           // should be proportional to JRC increasing with roughness up to ~4
           ffsa_params.C_g_[N_fracture]       = 1.1; ///< Proportionality between displacement and shear stress [-]
            
           N_fracture++;
        }

     // 2. computing fracture apertures
     // -------------------------------
     // 2.1 assigning far-field parameters (stresses in MPa); FFSA measures the SHmax orientation counter-clockwise from the y-axis
     ffsa_params.sigma_H_ = stress.SH() * stress.OverburdenPressure() * 1.0e-6;
     ffsa_params.sigma_h_ = stress.Sh() * stress.OverburdenPressure() * 1.0e-6;
     ffsa_params.beta_    = std::fmod( 180. - stress.Trend(), 180. );
     // 2.2 assigning method qualifiers
     ffsa_params.method_displacement_ = "mob"; // Iterative search
     ffsa_params.method_dilation_ = "integrate_pos"; // Integration, positive increments only
     ffsa_params.method_peak_displacement_ = "Asadollahi";
     ffsa_params.method_sigma_eff_ = "end"; // sigma_EFF = sigma_eff
     // the damage coefficient M is computed from JRC, JCS and sigma_eff (optional parameter M_ left empty)

     FFSA_FractureAperture calculator;
     auto [results_matrix, debug_data] = calculator.ApertureFromFarFieldStress( ffsa_params );

     
     // 3. writing aperture back to the model using the parameter 'thickness'
     // ---------------------------------------------------------------------
     cout << "=================================================================\n";
     cout << "FFSA Aperture Calculation Results (N_frac = " << fracture_regions.size() << ")\n";
     cout << "=================================================================\n";
     cout << "Units: L [m], Stress [MPa], Displacement [mm]\n\n";
     // (a negative mobilised JRC indicates compaction failure)
     N_fracture = 0;
     for ( const auto& region : fracture_regions ) {
           const long i = N_fracture++;
           cout << "--- Fracture " << i + 1 << " (" << region << ", normal at " << ffsa_params.alpha_(i) << " deg from x) ---\n";
           cout << "  Calculated Stresses: sigma_n = " << debug_data.sigma_n_(i)
                     << " MPa, sigma_s = " << debug_data.sigma_s_(i)
                     << " MPa, sigma_eff = " << debug_data.sigma_eff_(i) << " MPa\n";
           if ( debug_data.tensile_opening_(i) ) {
                cout << "  tensile effective normal stress: fracture is held open, aperture is not changed\n\n";
                continue;
             }
           cout << "  Initial Aperture (a_0): " << debug_data.a_0_(i) << " mm\n";
           cout << "  Normal Closure (delta_n): " << debug_data.delta_n_(i) << " mm\n";
           cout << "  Shear Displacement (delta_s): " << debug_data.delta_s_(i) << " mm\n";
           cout << "  Shear Dilation (delta_d): " << debug_data.delta_d_(i) << " mm\n";
           cout << "  Final Aperture (a): " << debug_data.a_(i) << " mm\n";
           cout << "  Mobilized JRC: " << debug_data.JRC_mob_(i) << " (-)\n";
           cout << "  Mobilized Dilation Angle: " << debug_data.phi_d_mob_(i) << " deg\n";
           cout << "  Permeability Factor (k): " << debug_data.k_(i) << " m^2\n\n";
        }
        
     // TODO: (maybe use the deviation of element from mean fracture direction to adjust dilation/opening)
     N_fracture = 0; // fracture number
     const csmp::Index thi_key  = model.Database().StorageKey("thickness");
     const csmp::Index k_key    = model.Database().StorageKey("permeability");
     const csmp::Index fail_key = model.Database().StorageKey("failure");
     for ( const auto& region : fracture_regions ) {
           const long i = N_fracture++;
           Region<2>& frac = model.Region( region.c_str() );
           // tensile effective normal stress: aperture is kept, failure recorded as opening
           if ( debug_data.tensile_opening_(i) ) {
                ErrorHandler::Instance().Note( INFO, "fractureApertureFromShearAndNormalStress:", region.c_str(),
                                               "tensile effective normal stress: treated as opening fracture, aperture not changed." );
                for ( auto& it : frac.CellVector() ) it->Store( fail_key, makeScalar(it->Status(fail_key),static_cast<double>(TENSILE_OPENING)) );
                continue;
             }
           // only if a closure, shear displacement or dilatation occurred, results are written to model
           if ( debug_data.delta_n_(i) != 0. || debug_data.delta_s_(i) != 0. || debug_data.delta_d_(i) != 0. ) {
                // fracture aperture (converting from mm to m) and parallel-plate permeability
                const double aperture = debug_data.a_(i) * 1.0e-3;
                for ( auto& it : frac.CellVector() ) {
                     it->Store( thi_key, makeScalar(it->Status(thi_key),aperture) );
                     it->Store( k_key, makeScalar(it->Status(k_key),aperture*aperture/12.) );
                  }
                // recording the failure regime
                // compression
                if ( debug_data.delta_n_(i) > 0. && debug_data.phi_d_mob_(i) < 0. )
                  for ( auto& it : frac.CellVector() ) it->Store( fail_key, makeScalar(it->Status(fail_key),static_cast<double>(COMPRESSIVE)) );
                // shear reactivation (frictional sliding)
                if ( debug_data.delta_s_(i) > 0. && debug_data.delta_d_(i) > 0. )
                  for ( auto& it : frac.CellVector() ) it->Store( fail_key, makeScalar(it->Status(fail_key),static_cast<double>(FRICTIONAL_SLIDING)) );
             }
        }
     
} // end fractureApertureFromShearAndNormalStress





} // end csmp
