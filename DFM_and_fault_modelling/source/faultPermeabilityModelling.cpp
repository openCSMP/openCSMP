// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  faultPermeabilityModelling.cpp
//  CSMP_ReservoirSimulator
//
//

#include <cmath>
#include <fstream>
#include <sstream>
#include "faultPermeabilityModelling.h"
#include "MechanicalProperties.h"
#include "Model.h"
#include "PropertyHandle.h"
#include "FaultFlowPropertyCalculator.h"
#include "ErrorHandler.h"
#include "Exception.h"
#include "ModelTime.h"
#include "VTU_Interface.h"
#include "SKUA_Interface.h"
#include "Standard_IO_Handler.h"
#include "CSMP_physical_constants.h"

using namespace std;

namespace csmp {


namespace {

/// names of the merged regions formed by the property modelling drivers (never selected as input regions)
const set<string>  merged_region_names{ "Model", "faults", "fractures" };

/// is the name that of a merged region, also with the numbered suffix of unusedRegionName() ("faults_1")?
bool isMergedRegionName( const string& name )
 {
    for ( const auto& m : merged_region_names )
      if ( name == m or (name.compare( 0, m.size()+1, m + "_" ) == 0 and
                         name.find_first_not_of( "0123456789", m.size()+1 ) == string::npos and name.size() > m.size()+1) )
        return true;
    return false;
 }

/// is the region a single-dimension region of lower dimension than the model (surface in 3D, line in 2D)?
template<uint32_t dim>
bool isLowerDimensional( const Region<dim>& region )
 {
    const pair<int32_t,int32_t> region_dim = region.ElementSpatialDimensions();
    return region_dim.first == 1 and region_dim.second == static_cast<int32_t>(dim) - 1;
 }


/// reads one value from the stream and throws a meaningful exception if this fails
template<class T>
void readValue( istream& is, T& value, const char* what, const char* source )
 {
    if ( !(is >> value) )
      throw csmp::Exception( ERROR, source, (string("could not read ") + what).c_str() );
 }


/**
   Creates the variable if it does not exist yet (with the given notation, unit, type, placement and range),
   and initialises it with init_value on the whole model (NODE, ELEMENT) or all regions (REGION).
   If it exists, its type and placement are checked. Returns true if the variable was created.
*/
bool ensureVariable( Model<3U>& model, const char* name, const char* notation, const char* unit,
                     VARIABLE_TYPE type, PLACEMENT place, double vmin, double vmax, double init_value,
                     uint32_t vsize=1U )
 {
    if ( model.Database().IsDefined( name ) ) {
         if ( model.Database().Type( name ) != type or model.Database().Placement( name ) != place )
           throw csmp::Exception( ERROR, "faultPermeabilityModelling:",
                                  (string("variable '") + name + "' exists with a type or placement that differs from that required by the fault modelling").c_str() );
         return false;
      }
    model.CreateProperty( name, notation, unit, type, place, vsize, vmin, vmax, "computed" );
    if ( type == SCALAR )
      model.InputPropertyValue( name, makeScalar(PLAIN,init_value) );
    cout <<"\tcreated variable '"<< name <<"' ["<< unit <<"]";
    if ( type == SCALAR ) cout <<", initial value "<< init_value;
    cout << endl;
    return true;
 }

} // end anonymous namespace





/**  selectFractureRegions

     Selects the regions named in the list: a name is an exact region name, or a prefix if it ends with '*'.
     A name that is neither an exact region name nor ends with '*' is treated as a prefix as well (legacy
     data files that list e.g. 'FRACS' for FRACS1, FRACS2). Prefixes select only lower-dimensional regions
     (surfaces in 3D, lines in 2D), and never the merged regions 'Model', 'faults' and 'fractures'.

     @throw csmp::Exception if an exact name is not lower-dimensional, or if nothing was selected.
*/
template<uint32_t dim>
set<string>  selectFractureRegions( const Model<dim>& model, const vector<string>& names_or_prefixes )
 {
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
    set<string>  regions;

    // all region names, unique and non-unique
    map<string,const Region<dim>*>  all_regions;
    for ( auto git=model.UniqueRegionsBegin(); git!=model.UniqueRegionsEnd(); ++git ) all_regions[(*git).first] = &(*git).second;
    for ( auto git=model.RegionsBegin(); git!=model.RegionsEnd(); ++git )             all_regions[(*git).first] = &(*git).second;

    for ( const auto& token : names_or_prefixes )
      {
         if ( token.empty() )
           throw csmp::Exception( ERROR, "selectFractureRegions:", "encountered empty region name." );
         const bool explicit_prefix = token.back() == '*';
         // 1. exact name
         if ( !explicit_prefix and all_regions.count(token) ) {
              if ( !isLowerDimensional( *all_regions[token] ) )
                throw csmp::Exception( ERROR, "selectFractureRegions:",
                                       ("region '" + token + "' is not a fault / fracture region (surface in 3D, line in 2D)").c_str() );
              regions.insert( token );
              continue;
           }
         // 2. prefix
         const string prefix = explicit_prefix ? token.substr( 0, token.size()-1 ) : token;
         size_t n_selected(0U);
         for ( const auto& [name, region] : all_regions )
           if ( name.compare( 0, prefix.size(), prefix ) == 0 and !isMergedRegionName(name) and isLowerDimensional( *region ) ) {
                regions.insert( name );
                n_selected++;
             }
         if ( n_selected == 0U )
           csmp_error.Note( WARNING, "selectFractureRegions:", token.c_str(), "no fault / fracture region matches this name or prefix." );
         else if ( !explicit_prefix )
           cout <<"\nselectFractureRegions: '"<< token <<"' is not a region name and was used as a prefix ("<< n_selected <<" regions).\n";
      }

    if ( regions.empty() )
      throw csmp::Exception( ERROR, "selectFractureRegions:", "none of the names / prefixes selected a fault or fracture region." );

    cout <<"\n\tregion(s) incorporated into the input list: ";
    for ( const auto& r : regions ) cout << r <<" ";
    cout <<"\n\n";
    return regions;

 } // end selectFractureRegions

template set<string> selectFractureRegions( const Model<3>&, const vector<string>& );
template set<string> selectFractureRegions( const Model<2>&, const vector<string>& );




/**  inputFromFile

     Reads user input from text file '*-permeability-modeling-data.txt' into its argument variables.
     For the file format see the documentation in faultPermeabilityModelling.h. Every read is checked.

     @param sample_location  returns the optional model coordinates of the stress measurement (empty if not given)
*/
template<uint32_t dim>
void inputFromFile( const Model<dim>& model,
                    const char* file_name,
                    set<string>& regions,
                    double& depth, double& rdensity, double& overburden,
                    double& Sv, double& SH, double& Sh, double& trend, vector<double>& sample_location )
 {
    assert( file_name != NULL );

    ifstream ifs(file_name);
    if ( !ifs.is_open() )
      throw csmp::Exception( ERROR, "inputFromFile",
                             file_name,   "file specifying permeability-model input variables is missing");
    regions.clear();
    sample_location.clear();

    // reading header line printing it to screen and swallowing the line thereafter
    string text;
    getline( ifs, text );
    cout <<"\ninputFromFile: file header: "<< text << endl;
    getline( ifs, text );

    long n_regions(0);
    readValue( ifs, n_regions, "the number of regions", "inputFromFile:" );
    if ( n_regions < 1 or n_regions > 9999 )
      throw csmp::Exception( ERROR, "inputFromFile:", "the number of regions must be between 1 and 9999." );
    vector<string>  names(static_cast<size_t>(n_regions));
    for ( auto& name : names ) readValue( ifs, name, "a region name", "inputFromFile:" );
    regions = selectFractureRegions( model, names );

    // data required for initializing the stress state
    readValue( ifs, depth,      "the depth (TVD) of the stress measurement", "inputFromFile:" );
    readValue( ifs, rdensity,   "the rock density", "inputFromFile:" );
    readValue( ifs, overburden, "the overburden pressure", "inputFromFile:" );
    readValue( ifs, Sv,         "Sv", "inputFromFile:" );
    readValue( ifs, SH,         "SH", "inputFromFile:" );
    readValue( ifs, Sh,         "Sh", "inputFromFile:" );
    readValue( ifs, trend,      "the trend of SHmax", "inputFromFile:" );

    // optional sample location
    double xyz[3];
    if ( ifs >> xyz[0] ) {
         readValue( ifs, xyz[1], "the y-coordinate of the stress measurement", "inputFromFile:" );
         readValue( ifs, xyz[2], "the z-coordinate of the stress measurement", "inputFromFile:" );
         sample_location.assign( xyz, xyz+3 );
      }
    else if ( !ifs.eof() )
      throw csmp::Exception( ERROR, "inputFromFile:", file_name, "unexpected text after the trend of SHmax (expected: x y z of the stress measurement or nothing)." );

    cout <<"\ninputFromFile: region names and stress data stored in '"<< file_name <<"' read successfully."<< endl;

 } // end inputFromFile

template void inputFromFile( const Model<3>&, const char*, set<string>&, double&, double&, double&,
                             double&, double&, double&, double&, vector<double>& );

template void inputFromFile( const Model<2>&, const char*, set<string>&, double&, double&, double&,
                             double&, double&, double&, double&, vector<double>& );




/// reads region names and stress data from the console
template<uint32_t dim>
void inputFromConsole( const Model<dim>& model, set<string>& regions,
                       double& depth, double& rdensity, double& overburden,
                       double& Sv, double& SH, double& Sh, double& trend, vector<double>& sample_location )
 {
    Standard_IO_Handler  stdio;
    sample_location.clear();
    cout <<"\n\nEnter number and names of fault / fracture regions to be considered (exact names, or prefixes ending with '*'): ";
    long n_regions(0);
    readValue( cin, n_regions, "the number of regions", "inputFromConsole:" );
    if ( n_regions < 1 or n_regions > 9999 )
      throw csmp::Exception( ERROR, "inputFromConsole:", "the number of regions must be between 1 and 9999." );
    vector<string>  names(static_cast<size_t>(n_regions));
    for ( auto& name : names ) readValue( cin, name, "a region name", "inputFromConsole:" );
    regions = selectFractureRegions( model, names );

    cout <<"\nEnter information about in situ stress and the location of measurement.\n";
    cout <<"\n\tEnter TVD of the measurement (m), ambient rock density (kg/m3), and lithostatic load (Pa; 0: density g TVD): ";
    readValue( cin, depth, "the depth", "inputFromConsole:" );
    readValue( cin, rdensity, "the rock density", "inputFromConsole:" );
    readValue( cin, overburden, "the lithostatic load", "inputFromConsole:" );
    cout <<"\n\tEnter values for Sv, SH, Sh as normalized by lithostatic load: ";
    readValue( cin, Sv, "Sv", "inputFromConsole:" );
    readValue( cin, SH, "SH", "inputFromConsole:" );
    readValue( cin, Sh, "Sh", "inputFromConsole:" );
    cout <<"\n\tEnter the trend of SH max (azimuth clockwise from north, 0-360 degrees): ";
    readValue( cin, trend, "the trend", "inputFromConsole:" );
    if ( !stdio.YesNo("\tIs the stress measurement located at the barycenter of the model (at the TVD entered)") ) {
         double xyz[3];
         cout <<"\n\tEnter the model coordinates x, y (= elevation), z of the stress measurement: ";
         for ( double& c : xyz ) readValue( cin, c, "a coordinate", "inputFromConsole:" );
         sample_location.assign( xyz, xyz+3 );
      }
 } // end inputFromConsole

template void inputFromConsole( const Model<3>&, set<string>&, double&, double&, double&,
                                double&, double&, double&, double&, vector<double>& );

template void inputFromConsole( const Model<2>&, set<string>&, double&, double&, double&,
                                double&, double&, double&, double&, vector<double>& );




/// writing fault modeling input data into text file (format read by inputFromFile())
void outputToFile( const char* file_name,
                   const set<string>& regions,
                   double depth, double rdensity, double overburden,
                   double Sv, double SH, double Sh, double trend, const vector<double>& sample_location )
 {
    assert( file_name != NULL );

    ofstream ofs(file_name);
    if ( !ofs.is_open() )
      throw csmp::Exception( ERROR, "outputToFile",
                             file_name,   "file for the permeability-model input variables could not be opened");

    ofs <<"'"<< file_name <<"' fault regions + TVD (m), rock density (kg/m3), lithostatic load (Pa), Sv, SH, Sh, SHmax azimuth, [x y z of measurement]\n\n";

    ofs << regions.size() <<" ";
    for ( auto it=regions.begin(); it!=regions.end(); ++it )
      ofs << (*it) <<" ";
    ofs <<"\n";

    // data required for initializing the stress state
    ofs.precision(12);
    ofs << depth <<" "<< rdensity <<" "<< overburden <<" "<< Sv <<" "<< SH <<" "<< Sh <<" "<< trend;
    if ( sample_location.size() == 3U )
      ofs <<"\n"<< sample_location[0] <<" "<< sample_location[1] <<" "<< sample_location[2];
    ofs <<"\n";
    ofs.close();

    cout <<"\noutputToFile: '"<< file_name <<"' written successfully."<< endl;

 } // end outputToFile




/**  inSituStressForModel

     Constructs the InSituStress from the data of the permeability-modelling data file / console:

     - depth < 0 (legacy files): depth is the y-coordinate (elevation) of the measurement; TVD = overburden / (density g)
     - overburden <= 0: overburden = density g TVD
     - sample location: as given (3 coordinates), else (legacy) (x_c, depth, z_c), else the model barycenter
       (x_c, y_c, z_c); in 2D map-view models (x_c, y_c, 0) for display only (all elements are at the TVD).

     @param sample_location returns the sample location used (for outputToFile())
*/
template<uint32_t dim>
InSituStress  inSituStressForModel( const Model<dim>& model, double depth, double rdensity, double overburden,
                                    double Sv, double SH, double Sh, double trend, vector<double>& sample_location )
 {
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );
    if ( !(rdensity > 0.) )
      throw csmp::Exception( ERROR, "inSituStressForModel:", "the rock density must be positive." );

    const bool  legacy_elevation = depth < 0.;
    double      tvd(depth);
    if ( legacy_elevation ) {
         if ( !(overburden > 0.) )
           throw csmp::Exception( ERROR, "inSituStressForModel:", "a negative depth (legacy: elevation of the measurement) requires the lithostatic load." );
         tvd = overburden / (rdensity * ACC_GRAVITY);
         csmp_error.Note( WARNING, "inSituStressForModel:", "negative depth interpreted as the elevation (y) of the stress measurement (legacy input);",
                          ("TVD derived from the lithostatic load: " + to_string(tvd) + " m").c_str() );
      }
    if ( !(tvd > 0.) )
      throw csmp::Exception( ERROR, "inSituStressForModel:", "the depth (TVD) of the stress measurement must be positive." );
    if ( !(overburden > 0.) ) {
         overburden = rdensity * ACC_GRAVITY * tvd;
         cout <<"\ninSituStressForModel: lithostatic load computed from density g TVD: "<< overburden <<" Pa\n";
      }

    InSituStress  stress( tvd, rdensity, overburden, Sv, SH, Sh, trend );

    const Point<dim> bc = centerOfGravity( model );
    if ( sample_location.size() != 3U ) {
         if constexpr ( dim == 3 ) sample_location = { bc[0], legacy_elevation ? depth : bc[1], bc[2] };
         else                      sample_location = { bc[0], bc[1], 0. };
      }
    stress.SampleLocation( sample_location[0], sample_location[1], sample_location[2] );
    stress.Out();
    return stress;

 } // end inSituStressForModel

template InSituStress inSituStressForModel( const Model<3>&, double, double, double, double, double, double, double, vector<double>& );
template InSituStress inSituStressForModel( const Model<2>&, double, double, double, double, double, double, double, vector<double>& );




/// returns base_name, or base_name + "_<n>" if a region of that name exists already
template<uint32_t dim>
string  unusedRegionName( const Model<dim>& model, const string& base_name )
 {
    string  name(base_name);
    for ( int n=1; model.ContainsRegion(name); ++n ) name = base_name + "_" + to_string(n);
    return name;
 }

template string unusedRegionName( const Model<3>&, const string& );
template string unusedRegionName( const Model<2>&, const string& );





/**  =========================================================================================

     FAULT PERMEABILITY MODELING

     Driving all options provided:

     - contouring distance on fault planes
     - computation of shear and fault normal stress followed by evaluation of failure criteria
     - dilatation of the critically stressed parts of the fault planes
     - fracture, breccia and composite fault permeability (with optional permeability halo for SKUA)

     Variables that are needed but not defined in the model are created (and listed on the screen); these
     include 'failure', 'dilatation', 'tipline distance', 'centerline distance', 'fault size', 'fracture intensity',
     the stresses, 'slip patch area', 'fracture permeability', 'fault breccia permeability' and the mechanical
     region properties ('Youngs modulus', 'shear modulus', 'Poissons ratio', 'tensile strength',
     'unconfined compressive strength', 'friction coefficient', 'cohesion'), the latter with the defaults
     E = 30 GPa, nu = 0.2, G = E/(2(1+nu)), TS = 7.7 MPa, UCS = 50 MPa, mu = 0.6, C = 5 MPa.
     'porosity' and 'permeability' (element) must exist. If 'fault throw' (element) is defined, it is used as
     displacement measure for the fault core (see FaultFlowPropertyCalculator::PermeabilityFromStressAndDilatation()).

     Dialogue (prompts in this order; [..] only under the stated condition):

      [ replace porosity values below the database minimum?                 (if such values exist)          y/n ]
        do you have a fault and stress data file (<model>-permeability-modeling-data.txt)?                    y/n
      [ n: number and names of regions; TVD, density, lithostatic load; Sv SH Sh; trend; at barycenter? y/n
           [n: x y z of the measurement] ]
      [ fracture intensity (fractures per m) within the fault zones (if zero or undefined on faults)           ]
      [ fault zone width (m)                                       (if 'thickness' is zero or undefined on faults) ]
      [ initial fracture porosity of the fault zones               (if 'porosity' is zero or undefined on faults) ]
      [ replace 'fluid pressure' by hydrostatic pressure?          (if pf > 0 and defined on all faults)     y/n ]
        limit on fracture aperture (m)
        calculate a fault permeability halo array for SKUA?                                                    y/n
        continue with the composite fault permeability?                                                        y/n
      [ n: replace by breccia k? y/n  [n: replace by fracture k? y/n] ]
        smooth the computed permeability values?                                                               y/n
        scale the computed permeability values?                                     y/n  [y: scale factor]
        impose upper and lower limits on fault permeability?                       y/n  [y: k_max, k_min]
        output permeability values as point data to SKUA?                                                     y/n
        save the model with the computed properties under a new name?             y/n  [y: new model name]

    =========================================================================================
*/
void faultPermeabilityModelling( const char* model_name )
 {
    ErrorHandler&  csmp_error( ErrorHandler::Instance() );

    string  report(model_name);
    report +="-";
    report +="fault_permeability_modeling";
    Standard_IO_Handler  stdio( report.c_str() );

    string  fault_permeability_modeling_data(model_name);
    fault_permeability_modeling_data +="-permeability-modeling-data.txt";

    // 1. reading model with assigned properties etc. from CSMP native binary format
    Model<3U>    model(string{model_name});

    // 1.1 checking input properties that are relevant to the property modeling
    for ( const char* required : { "porosity", "permeability" } )
      if ( !model.Database().IsDefined(required) or model.Database().Type(required) != SCALAR or
           model.Database().Placement(required) != ELEMENT )
        throw csmp::Exception( ERROR, "faultPermeabilityModelling:", required, "a scalar element variable of this name is required." );

    double var_min, var_max;
    model.Database().RangeOf( "porosity", var_min, var_max );
    cout <<"\nfault_permeability_modeling: testing ranges of input variables..."<< endl;
    if ( printRangeOfVariable( model, "porosity", false ) < var_min ) {
         cout <<"\n\tValue(s) below minimum 'porosity' (phi_min="<< var_min <<") detected\n";
         if ( stdio.YesNo("faultPermeabilityModelling: replace by minimum value from PropertyDatabase") )
           {
              csmp::Index phi_key = model.Database().StorageKey("porosity");
              Region<3U>&  mref=model.Region("Model");
              for ( auto it=mref.CellsBegin(); it!=mref.CellsEnd(); it++ )
                if ( (*it)->Read(phi_key) < var_min )
                  (*it)->Store( phi_key, makeScalar( (*it)->Status(phi_key),var_min) );
           }
      }

    // 2. getting the faults in the flow domain and the stress data from file or screen
    set<string>     faults;
    double          depth(NAN), rdensity(NAN), overburden(NAN), Sv(NAN), SH(NAN), Sh(NAN), trend(NAN);
    vector<double>  sample_location;
    if ( stdio.YesNo("faultPermeabilityModelling: do you have a fault and stress data file (*-permeability-modeling-data.txt)") )
      inputFromFile( model, fault_permeability_modeling_data.c_str(), faults, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
    else {
        inputFromConsole( model, faults, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
        // saving the input for the next run
        outputToFile( fault_permeability_modeling_data.c_str(), faults, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
      }

    // 3. establishing the state of stress (sample location: from file / console, else model barycenter)
    const InSituStress stress = inSituStressForModel( model, depth, rdensity, overburden, Sv, SH, Sh, trend, sample_location );
    // documenting the input that was used
    outputToFile( (string(model_name) + "-permeability-modeling-data-used.txt").c_str(), faults, stress.Depth(), stress.Density(),
                  stress.OverburdenPressure(), Sv, SH, Sh, stress.Trend(), sample_location );

    string  stress_file_name(model_name);
    stress_file_name +="-stress_tensor";
    Point<3U> xyz_min, xyz_max;
    model.MinMaxCoordinates( xyz_min, xyz_max );
    const double max_dimension(std::max(xyz_max[0U]-xyz_min[0U],std::max(xyz_max[1U]-xyz_min[1U],xyz_max[2U]-xyz_min[2U])));
    stress.OutStressTensorToVTK( stress_file_name, max_dimension/5. );

    // 4. creating the variables the fault modelling needs, if missing
    cout <<"\n\n\nfaultPermeabilityModelling: checking / creating the variables needed for the fault modelling...\n";
    ensureVariable( model, "failure",                    "FF",  "X",    SCALAR, ELEMENT, -1.,     4.,     0. );
    ensureVariable( model, "dilatation",                 "DIL", "X",    SCALAR, ELEMENT, -1.,     1.,     0. );
    ensureVariable( model, "tipline distance",           "DTL", "m",    SCALAR, ELEMENT, 0.,      1.0e6,  0. );
    ensureVariable( model, "centerline distance",        "DCL", "m",    SCALAR, ELEMENT, 0.,      1.0e6,  0. );
    ensureVariable( model, "normal stress",              "SN",  "Pa",   SCALAR, ELEMENT, -1.0e10, 1.0e10, 0. );
    ensureVariable( model, "shear stress",               "SS",  "Pa",   SCALAR, ELEMENT, -1.0e10, 1.0e10, 0. );
    ensureVariable( model, "effective stress",           "SSE", "Pa",   SCALAR, ELEMENT, -1.0e10, 1.0e10, 0. );
    ensureVariable( model, "overburden stress",          "OS",  "Pa",   SCALAR, ELEMENT, 0.,      1.0e10, 0. );
    ensureVariable( model, "fracture permeability",      "KFR", "m2",   SCALAR, ELEMENT, 0.,      1.,     0. );
    ensureVariable( model, "fault breccia permeability", "KBR", "m2",   SCALAR, ELEMENT, 0.,      1.,     0. );
    ensureVariable( model, "fault size",                 "FS",  "m",    SCALAR, REGION,  0.,      1.0e6,  0. );
    ensureVariable( model, "slip patch area",            "AS",  "m2",   SCALAR, REGION,  0.,      1.0e12, 0. );
    const bool intensity_created =
    ensureVariable( model, "fracture intensity",         "FI",  "1/m",  SCALAR, ELEMENT, 0.,      1000.,  0. );
    // mechanical properties of the faulted rock (defaults: see function documentation)
    const double E_default(30.0e9), nu_default(0.2);
    ensureVariable( model, "Youngs modulus",             "E",   "Pa",   SCALAR, REGION,  1.0e7,   1.0e11, E_default );
    ensureVariable( model, "Poissons ratio",             "NU2", "X",    SCALAR, REGION,  0.01,    0.4999, nu_default );
    ensureVariable( model, "shear modulus",              "G",   "Pa",   SCALAR, REGION,  1.0e7,   5.0e10, E_default / (2. * (1. + nu_default)) );
    ensureVariable( model, "tensile strength",           "TS",  "Pa",   SCALAR, REGION,  1.0e5,   2.0e8,  7.7e6 );
    ensureVariable( model, "unconfined compressive strength", "UCS", "Pa", SCALAR, REGION, 1.0e6, 5.0e9, 5.0e7 );
    ensureVariable( model, "friction coefficient",       "MU",  "X",    SCALAR, REGION,  0.1,     1.2,    0.6 );
    ensureVariable( model, "cohesion",                   "C",   "Pa",   SCALAR, REGION,  0.,      5.0e7,  5.0e6 );
    const bool thickness_created =
    ensureVariable( model, "thickness",                  "h",   "m",    SCALAR, ELEMENT, 0.,      1.0e3,  0. );
    const bool pressure_created =
    ensureVariable( model, "fluid pressure",             "PF",  "Pa",   SCALAR, NODE,    -1.0e9,  1.0e10, 0. );

    // 5. forming a joint fault region (with a name that does not collide with existing regions)
    const string  faults_region = unusedRegionName( model, "faults" );
    model.MergeRegions( faults, faults_region.c_str() );
    cout <<"\n\n\nfaultPermeabilityModelling: the following faults (merged into region '"<< faults_region
         <<"') will be considered in the property modeling:\n\n";
    for ( set<string>::const_iterator i=faults.begin(); i!=faults.end(); i++ ) cout << (*i) <<" "; cout <<"\n\n";
    Region<3U>&  fref( model.Region( faults_region.c_str() ) );

    // 5.1 fault zone properties that must be defined on the faults
    double fmin, fmax;
    fref.MinMaxOf( "fracture intensity", fmin, fmax );
    // (negated comparisons: NaN values, e.g. of variables that were not stored in the VSet, count as undefined)
    if ( intensity_created or !(fmax > 0.) or !std::isfinite(fmin) ) {
         const double f_intensity = stdio.RecordChoice("\tEnter fracture intensity (fractures per m) within the fault zones:", 0., 1000. );
         fref.InputPropertyValue( "fracture intensity", makeScalar(PLAIN,f_intensity) );
      }
    fref.MinMaxOf( "thickness", fmin, fmax );
    if ( thickness_created or !(fmax > 0.) or !std::isfinite(fmin) ) {
         const double width = stdio.RecordChoice("\tEnter the fault zone width (m) ('thickness' of the fault elements):", 1.0e-3, 1.0e3 );
         fref.InputPropertyValue( "thickness", makeScalar(PLAIN,width) );
      }
    else if ( fmin <= 0. )
      csmp_error.Note( WARNING, "faultPermeabilityModelling:", "some fault elements have zero 'thickness': their dilatation will be zero." );
    // initial porosity of the fault zones (to which the dilatation is added); in models converted from geological
    // models it is often only assigned to the volume elements
    fref.MinMaxOf( "porosity", fmin, fmax );
    if ( !(fmin > 0.) or !std::isfinite(fmax) ) {
         double phi_min, phi_max;
         model.Database().RangeOf( "porosity", phi_min, phi_max );
         const double phi = stdio.RecordChoice("\tEnter the initial fracture porosity of the fault zones (average aperture = porosity / fracture intensity):",
                                                std::max(phi_min,1.0e-5), std::min(phi_max,0.5) );
         fref.InputPropertyValue( "porosity", makeScalar(PLAIN,phi) );
      }

    // 5.2 fluid pressure: hydrostatic from the TVD unless the model has a fluid pressure that the user wants to keep
    FaultFlowPropertyCalculator<3>  calculator;
    {
        fref.MinMaxOf( "fluid pressure", fmin, fmax );
        cout <<"\nfaultPermeabilityModelling: 'fluid pressure' on the faults: "<< fmin <<" - "<< fmax <<" Pa\n";
        bool hydrostatic = pressure_created or !(fmax > 0.) or !std::isfinite(fmin) or !std::isfinite(fmax);
        if ( hydrostatic )
          cout <<"\tthe model has no (valid) fluid pressure on the faults: a hydrostatic fluid pressure is computed.\n";
        else
          hydrostatic = stdio.YesNo("faultPermeabilityModelling: Do you want to replace 'fluid pressure' by the hydrostatic pressure (rho_f=1000 kg/m3) computed from the TVD");
        if ( hydrostatic ) {
             // pf = p_atm + rho_f g TVD; TVD of the top of the model from the stress measurement
             const double rho_f(1000.), p_atm(1.01325e5);
             const double pf_top = p_atm + rho_f * ACC_GRAVITY * std::max( 0., stress.DepthAt( xyz_max[1] ) );
             calculator.CalculateLinearFluidPressure( model, pf_top, rho_f );
             printRangeOfVariable( model, faults_region.c_str(), "fluid pressure" );
          }
    }

    // 6. Calculating normalized distances from fault centerlines to fault tips
    cout <<"\n\n\nfaultPermeabilityModelling: calculating geometrical properties of faults...\n";
    calculator.CalculateTipAndCenterLineDistances( model, faults );
    printRangeOfVariable( model, faults_region.c_str(), "tipline distance" );
    printRangeOfVariable( model, faults_region.c_str(), "centerline distance" );
    printRangeOfVariable( model, "fault size" );
    printRangeOfVariable( model, faults_region.c_str(), "porosity" );

    // 7. Estimating fault dilatancy, using the mechanical properties of each fault region
    cout <<"\n\n\nfaultPermeabilityModelling: fault dilatation calculation in model '" << model_name;
    cout <<"', input variable ranges:\n";
    printRangeOfVariable( model, faults_region.c_str(), "permeability" );
    printRangeOfVariable( model, faults_region.c_str(), "fluid pressure" );
    printRangeOfVariable( model, faults_region.c_str(), "thickness" );
    printRangeOfVariable( model, faults_region.c_str(), "fracture intensity" );

    const csmp::Index  E_key(model.Database().StorageKey("Youngs modulus"));
    const csmp::Index  G_key(model.Database().StorageKey("shear modulus"));
    const csmp::Index  nu_key(model.Database().StorageKey("Poissons ratio"));
    const csmp::Index  Ts_key(model.Database().StorageKey("tensile strength"));
    const csmp::Index  UCS_key(model.Database().StorageKey("unconfined compressive strength"));
    const csmp::Index  mu_key(model.Database().StorageKey("friction coefficient"));
    const csmp::Index  C_key(model.Database().StorageKey("cohesion"));
    for ( const auto& fault : faults )
      {
         const Region<3U>&  gref( model.Region( fault.c_str() ) );
         const double  E  = gref.Read( E_key );
         const double  nu = gref.Read( nu_key );
         //                                 E   bulk modulus K = E/(3(1-2nu)), nu, TS, friction coefficient
         MechanicalProperties  rock_props( E, E / (3. * (1. - 2. * nu)), nu, gref.Read( Ts_key ), gref.Read( mu_key ) );
         rock_props.G_   = gref.Read( G_key );
         rock_props.UCS_ = gref.Read( UCS_key );
         rock_props.C_   = gref.Read( C_key );
         calculator.EvaluateFailureAndDilatation( model, { fault }, rock_props, stress );
      }
    cout <<"\n\n\nfaultPermeabilityModelling: 'failure' and 'dilatation' ranges after dilatation calculation:\n";
    printRangeOfVariable( model, faults_region.c_str(), "failure" );
    printRangeOfVariable( model, faults_region.c_str(), "dilatation" );
    {
        // failure statistics (area-weighted) on the faults
        const csmp::Index  fai_key(model.Database().StorageKey("failure"));
        map<long,double>  area_by_mode;
        double total_area(0.);
        for ( auto it=fref.CellsBegin(); it!=fref.CellsEnd(); ++it ) {
             area_by_mode[std::lround((*it)->Read(fai_key))] += (*it)->Volume();
             total_area += (*it)->Volume();
          }
        cout <<"\nfaultPermeabilityModelling: fault area by failure mode (total "<< total_area <<" m2):\n";
        for ( const auto& [mode, area] : area_by_mode )
          cout <<"\t"<< parseFailure( static_cast<FAILURE>(mode) ) <<" ("<< mode <<"): "<< area <<" m2 = "
               << 100. * area / std::max( total_area, DBL_MIN ) <<" %\n";
    }

    // 8. Computing fault permeability from dilatancy and distance from fault tip
    const double max_aperture = stdio.RecordChoice("\n\n\nfault_permeability_modeling: Enter a limit on fracture aperture (m):", 1.0e-6, 1. );

    cout <<"\n\n\nfaultPermeabilityModelling: fault permeability calculation in model '" << model_name;
    cout <<"', input value ranges:\n";
    printRangeOfVariable( model, faults_region.c_str(), "permeability" );
    printRangeOfVariable( model, faults_region.c_str(), "fracture intensity" );
    printRangeOfVariable( model, faults_region.c_str(), "centerline distance" );
    printRangeOfVariable( model, faults_region.c_str(), "dilatation" );
    if ( model.Database().IsDefined("fault throw") )
      printRangeOfVariable( model, faults_region.c_str(), "fault throw" );
    const bool compute_halo_permeability = stdio.YesNo("fault_permeability_modeling: Do you want to calculate a fault permeability halo array for SKUA");
    if ( compute_halo_permeability )
      ensureVariable( model, "fault zone permeability", "KFZ", "m2", ARRAY, ELEMENT, 0., 1., 0., 6U );
    const double tortuosity(1.5);
    calculator.PermeabilityFromStressAndDilatation( model, faults, stress, max_aperture, tortuosity, compute_halo_permeability );

    // 8b. giving the user a choice how to proceed with the results from the permeability modeling
    if ( !stdio.YesNo("faultPermeabilityModelling: Continue with the new composite fault permeability? (if not, you can use either the fracture- or breccia k).") ) {
         if ( stdio.YesNo("\tDo you want to replace the composite fault permeability with the breccia permeability") )
           fref.CopyReplace("fault breccia permeability","permeability");
         else if ( stdio.YesNo("\tDo you want to replace the composite fault permeability with the fracture permeability") )
           fref.CopyReplace("fracture permeability","permeability");
      }

    cout <<"\n\n\nfaultPermeabilityModelling: 'permeability' range after fault permeability calculation:\n";
    printRangeOfVariable( model, faults_region.c_str(), "permeability" );


    // 9. Output of newly computed parameters to VTU
    list<string>  fault_vars;
    fault_vars.push_back("normal stress");
    fault_vars.push_back("shear stress");
    fault_vars.push_back("effective stress");
    fault_vars.push_back("overburden stress");
    fault_vars.push_back("fluid pressure");
    fault_vars.push_back("failure");
    fault_vars.push_back("dilatation");
    fault_vars.push_back("permeability");
    fault_vars.push_back("fracture permeability");
    fault_vars.push_back("fault breccia permeability");
    fault_vars.push_back("tipline distance");
    fault_vars.push_back("centerline distance");
    fault_vars.push_back("thickness");
    if ( model.Database().IsDefined("fault throw") ) fault_vars.push_back("fault throw");
    // Region properties cannot be output to VTU
    // fault_vars.push_back("fault size");
    // fault_vars.push_back("slip patch area");

    VTU_Interface<3U>  vtk_output( model, "fault-property-modeling");
    vtk_output.OutputDataToVTU( (string(model_name) + "-properties"), fault_vars, faults_region, 0 );


    // 10. smooth the result variables if so desired by user
    if ( stdio.YesNo("faultPermeabilityModelling: Do you want to smooth the computed permeability values") ) {
         // temporary node variable, deleted when the handle goes out of scope
         PropertyHandle<3U>  smoothing_node_variable( model, "fault smoothing node variable", SCALAR, NODE );
         smoothElementVariable( model, faults_region.c_str(), "permeability", "fault smoothing node variable", 1 );
         printRangeOfVariable( model, faults_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties1_k_smoothed"), fault_vars, faults_region, 0 );
      }

    // 11. scale the result variable if so desired
    if ( stdio.YesNo("faultPermeabilityModelling: Do you want to scale the computed permeability values") ) {
         double scale_factor = stdio.RecordChoice("\t\tEnter scale factor: ", 1.0e-10, 1.0e10 );
         csmp::Index k_key     = model.Database().StorageKey("permeability");
         ScalarVariable  sc;
         for ( auto it=fref.CellsBegin(); it!=fref.CellsEnd(); ++it ) {
              (*it)->Read( k_key, sc );
              (*it)->Store( k_key, sc *= scale_factor );
           }
         printRangeOfVariable( model, faults_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties2_k_scaled"), fault_vars, faults_region, 0 );
      }

    // 12. bracket the result variable if so desired
    printRangeOfVariable( model, faults_region.c_str(), "permeability" );
    if ( stdio.YesNo("faultPermeabilityModelling: Do you want to manually impose upper- and lower limits on fault permeability") ) {
         double k_max    = stdio.RecordChoice("\t\tEnter desired upper pemeability limit (m2): ");
         double k_min    = stdio.RecordChoice("\t\tEnter desired lower pemeability limit (m2): ");
         if ( k_min > k_max ) std::swap( k_min, k_max );
         csmp::Index k_key = model.Database().StorageKey("permeability");
         ScalarVariable  sc;
         for ( auto it=fref.CellsBegin(); it!=fref.CellsEnd(); ++it ) {
              (*it)->Read( k_key, sc );
              if      ( sc() < k_min ) sc = k_min;
              else if ( sc() > k_max ) sc = k_max;
              (*it)->Store( k_key, sc );
           }
         printRangeOfVariable( model, faults_region.c_str(), "permeability" );
         vtk_output.OutputDataToVTU( (string(model_name) + "-properties3_k_limited"), fault_vars, faults_region, 0 );
      }

    // 13. Output of newly computed permeability data to SKUA
    if ( stdio.YesNo("faultPermeabilityModelling: Do you want to output permeability values as point data to SKUA") ) {
         cout <<"\n\n\nfaultPermeabilityModelling: output of permeability data to SKUA point cloud."<< endl;
         SKUA_Interface      SKUA_output;
         set<string>  scalar_elmt_vars;
         scalar_elmt_vars.insert("permeability");
         scalar_elmt_vars.insert("shear stress");
         scalar_elmt_vars.insert("effective stress");
         scalar_elmt_vars.insert("failure");
         SKUA_output.VariablesToPointCloud( model, faults, (string(model_name) + "-SKUA_point_cloud.txt").c_str(), scalar_elmt_vars );
         if ( compute_halo_permeability )
           SKUA_output.SurfaceArrayVariableToPointCloud( model, faults, (string(model_name) +
                                                       "-perm-SKUA_laterally_extended_point_cloud.txt").c_str(), "fault zone permeability" );
      }

    // 14. saving model to disk under a new name (the input model is never overwritten)
    if ( stdio.YesNo("faultPermeabilityModelling: Do you want to save the model with the computed properties under a new name") ) {
         string  new_name = stdio.RecordLiteralChoice("\tEnter the new model name:");
         if ( new_name.empty() or new_name == model_name ) {
              new_name = string(model_name) + "-fault_k";
              cout <<"\n\tthe input model is not overwritten; saving as '"<< new_name <<"'\n";
           }
         model.OutputToBinaryFile( new_name.c_str() );
      }

    stdio.Out();
    cout <<"\n\nfaultPermeabilityModelling: That's it!"<< endl;

 } // end faultPermeabilityModelling

} // end csmp
