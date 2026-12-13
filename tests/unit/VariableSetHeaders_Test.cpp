// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "VariableSetHeaders_Test.h"
#include "PropertyDatabase.h"
#include "Exception.h"
#include "VariableSet_TracerTransfer.h"
#include "VariableSet_CO2GeoSequestration.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

using namespace std;
namespace fs = std::filesystem;

namespace csmp {

namespace {

    const char* const regenerated_directory{ "regenerated_variable_sets" };

    string fileContents( const fs::path& file )
    {
        ifstream ifs( file, ios::binary );
        ostringstream contents;
        contents << ifs.rdbuf();
        return contents.str();
    }

} // anonymous namespace


void VariableSetHeaders_Test::run()
{
    // variable file (tests/dataset, the working directory of the tests)  ->  struct  ->  committed header (non-GIT-files)
    CommittedHeaderMatchesVariableFile( "VariableSet_TracerTransfer-variables.txt", "VariableSet_TracerTransfer",
                                        "VariableSet_TracerTransfer.h" );
    CommittedHeaderMatchesVariableFile( "CO2-geo-sequestration-variables.txt", "VariableSet_CO2GeoSequestration",
                                        "VariableSet_CO2GeoSequestration.h" );
    // sets that no code uses yet (their headers are deliberately not included here: see DeleteRefusesVariablesOfIncludedSets)
    CommittedHeaderMatchesVariableFile( "VariableSet_TwoPhaseFlow-variables.txt", "VariableSet_TwoPhaseFlow",
                                        "VariableSet_TwoPhaseFlow.h" );
    CommittedHeaderMatchesVariableFile( "VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt",
                                        "VariableSet_CO2GeoSequestrationFullMultiphysics",
                                        "VariableSet_CO2GeoSequestrationFullMultiphysics.h" );
    CommittedHeaderMatchesVariableFile( "VariableSet_TracerTransferParametricSpace-variables.txt",
                                        "VariableSet_TracerTransferParametricSpace",
                                        "VariableSet_TracerTransferParametricSpace.h" );
    SetConstructorsAcceptTheirVariableFiles();
    GeneratorRefusesInvalidSets();
    DeleteRefusesVariablesOfIncludedSets();
}


/// regenerates the header of a variable set from its variable file and compares it byte by byte with the committed one
void VariableSetHeaders_Test::CommittedHeaderMatchesVariableFile( const string& variable_file, const string& set_name,
                                                                  const string& header_file )
{
#ifdef CSMP_SOURCE_DIR
    const fs::path committed = fs::path( CSMP_SOURCE_DIR ) / "non-GIT-files" / header_file;
    _test( fs::exists( variable_file ) );
    if ( !fs::exists( variable_file ) ) return;

    fs::create_directories( regenerated_directory );
    const fs::path regenerated = fs::absolute( fs::path( regenerated_directory ) / header_file );

    const PropertyDatabase<3U> db( variable_file.c_str() );
    const bool written = db.WriteVariableSetToHeaderFile( regenerated.string().c_str(), set_name.c_str() );
    _test( written );
    if ( !written ) return;

    // a new set has no committed header yet: the regenerated one is its first version
    const bool identical = fs::exists( committed ) && fileContents( regenerated ) == fileContents( committed );
    _test( identical );
    if ( !identical )
      cout <<"\nVariableSetHeaders_Test: "<< header_file <<" differs from its variable file "<< variable_file
           <<". If the variable file is right, review and copy the regenerated header:\n"
           <<"   diff "<< committed.string() <<" "<< regenerated.string() <<"\n"
           <<"   cp "<< regenerated.string() <<" "<< committed.string() << endl;
#else
    cout <<"\nVariableSetHeaders_Test: CSMP_SOURCE_DIR is not defined, committed header "<< header_file
         <<" of "<< set_name <<" (from "<< variable_file <<") not compared"<< endl;
#endif
}


/// the constructor of a committed set checks type, placement (and array length) of each key against the model's database
void VariableSetHeaders_Test::SetConstructorsAcceptTheirVariableFiles()
{
    try {
         const PropertyDatabase<3U> tracer_db( "VariableSet_TracerTransfer-variables.txt" );
         const variables::VariableSet_TracerTransfer tracer( tracer_db );
         _test( tracer.key_out_.IsDefined() );

         const PropertyDatabase<3U> co2_db( "CO2-geo-sequestration-variables.txt" );
         const variables::VariableSet_CO2GeoSequestration co2( co2_db );
         _test( co2.key_vt.IsDefined() );
      }
    catch ( const exception& e ) {
         cout <<"\nVariableSetHeaders_Test: a variable set rejected the database of its own variable file: "<< e.what() << endl;
         _test( false );
      }

    // a database that lacks a variable of the set is rejected
    PropertyDatabase<3U> incomplete;
    incomplete.AddProperty( "outflow", "out_", "m3", SCALAR, NODE );
    bool rejected{ false };
    try { const variables::VariableSet_TracerTransfer tracer( incomplete ); }
    catch ( const exception& ) { rejected = true; }
    _test( rejected );
}


/// sets the generator must refuse, because their header would not compile or would not describe the variables uniquely
void VariableSetHeaders_Test::GeneratorRefusesInvalidSets()
{
    fs::create_directories( regenerated_directory );
    const string header = ( fs::path( regenerated_directory ) / "VariableSet_Invalid.h" ).string();

    PropertyDatabase<3U> db;
    db.AddProperty( "fluid pressure", "PF", "Pa", SCALAR, NODE );
    _test( db.WriteVariableSetToHeaderFile( header.c_str(), "VariableSet_Valid" ) );
    _test( !db.WriteVariableSetToHeaderFile( header.c_str(), "VariableSet-Invalid" ) );   // not a C++ identifier

    // a notation used twice (AddProperty() refuses that, but a variable file is read as it is)
    const string duplicate_file = ( fs::path( regenerated_directory ) / "DuplicateNotation-variables.txt" ).string();
    {
        ofstream ofs( duplicate_file );
        ofs <<"name\tnotation\tunit\ttype\tminval\tmaxval\tplacement\n"
            <<"fluid pressure\tPF\tPa\tSCALAR\t0\t1e9\tNODE\n"
            <<"previous fluid pressure\tPF\tPa\tSCALAR\t0\t1e9\tNODE\n";
    }
    const PropertyDatabase<3U> duplicate_db( duplicate_file.c_str() );
    _test( !duplicate_db.WriteVariableSetToHeaderFile( header.c_str(), "VariableSet_DuplicateNotation" ) );

    PropertyDatabase<3U> db2;
    db2.AddProperty( "porosity", "phi-eff", "-", SCALAR, ELEMENT );                         // notation not an identifier
    _test( !db2.WriteVariableSetToHeaderFile( header.c_str(), "VariableSet_InvalidNotation" ) );
}



/**
   The variables of every set whose header is included in the program are registered before main, and
   PropertyDatabase::DeleteProperty() throws instead of deleting one of them. This test program includes
   VariableSet_TracerTransfer.h and VariableSet_CO2GeoSequestration.h, but none of the sets that no code uses.
*/
void VariableSetHeaders_Test::DeleteRefusesVariablesOfIncludedSets()
{
    _test( VariableSetsContaining( "outflow" ).count( "VariableSet_TracerTransfer" ) == 1 );
    _test( VariableSetsContaining( "fluid pressure" ).count( "VariableSet_TracerTransfer" ) == 1 );
    _test( VariableSetsContaining( "fluid pressure" ).count( "VariableSet_CO2GeoSequestration" ) == 1 );
    _test( VariableSetsContaining( "stress-y" ).empty() );                // only in VariableSet_TwoPhaseFlow, not included
    _test( VariableSetsContaining( "not a variable of any set" ).empty() );

    PropertyDatabase<3U> db;
    db.AddProperty( "outflow", "out_", "m3", SCALAR, NODE );
    db.AddProperty( "scratch variable", "SV", "-", SCALAR, NODE );

    bool refused{ false };
    try { db.DeleteProperty( "outflow" ); }
    catch ( const Exception& ) { refused = true; }
    _test( refused );
    _test( db.IsDefined( "outflow" ) );                                    // still there, with its key unchanged

    db.DeleteProperty( "scratch variable" );                               // a variable of no set can be deleted
    _test( !db.IsDefined( "scratch variable" ) );
}

} // csmp
