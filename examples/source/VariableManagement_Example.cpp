// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/**
    @file VariableManagement_Example.cpp

    @brief Software functionality: variable files, CSMP binary files and variable sets

    @section VariableManagement_Example_cpp_purpose Purpose

    Shows how the variables of a model are defined, stored, exchanged and turned into compile-time keys:

      1.  Variable files: the definition of the variables of a model, with optional columns
      2.  Building a model and saving it as CSMP binary files
      3.  Reading only a subset of the variables back
      4.  Adding variables at runtime
      5.  Exchanging the variable file of an existing model
      6.  Variable sets: writing a header with compile-time keys (INDEX) from a variable file
      7.  Using a variable set in code, the checks its constructor makes, and why its variables cannot be deleted

    @section VariableManagement_Example_cpp_requirements Requirements

    - Minimum-variables.txt, CSMP-1phase-variables.txt, VariableManagement_Example-variables.txt
      (example_inputs/variables_and_configuration_files)

    Output (example_outputs/VariableManagement_Example/): the models VariableManagement_Example_model, ..._model1,
    ..._model2 (CSMP binary files) and the variable set header VariableManagement_Example_VariableSet.h.

    @author S.K. Matthai
*/

#include "VariableManagement_Example.h"
#include "exampleHelpers.h"
#include "vsetMakers.h"
#include "ModelTopology.h"
#include "Model.h"
#include "PropertyDatabase.h"
#include "VariableSet_TracerTransfer.h"

#include <filesystem>
#include <fstream>
#include <set>

using namespace std;

namespace csmp {

void VariableManagement_Example::Specifications()
  {
    SetTitle( "Variable files, CSMP binary files and variable sets (interactive)" );
    SetDifficulty( 1 );
    SetCategory( "Software Functionality" );
    AddAuthor( "SKM" );
    AddDescription( "source in: VariableManagement_Example.cpp" );
    AddDescription( "how variables are defined in variable files, saved with a model in CSMP binary files, read selectively, "
                    "added at runtime and exchanged" );
    AddDescription( "how a variable set (a header with compile-time keys INDEX<type,placement>) is written from a variable file "
                    "by the PropertyDatabase, and which checks keep the two consistent" );
    AddRequirement( "Minimum-variables.txt, CSMP-1phase-variables.txt, VariableManagement_Example-variables.txt" );
  }


void VariableManagement_Example::Run()
 {
    constexpr uint32_t total_steps{ 7U };
    const string inputs{ "variables_and_configuration_files/" };
    CreateWorkingDirectoryAndCopyInputFiles( GetExampleFileName( __FILE__ ),
                                             { inputs + "Minimum-variables.txt",
                                               inputs + "CSMP-1phase-variables.txt",
                                               inputs + "VariableManagement_Example-variables.txt" } );

    blank();
    divider();
    explain( "\nSoftware functionality -- Variable management\n\n"
             "Every model carries a database of its variables (PropertyDatabase). It is filled from a\n"
             "variable file, saved with the model in its CSMP binary files, and it hands out the keys\n"
             "(Index, INDEX<type,placement>) with which the variables are read and stored.\n"
             "The results are written to example_outputs/VariableManagement_Example/." );
    divider();
    pause( "  [ Press ENTER to begin ]" );


    // -----------------------------------------------------------------------------------------------------------------
    heading( 1U, total_steps, "Variable files" );
    explain( "A variable file is a tab-separated text file with one variable per line. Its first line names the\n"
             "columns. The first seven are required, in this order:\n\n"
             "   name        e.g. 'fluid pressure' (may contain blanks, not tabs); the key to the variable\n"
             "   notation    short symbol, e.g. PF; in a variable set it becomes the member key_PF\n"
             "   unit        e.g. Pa\n"
             "   type        SCALAR, VECTOR, TENSOR, 'ARRAY <length>', 'FLAGGEDARRAY <length>' (or 1, 2, 3, <length>)\n"
             "   minval, maxval  physically meaningful range (minval < maxval)\n"
             "   placement   NODE, ELEMENT, FACE, ..., ELEMENT_INTEGRATION_POINT, SECTOR_INTEGRATION_POINT, ...\n\n"
             "Optional columns follow the placement and are read if their name appears in the first line:\n"
             "'usage' (input, computed, ...), 'explanation' (the context in which the variable is used) and\n"
             "'reference' (a publication), in this order." );
    keypoint( "Consecutive tabs count as one separator, so that columns can be aligned with tabs.\n"
              "Therefore a cell must never be empty: if a column is present, every line needs a value\n"
              "(write e.g. 'none'). An empty cell would shift all following values one column to the left." );
    explain( "\nThe variable file of step 6, VariableManagement_Example-variables.txt, uses all optional columns:\n" );
    {
        ifstream ifs( "VariableManagement_Example-variables.txt" );
        string line;
        while ( getline( ifs, line ) ) cout <<"    "<< line <<"\n";
    }
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 2U, total_steps, "Building a model and saving it as CSMP binary files" );
    explain( "A 2D mesh patch is built in code (a VSet) and turned into a model whose variables come from\n"
             "Minimum-variables.txt ('node number', 'element number'). The VSet also carries 'element variable',\n"
             "which is not in the variable file. Only variables defined in the database can be read, so the model\n"
             "asks whether to add it: answer y to add it to the database, n to drop it." );
    code( "Model<2U> original_model( topo, vset, \"Minimum-variables.txt\", convert_bdry_elmts_to_faces );\n"
          "original_model.OutputToBinaryFile( \"VariableManagement_Example_model\" );" );
    {
        VSet<2U>      vset;
        ModelTopology topo = create_MeshPatchWithLineElements_VSet( vset );
        const bool    convert_bdry_elmts_to_faces{ true };
        Model<2U>     original_model( topo, vset, "Minimum-variables.txt", convert_bdry_elmts_to_faces );
        original_model.OutputToBinaryFile( "VariableManagement_Example_model" );
    }
    keypoint( "The CSMP binary files of a model contain its variable database. A model read from them\n"
              "needs no variable file." );
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 3U, total_steps, "Reading only a subset of the variables" );
    explain( "Large models carry many variables. Passing a set of names reads only these from the binary files;\n"
             "the database printed below contains 'node number' only." );
    code( "set<string> variable_subset{ \"node number\" };\n"
          "Model<2U> model( string(\"VariableManagement_Example_model\"), variable_subset );" );
    {
        set<string> variable_subset{ "node number" };
        Model<2U> model( string( "VariableManagement_Example_model" ), variable_subset );
        model.Database().FlushToScreen();
    }
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 4U, total_steps, "Adding variables at runtime" );
    explain( "Model::CreateProperty() adds a variable to the database and storage for it to every node, element\n"
             "or integration point of its placement. Without further arguments the type is SCALAR and the\n"
             "placement NODE, so despite its name 'my element variable' is a nodal variable:" );
    code( "model.CreateProperty( \"my element variable\", \"mev\", \"none\" );\n"
          "model.CreateProperty( \"integration-point variable\", \"ipv\", \"none\", SCALAR, ELEMENT_INTEGRATION_POINT );\n\n"
          "// full signature:\n"
          "// CreateProperty( name, notation, unit, VARIABLE_TYPE type = SCALAR, PLACEMENT place = NODE,\n"
          "//                 uint32_t vsize = 1, double vmin = -1e30, double vmax = 1e30, std::string usage = \"???\" );" );
    {
        Model<2U> model( string( "VariableManagement_Example_model" ) );
        model.CreateProperty( "my element variable", "mev", "none" );
        model.CreateProperty( "integration-point variable", "ipv", "none", SCALAR, ELEMENT_INTEGRATION_POINT );
        model.Database().FlushToScreen();
        model.OutputToBinaryFile( "VariableManagement_Example_model1" );
    }
    keypoint( "Keys obtained before a variable was added stay valid: the database updates their offsets\n"
              "(IndexTracker). Variables added at runtime are not in any variable file; save the model, or\n"
              "write the database with PropertyDatabase::WriteVariablesFile(), to keep them." );
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 5U, total_steps, "Exchanging the variable file of an existing model" );
    explain( "A model read from binary files with a different variable file gets the variables of that file.\n"
             "Variables of the binary files that hold values (are not null) are included as well; compare the\n"
             "database below with CSMP-1phase-variables.txt." );
    code( "Model<2U> model( string(\"VariableManagement_Example_model\"), \"CSMP-1phase-variables.txt\" );" );
    {
        Model<2U> model( string( "VariableManagement_Example_model" ), "CSMP-1phase-variables.txt" );
        model.Database().FlushToScreen();
        model.OutputToBinaryFile( "VariableManagement_Example_model2" );
    }
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 6U, total_steps, "Variable sets: compile-time keys written from a variable file" );
    explain( "Code that works with known variables, e.g. a transport scheme, should not look them up by name\n"
             "every time. A variable set is a struct with one key per variable, INDEX<type,placement>, whose\n"
             "type and placement are known at compile time. The PropertyDatabase writes it as a header file:" );
    code( "const PropertyDatabase<2U> db( \"VariableManagement_Example-variables.txt\" );\n"
          "db.WriteVariableSetToHeaderFile( \"VariableManagement_Example_VariableSet.h\",\n"
          "                                 \"VariableManagement_Example_VariableSet\" );" );
    const string header_file{ "VariableManagement_Example_VariableSet.h" };
    {
        const PropertyDatabase<2U> db( "VariableManagement_Example-variables.txt" );
        const bool written = db.WriteVariableSetToHeaderFile( header_file.c_str(), "VariableManagement_Example_VariableSet" );
        output( string( "header written: " ) + ( written ? header_file : "no (see the errors above)" ) );
    }
    explain( "\nThe header (in example_outputs/VariableManagement_Example/):\n" );
    {
        ifstream ifs( header_file );
        string line;
        while ( getline( ifs, line ) ) cout <<"    "<< line <<"\n";
    }
    explain( "\nWhat to notice:\n"
             " - one member key_<notation> per variable, grouped by the 'explanation' column, with name and unit;\n"
             " - the constructor takes the keys from the database of a model by name (StorageKey() throws if a\n"
             "   variable is missing) and checks type, placement and, for arrays, the length against the\n"
             "   variable file the set was written from (kri_param must be an ARRAY of length 4);\n"
             " - the header is deterministic (no date), so that it can be compared with a committed copy." );
    subheading( "Sets that cannot be written" );
    explain( "The generator refuses, and writes nothing, if the set name or a notation is not a valid C++\n"
             "identifier, if two variables share a notation (their members would clash), or if a variable has\n"
             "an undefined type or placement. Here 'previous fluid pressure' reuses the notation PF:" );
    {
        {
            ofstream ofs( "DuplicateNotation-variables.txt" );
            ofs <<"name\tnotation\tunit\ttype\tminval\tmaxval\tplacement\n"
                <<"fluid pressure\tPF\tPa\tSCALAR\t0\t1e9\tNODE\n"
                <<"previous fluid pressure\tPF\tPa\tSCALAR\t0\t1e9\tNODE\n";
        }
        const PropertyDatabase<2U> db( "DuplicateNotation-variables.txt" );
        const bool written = db.WriteVariableSetToHeaderFile( "DuplicateNotation_VariableSet.h", "DuplicateNotation_VariableSet" );
        output( string( "DuplicateNotation_VariableSet.h written: " ) + ( written ? "yes" : "no" ) );
    }
    pause();


    // -----------------------------------------------------------------------------------------------------------------
    heading( 7U, total_steps, "Using a variable set in code" );
    explain( "A class that needs the variables of a set derives from it (or holds it) and constructs it from\n"
             "the database of its model. ExplicitTransport, for instance, does this with the committed set\n"
             "VariableSet_TracerTransfer (non-GIT-files/VariableSet_TracerTransfer.h):" );
    code( "#include \"VariableSet_TracerTransfer.h\"\n\n"
          "template<uint32_t dim>\n"
          "class ExplicitTransport : public variables::VariableSet_TracerTransfer, ... {\n"
          "  public:\n"
          "    ExplicitTransport( Model<dim>& m, ... ) : VariableSet_TracerTransfer( m.Database() ), ... {}\n"
          "    ...\n"
          "    nd->Read( key_C0, sc );   // a SCALAR on the NODE: no lookup by name, no runtime type dispatch\n"
          "};" );
    explain( "The set is compiled into the code, but the model is built at runtime from whatever variable file\n"
             "the user gives it. If that file lacks a variable of the set, or defines it with another type or\n"
             "placement, the constructor throws instead of letting the key address the wrong storage. The model\n"
             "of step 5 (CSMP-1phase-variables.txt) does not have the variables of VariableSet_TracerTransfer:" );
    {
        Model<2U> model( string( "VariableManagement_Example_model2" ) );
        try {
             const variables::VariableSet_TracerTransfer tracer_variables( model.Database() );
             output( "VariableSet_TracerTransfer accepted the database (unexpected)" );
          }
        catch ( const std::exception& e ) {
             output( string( "VariableSet_TracerTransfer rejected the database: " ) + e.what() );
          }
    }
    subheading( "Variables of a set cannot be deleted" );
    explain( "Deleting a variable renumbers the remaining ones, so the keys of a set would afterwards point to\n"
             "another variable or to nothing. Every variable set header therefore registers the names of its\n"
             "variables before main starts, and PropertyDatabase::DeleteProperty() and Model::DeleteProperty()\n"
             "throw instead of deleting one of them in every program that includes the header. This program\n"
             "includes VariableSet_TracerTransfer.h, so 'outflow' is protected while a scratch variable is not:" );
    code( "csmp::VariableSetsContaining( \"outflow\" );   // { \"VariableSet_TracerTransfer\" }\n"
          "db.DeleteProperty( \"outflow\" );               // throws csmp::Exception" );
    {
        PropertyDatabase<2U> db;
        db.AddProperty( "outflow", "out_", "m3", SCALAR, NODE );
        db.AddProperty( "scratch variable", "SV", "none", SCALAR, NODE );
        for ( const string name : { "outflow", "scratch variable" } ) {
             try {
                  db.DeleteProperty( name.c_str() );
                  output( "'" + name + "' deleted" );
               }
             catch ( const Exception& e ) {
                  output( "'" + name + "' not deleted: " + e.what() );
               }
          }
    }
    keypoint( "Variables that a program needs only for a while (scratch variables) must not be members of a\n"
              "variable set that the program includes." );

    subheading( "Keeping committed variable sets consistent" );
    explain( "The variable sets used by the library are committed in non-GIT-files/. Each is written from one\n"
             "variable file in tests/dataset, which is its single source of truth and is also the file the\n"
             "tests build their models from:\n\n"
             "   VariableSet_TracerTransfer.h                       <- VariableSet_TracerTransfer-variables.txt\n"
             "   VariableSet_CO2GeoSequestration.h                  <- CO2-geo-sequestration-variables.txt\n"
             "   VariableSet_TwoPhaseFlow.h                         <- VariableSet_TwoPhaseFlow-variables.txt\n"
             "   VariableSet_CO2GeoSequestrationFullMultiphysics.h  <- ..._CO2GeoSequestrationFullMultiphysics-variables.txt\n"
             "   VariableSet_TracerTransferParametricSpace.h        <- ..._TracerTransferParametricSpace-variables.txt\n\n"
             "To change a set, edit its variable file, never the header. VariableSetHeaders_Test (fundamentals\n"
             "suite) regenerates every set and fails while a header differs from its variable file. It writes the\n"
             "regenerated header to tests_runtime/regenerated_variable_sets/ and prints the command that copies\n"
             "it over the committed one." );
    keypoint( "One definition per variable set: the variable file. The PropertyDatabase reads it, writes the\n"
              "header from it and, through the constructor of the set, checks every model against it." );
    pause( "  [ Press ENTER to finish ]" );

    filesystem::current_path( "../../example_inputs/" );

 } // end Run


} // end csmp
