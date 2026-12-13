*** Files in this directory ***

SKM's current unit_testing draft protocol, and the variable sets: header files that declare a struct with one
compile-time key csmp::INDEX<type,placement> per variable (see "Variable sets" in doc/doxygen/02_key_concepts.md).

Variable sets are written by PropertyDatabase::WriteVariableSetToHeaderFile() from a variable file, which is the
single source of truth of the set. Do not edit them by hand:

    VariableSet_TracerTransfer.h                        <- tests/dataset/VariableSet_TracerTransfer-variables.txt
    VariableSet_CO2GeoSequestration.h                   <- tests/dataset/CO2-geo-sequestration-variables.txt
    VariableSet_TwoPhaseFlow.h                          <- tests/dataset/VariableSet_TwoPhaseFlow-variables.txt
    VariableSet_CO2GeoSequestrationFullMultiphysics.h   <- tests/dataset/VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt
    VariableSet_TracerTransferParametricSpace.h         <- tests/dataset/VariableSet_TracerTransferParametricSpace-variables.txt

The first two are used by the library (transport schemes, two-phase flow functions, PVTX calculator), the last three
by no code yet.

To change a set, edit its variable file and run the tests. VariableSetHeaders_Test (fundamentals suite) regenerates
every set and fails while a header differs from its variable file; it writes the regenerated header to
<build>/tests_runtime/regenerated_variable_sets/ and prints the command that copies it here. To add a set, put its
variable file in tests/dataset and add a CommittedHeaderMatchesVariableFile() line to that test: the first run writes
the header to copy here.

What a set guarantees:
- The constructor checks that the database of a model has each variable with the type, placement and (arrays)
  length of the variable file, and throws a csmp::Exception otherwise.
- Each header registers the names of its variables before main. PropertyDatabase::DeleteProperty() and
  Model::DeleteProperty() throw instead of deleting a variable of a set that is included in the program, since the
  keys of the set would otherwise be invalidated.

VariableManagement_Example shows the whole workflow.
