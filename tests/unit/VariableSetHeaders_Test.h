// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef VARIABLE_SET_HEADERS_TEST_H
#define VARIABLE_SET_HEADERS_TEST_H

#include "Test.h"

#include <string>

namespace csmp {

/**
    @brief Drift test of the variable sets: the committed headers non-GIT-files/VariableSet_*.h must be exactly what
           PropertyDatabase::WriteVariableSetToHeaderFile() generates from their variable files in tests/dataset.

    The variable file is the single source of truth of a variable set. If a header differs, the regenerated header is
    written to 'regenerated_variable_sets/' in the test working directory and the command that copies it over the
    committed one is printed. The test also checks that the generator refuses sets it cannot generate correctly, and
    that the constructor of a committed set accepts the database of its own variable file, and that
    PropertyDatabase::DeleteProperty() refuses to delete a variable of a set that is included in the program.
*/
class VariableSetHeaders_Test : public Test {
  public:
    void run() override;

  private:
    void CommittedHeaderMatchesVariableFile( const std::string& variable_file, const std::string& set_name,
                                             const std::string& header_file );
    void SetConstructorsAcceptTheirVariableFiles();
    void GeneratorRefusesInvalidSets();
    void DeleteRefusesVariablesOfIncludedSets();
};

} // csmp

#endif // VARIABLE_SET_HEADERS_TEST_H
