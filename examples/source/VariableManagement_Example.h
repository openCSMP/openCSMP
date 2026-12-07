// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  VariableManagement_Example.h
//  Open CSMP++
//
//  Created by Stephan Matthai on 27/9/2022.
//

#include "Example.h"

namespace csmp {

/**
    Shows how to selectively load variables from CSMP binary files and store
    them back again (Minimum-variables.txt, CSMP-1phase-variables.txt; output: VariableManagement_Example_model,
    ..._model1, ..._model2 and the header file VariableManagement_Example_variable_set).
*/
class VariableManagement_Example : public Example {
  public:
    virtual void Run();
    virtual void Specifications();
};

} // csmp
