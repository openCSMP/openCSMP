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
    Variable files, CSMP binary files and variable sets: how variables are defined in variable files (with optional
    usage, explanation and reference columns), saved with a model, read selectively, added at runtime and exchanged,
    and how the PropertyDatabase writes a variable set (compile-time keys INDEX<type,placement>) from a variable file
    and keeps the two consistent. Inputs: Minimum-variables.txt, CSMP-1phase-variables.txt,
    VariableManagement_Example-variables.txt.
*/
class VariableManagement_Example : public Example {
  public:
    virtual void Run();
    virtual void Specifications();
};

} // csmp
