// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef VARIABLES_EXAMPLE_H
#define VARIABLES_EXAMPLE_H

#include "Example.h"

namespace csmp {

  /// storing and reading csmp variables (scalar, vector, tensor, array) on model, boundaries, split boundaries, nodes, elements and integration points of the native model 'FracBox'
  class  Variables_Example : public Example {
  public:
    virtual void Run();
    virtual void Specifications();
    };

  } // csmp

#endif // VARIABLES_EXAMPLE_H
