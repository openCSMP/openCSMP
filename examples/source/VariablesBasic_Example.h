// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef VARIABLESBASIC_EXAMPLE_H
#define VARIABLESBASIC_EXAMPLE_H

#include "Example.h"

namespace csmp {

/// basic operations with the csmp variable types ScalarVariable, VectorVariable and TensorVariable (scaling, ×, −, v·T)
class  VariablesBasic_Example : public Example{
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp



#endif // VARIABLESBASIC_EXAMPLE_H
