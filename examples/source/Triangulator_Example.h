// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_TRIANGULATOR_EXAMPLE_H
#define CSMP_TRIANGULATOR_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
   Use Triangulator to make a 2D linear triangle mesh from a 256-color-coded image text file (e.g. granite_model1)
   and perform a steady-state fluid pressure computation, −∇·(k/μ ∇p) = Q, on it.
*/
class  Triangulator_Example : public Example {
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp

#endif // CSMP_TRIANGULATOR_EXAMPLE_H
