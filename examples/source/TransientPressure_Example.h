// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef TRANSIENTPRESSURE_EXAMPLE_H
#define TRANSIENTPRESSURE_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
   2D transient pressure diffusion, S ∂p/∂t − ∇·(k/μ ∇p) = Q, around a pumping well near a fault zone
   (CSMP native model 'well.1', backward-Euler time stepping, VTK output and well-pressure.txt).
 */
class  TransientPressure_Example : public Example{
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp

#endif // TRANSIENTPRESSURE_EXAMPLE_H
