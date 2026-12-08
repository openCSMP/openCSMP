// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_PARALLEL_PLATE_FRACTURE_EXAMPLE_H
#define CSMP_PARALLEL_PLATE_FRACTURE_EXAMPLE_H

#include "Example.h"

namespace csmp {

/// Darcy flow through a fracture network in a porous rock, fracture permeability from the parallel-plate law k = a²/12
class  ParallelPlateFracture_Example : public Example {
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp

#endif // CSMP_PARALLEL_PLATE_FRACTURE_EXAMPLE_H
