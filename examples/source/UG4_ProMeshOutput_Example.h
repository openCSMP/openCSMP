// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_UG4_PROMESH_OUTPUT_EXAMPLE_H
#define CSMP_UG4_PROMESH_OUTPUT_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
   Reads a 'Triangle' mesh (e.g. blunt30deg.1), configures the Model from file and exports it to UG4's ProMesh (.ugx),
   VTU and CSMP native binary format.
 */
class  UG4_ProMeshOutput_Example : public Example {
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp

#endif // CSMP_UG4_PROMESH_OUTPUT_EXAMPLE_H
