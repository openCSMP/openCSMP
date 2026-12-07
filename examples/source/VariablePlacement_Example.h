// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef VARIABLEPLACEMENT_EXAMPLE_H
#define VARIABLEPLACEMENT_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
   Creates the variables 'property element' (ELEMENT) and 'property node' (NODE) on the fly with PropertyHandle on the
   ANSYS model 'fracs4' and stores values in them with policy-based, templatized function objects.
   @note this example is currently not registered in ExamplesMain.cpp
 */
class  VariablePlacement_Example : public Example{
public:
  virtual void Run();
  virtual void Specifications();
};

} // csmp


#endif // VARIABLEPLACEMENT_EXAMPLE_H
