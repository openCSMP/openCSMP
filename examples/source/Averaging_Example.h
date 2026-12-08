// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef AVERAGING_EXAMPLE_H
#define AVERAGING_EXAMPLE_H

#include "Example.h"

namespace csmp {

/** Element-to-node extrapolation of a cell property using different weightings; see ErrorMetric_Example for a practical application.

    The element property "fluid volume source" (first set to 1, then randomly perturbed) is extrapolated to the nodes of
    region "Model" of the 2D model 'LeftRight' (default) by Region::ExtrapolateCellToNodeProperty():
    - inverse-distance weighting (by_distance = true):  vₙ = Σₑ (vₑ/dₑₙ) / Σₑ (1/dₑₙ), dₑₙ = distance barycentre → node
    - volume weighting (by_distance = false):           vₙ = Σₑ (vₑ Vₑ) / Σₑ Vₑ
    The results are written as VTU files. The variable "nodal fluid volume source count" is created and written out,
    but no count-weighted extrapolation is computed, so it stays 0.
*/
class Averaging_Example : public Example {
  public:
    virtual void Run();
    virtual void Specifications();
};

} // csmp


#endif // AVERAGING_EXAMPLE_H
