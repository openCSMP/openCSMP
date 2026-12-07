// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef TUTORIAL3_EXAMPLE_H
#define TUTORIAL3_EXAMPLE_H

#include "Example.h"

#include "Model.h"
#include "TwoPhaseModel.h"

namespace csmp {

/// incompressible two-phase flow of immiscible fluids (IMPES/IMPIS: FE pressure ∇·(λ_t ∇p) = 0, FV saturation transport) on the native model 'box2d_fault'
class  Tutorial3_Example : public Example
{

public:

    virtual void Run();
    virtual void Specifications();

private:

    /// function computes S_w = 1 − S_o at the nodes and the total mobility λ_t at the elements from the relative permeability curves defined in the chosen relative permeability model
    void computeTotalMobility( Model<2U>& mdl, TwoPhaseModel<2U>& relperm );

};

} // csmp

#endif // TUTORIAL3_EXAMPLE_H
