// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_PDE_INTEGRATOR_BOUNDARY_INTEGRAL_TEST_H
#define CSMP_PDE_INTEGRATOR_BOUNDARY_INTEGRAL_TEST_H

#include "Test.h"

namespace csmp {

/**
    Tests that boundary integrals (Neumann conditions on Boundary objects) are accumulated by Model::Apply() and
    PDE_Integrator::IntegrateOver( model, region ) on the whole model and on a subregion, and that
    PDE_Integrator::IntegrateOver( region ), which cannot accumulate them, refuses integrators that contain them.

    Steady heat conduction with T = 0 on LEFT and the heat flow q into the model on RIGHT has the exact solution
    T = q ( x - x_LEFT ) / k, which linear finite elements reproduce exactly. Model: LeftRight (linear triangles,
    regions M_LEFT and M_RIGHT; the subregion case is solved on M_RIGHT).
*/
class PDE_Integrator_BoundaryIntegral_Test : public Test
{
  public:
    PDE_Integrator_BoundaryIntegral_Test() = default;

    void run() override;
};

} // csmp

#endif // CSMP_PDE_INTEGRATOR_BOUNDARY_INTEGRAL_TEST_H
