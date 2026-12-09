// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_TENSOR_PERMEABILITY_TEST_H
#define CSMP_DES_2PHASE_TENSOR_PERMEABILITY_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
    Anisotropic (tensor) permeability in DES2PhaseSlightlyCompressibleTransport, i.e. the scheme constructed with
    tensor_k = true, which reads 'tensor permeability' and 'tensor total mobility permeability product'.

    <b>Model:</b> a square of 100 m with n x n quadrilaterals, rectangular or skewed; Brooks-Corey flow functions,
    no gravity. The pressure is the Galerkin finite-element solution with the tensor as conductance.

    - Test_IsotropicTensorEqualsScalar(): a tensor k times the unit tensor must give what the scalar k gives, in a
      heterogeneous displacement with and without capillary spreading, with DES and TDS. This compares every tensor
      branch of the scheme with its tested scalar counterpart.
    - Test_UniformRotatedTensor(): a uniform tensor whose principal axes are rotated by 30 degrees against the
      mesh, and a pressure that is linear in x on the whole boundary. The pressure is then linear everywhere and
      the total velocity is - lambda_t K grad p in every element, with a component along y that only the
      off-diagonal terms of the tensor produce. The fluxes balance over the interior finite volumes.
    - Test_MirrorSymmetry(): displacement from x = 0 to x = L through a uniform tensor rotated by +30 and by -30
      degrees. The two solutions must be mirror images of each other about y = L/2. For +30 degrees the flow
      has a component towards larger y, and, the top and bottom sides being closed, most of the fluid enters near
      the bottom of the inlet.
    - Test_HeterogeneousAnisotropicDisplacement(): principal permeabilities and their directions vary from block
      to block, on the rectangular and on the skewed mesh. The fluid fluxes balance over the interior finite
      volumes with the conservative facet fluxes (and do not without them); the saturation stays within its
      bounds; the rate at which the scheme changes the volume of carbonic phase in place equals the flux of
      carbonic phase across the facets next to the nodes of fixed saturation; DES and TDS agree. With capillary
      spreading the bounds and the agreement of DES and TDS are checked.

    Gravity (a closed box of 10 m with 20 x 20 quadrilaterals in which the phases segregate; the pressure is the
    finite-element solution with the gravity term K g ( lambda_w rho_w + lambda_n rho_n ) on the right-hand side):
    - Test_GravityAlongPrincipalAxis(): the unit tensor against the scalar; a horizontal permeability of ten times
      the vertical one against the scalar problem with the vertical permeability, with and without capillary
      spreading.
    - Test_ObliqueGravity(): gravity at 30 degrees from the principal axes of a tensor that lets fluid move along
      one mesh axis only; the buoyancy flux K g then is the component of gravity along that axis times the
      permeability, and the result must be that of the corresponding scalar problem. This is the test of the
      direction of the buoyancy flux.
    - Test_RotatedProblem(): a patch of high saturation, a tensor at 30 degrees from the sides of the box, gravity
      and capillary spreading, computed twice: as it is, and with mesh, tensor and gravity rotated together by 25
      degrees. The saturations must be the same node by node. This is the test of the off-diagonal terms in the
      gravity and capillary fluxes.

    @note With DES the tolerances of the comparisons are wider than with TDS: differences at rounding level change
    the order of the events and grow to 1e-4 ... 1e-3 in the saturation.
    @attention Not covered: tensor permeability in 3D, second order in space with a tensor, and the gravity term
    that the scheme computes itself (ComputeFlowPropertiesAtBaryCenter(), used by its own pressure solves); the
    tests provide the gravity term.

    Fixture (tests/dataset): DES2PhaseSlightlyCompressibleTransport_Test-variables.txt.
    @date December 2026
*/
class DES2PhaseTensorPermeability_Test : public Test {
  public:
    void run() override;

    void Test_IsotropicTensorEqualsScalar();
    void Test_UniformRotatedTensor();
    void Test_MirrorSymmetry();
    void Test_HeterogeneousAnisotropicDisplacement();
    void Test_GravityAlongPrincipalAxis();
    void Test_ObliqueGravity();
    void Test_RotatedProblem();
};

} // end csmp

#endif /* CSMP_DES_2PHASE_TENSOR_PERMEABILITY_TEST_H */
