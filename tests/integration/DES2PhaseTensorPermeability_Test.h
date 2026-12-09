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
    @note Second order in space amplifies differences at rounding level, also with TDS: two identical runs with
    gravity or capillary spreading differ by 1e-6 to 3e-3 in the saturation (Test_Threads() prints this), and the
    difference shrinks with the Courant number (Test_SecondOrderInSpace()). The comparisons with second order
    have tolerances to match.
    Further:
    - Test_SecondOrderInSpace(): with second order in space, the unit tensor against the scalar (displacement;
      segregation with capillary spreading), gravity oblique to the principal axes, and the rotated problem.
    - Test_FlowPropertiesOfTheScheme(): the mobility product and the gravity term that the scheme computes itself
      (DES2PhaseSlightlyCompressibleTransport::ComputeFlowProperties()) against K lambda_t and
      K g ( lambda_w rho_w + lambda_n rho_n ) computed here, for scalar and tensor permeability.
    - Test_Hexahedra(): 3D, a cube of 3 x 3 x 3 hexahedra (y is elevation). Unit tensor against scalar in a
      displacement and in segregation with capillary spreading; a uniform tensor whose principal axes are oblique
      to all mesh axes with a linear pressure on the boundary (velocity and flux balance, also on the skewed
      mesh); gravity oblique to the principal axes; and the rotated problem, in which mesh, tensor and gravity
      are rotated together about an axis that is oblique to all coordinate axes.
    - Test_PrismModel(): 3D, the prism_test model (tetrahedra, prisms, pyramids). A uniform oblique tensor with a
      linear pressure on the boundary: velocity in every element and flux balance of the interior finite volumes;
      the unit tensor against the scalar in a displacement; a displacement through an anisotropic matrix with
      isotropic fractures: flux balance, bounds, and the rate of change in place against the carbonic flux at
      the nodes of fixed saturation.

    - Test_SecondOrderIn3D(): second order in space on the hexahedra (unit tensor against scalar, oblique gravity,
      rotated problem) and on the prism_test model (unit tensor against scalar; anisotropic matrix).
    - Test_Threads(): the rates of change computed by two threads (OpenMP) against one, in 2D and 3D, first and
      second order, TDS and DES. Only meaningful if the test is compiled with OpenMP; it says whether it is.

    Fixtures (tests/dataset): DES2PhaseSlightlyCompressibleTransport_Test-variables.txt; for the prism_test model
    prism_test.dat, prism_test.asc, prism_test-regions.txt, prism_test-configuration.txt and
    DES2PhaseTransportPrismModel_Test-variables.txt.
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
    void Test_SecondOrderInSpace();
    void Test_FlowPropertiesOfTheScheme();
    void Test_Hexahedra();
    void Test_PrismModel();
    void Test_SecondOrderIn3D();
    void Test_Threads();
};

} // end csmp

#endif /* CSMP_DES_2PHASE_TENSOR_PERMEABILITY_TEST_H */
