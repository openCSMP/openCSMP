// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_TEST_H
#define CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
    Tests of KurganovSinglePhase_Transport, the central-upwind scheme of Kurganov, Noelle & Petrova (2001) for the
    advective transport of a scalar (tracer, heat) in single-phase flow.

    1. One-dimensional model of unit length with uniform porosity and velocity, about 100 cells; reconstructions
       MINMOD (second order) and PIECEWISE_QUADRATIC (third order, Kurganov & Petrova, 2001). The scheme
       - conserves the tracer and treats in- and outflow boundaries correctly,
       - with the first- and second-order reconstructions is total-variation diminishing (TVD) and keeps the solution
         within its initial bounds; with the third-order reconstruction over- and undershoots stay small,
       - converges at the expected rates for smooth profiles,
       - preserves a linear profile, and the gradient in the interior of a ramp,
       - resolves a front much more sharply than first-order upwinding.
       Reference solutions are exact: the initial profile displaced by ( velocity / porosity ) * time; initial values
       and reference solutions are averages over the finite volumes.

    2. Progressively more demanding cases:
       - LIMITED_LEAST_SQUARES, the reconstruction for any dimension, on the line,
       - heat: storage and flux coefficients, another transported variable, retarded front,
       - sources of the transported quantity as node and element variables that change with time, without flow,
       - injection and withdrawal of fluid, given as node or element variables together with the value of the
         injected fluid, in a velocity field with a source or a sink,
       - flow that changes its rate and direction between transport steps,
       - flow that is not divergence-free (expanding fluid, storage), compared with the solution along characteristics,
       - porosity that varies from element to element (finite volumes that straddle a material interface),
       - 2D, quadrilaterals: flow along a mesh axis (must reproduce the line model), oblique to the mesh (order of
         accuracy, bounds, sharpness of the edge of a disc), rigid-body rotation, distorted mesh, radial injection from a well,
       - 3D: hexahedra and tetrahedra (capacities, flows, bounds, balances, uniform value in oblique flow).

    Output for inspection: see verbose_. The cases with VTU output are
    1D_step-<reconstruction>, 1D_two_porosities, 2D_diagonal_pulse-*, 2D_diagonal_disc-*, 2D_rotation-*,
    2D_distorted_mesh-*, 2D_layers, 2D_radial_injection, 3D_hexahedra-*.
*/
class KurganovSinglePhase_Transport_Test : public Test {
  public:
    void run() override;

    /// true: the measured quantities on which the thresholds are based are printed, the transport scheme reports its
    /// time stepping, and results are written to 'KurganovSinglePhase_Transport_Test-<case>_Model_(REGION)_<stage>.vtu' in the
    /// working directory (stage 0 = initial state), for inspection with ParaView
    constexpr static bool verbose_ = true;

  private:
    void Test_Minmod();
    void Test_Settings();
    void Test_Initialisation();
    void Test_NoFlow();
    void Test_UniformConcentrationIsPreserved();
    void Test_TracerBalance();
    void Test_ReversedFlow();
    void Test_TotalVariationDiminishing();
    void Test_ThirdOrderAtDiscontinuity();
    void Test_OrderOfAccuracy();
    void Test_GradientPreservation();

    void Test_LeastSquaresReconstruction();
    void Test_HeatTransport();
    void Test_SourcesWithoutFlow();
    void Test_InjectionAndWithdrawal();
    void Test_ReversingFlow();
    void Test_ExpandingFluid();
    void Test_HeterogeneousPorosity();
    void Test_2D_Settings();
    void Test_2D_FlowAlongAxis();
    void Test_2D_DiagonalFlow();
    void Test_2D_SharpFront();
    void Test_2D_Rotation();
    void Test_2D_DistortedMesh();
    void Test_2D_RadialInjection();
    void Test_3D_Hexahedra();
    void Test_3D_Tetrahedra();
};

} // end csmp

#endif /* CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_TEST_H */
