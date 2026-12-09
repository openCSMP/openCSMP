// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_TEST_H
#define CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
    Tests of DES2PhaseSlightlyCompressibleTransport, the transport scheme for immiscible two-phase flow with
    discrete-event (DES, asynchronous) and time-driven (TDS, global time step) time stepping.

    Reference problem: displacement of the aqueous phase by the carbonic phase along a line of 100 m, driven by
    a fixed pressure difference, without gravity and capillarity (Buckley-Leverett problem). The carbonic phase is
    injected at a saturation of 0.9 into a model that contains none. As in the example programs, each time interval
    starts with an update of the mobilities and a solution of the pressure equation (here with a direct solver).

    The reference solution follows from the fractional-flow function f of the flow functions that the scheme
    itself uses, FlowFunctionsModule1: shock saturation S_f from the Welge tangent, f(S_f)/S_f = max; position of
    a saturation S > S_f: x(S) = Q f'(S) / porosity, Q being the volume injected per unit cross-section.
    Q is obtained from the flow rates at the beginning of the time intervals, which limits the precision of the
    comparison to about 1%.

    Established for first order in space, DES and TDS:
    - the saturation stays within its initial bounds and the profile is monotonic,
    - the carbonic phase in place equals what was injected,
    - shock position and the rarefaction behind it agree with the Buckley-Leverett solution,
    - the error decreases with mesh refinement,
    - DES and TDS give the same result, and so do long and short time intervals between pressure updates,
    - 2D (quadrilaterals): flow along a mesh axis reproduces the 1D result and does not vary across the flow,
    - without a pressure difference nothing moves.

    Multithreading (OpenMP): the result does not depend on the number of threads.

    The profiles of DES runs are taken at the model time, see
    DES2PhaseSlightlyCompressibleTransport::SynchronizedSaturation().

    Second order in space, DES and TDS: bounds, monotonicity and balance as for first order; the shock position
    and the whole profile are closer to the Buckley-Leverett solution than with first order; DES and TDS agree;
    the 2D model reproduces the 1D result; switching after construction equals the constructor argument.
*/
class DES2PhaseSlightlyCompressibleTransport_Test : public Test {
  public:
    void run() override;

    /// true: the measured quantities on which the thresholds are based are printed
    constexpr static bool verbose_ = true;

  private:
    void Test_BuckleyLeverett();
    void Test_MeshRefinement();
    void Test_PressureUpdateInterval();
    void Test_NoFlow();
    void Test_2D();
    void Test_SecondOrderInSpace();
    void Test_Multithreading();
};

} // end csmp

#endif /* CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_TEST_H */
