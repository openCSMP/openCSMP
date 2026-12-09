// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_GRAVITY_CAPILLARITY_TEST_H
#define CSMP_DES_2PHASE_GRAVITY_CAPILLARITY_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
    Gravity and capillarity in DES2PhaseSlightlyCompressibleTransport: a vertical column in which a light carbonic
    phase (gas) and water move under buoyancy, pressure-driven flow and capillary spreading.

    <b>Model:</b> a line of 10 m with 100 elements. In a 1D model the scheme takes gravity to act in the negative
    x direction, so x is height. Permeability 1e-12 m2, porosity 0.25, densities 200 and 1000 kg/m3, viscosities
    0.1 and 1 mPa s, Brooks-Corey flow functions without residual saturations.

    The total flux q is the same in all elements of a line. The test therefore does not solve a pressure equation
    but sets the nodal pressures such that the total velocity of every element is q, with the 'gravity term' and
    the 'total mobility permeability product' computed as the transport scheme expects them:
    gravity term = - g k ( lambda_w rho_w + lambda_n rho_n ),  p(i+1) = p(i) + ( gravity term - q ) h / mobility.

    <b>Reference:</b> an independent solver in the test, written from the fractional-flow form of the two phase
    velocities,  v_n = f_n q + lambda_n lambda_w / lambda_t * k ( (rho_w - rho_n) g - d pc / dx ),
    with the mobility of each phase taken upstream of its own velocity, on a mesh four times finer and with
    time steps twenty times smaller than its stability limit requires.

    <b>Cases,</b> each with discrete event (DES) and time-driven (TDS) stepping, first and second order in space:
    - Test_Segregation(): closed column, uniform initial saturation, no total flow: gas rises, water sinks.
      The time increment cannot come from the outflow of total volume here, which is zero.
    - Test_BuoyantFlow(): gas injected at the bottom into a water-filled column with a total flux upwards, so
      that buoyancy and pressure-driven flow add; compared with the same run without gravity, the front must
      be faster.
    - Test_CapillarySpreading(): no flow and no gravity, a step in saturation spreads by capillarity.
    Asserted in each case: the saturation stays within its bounds, the volume of the carbonic phase is conserved
    (closed column) or equals what was injected, and the profile agrees with the reference solution.

    The capillary case also checks the scheme against a suspicion: it takes the upstream direction of the aqueous
    phase from a velocity in which the capillary term has the same sign as for the carbonic phase. The reference
    takes each phase upstream of its own velocity; the two agree within the tolerance in this case.

    @note DES is constructed with gravity here and therefore uses a synchronisation fraction of 0.03, see
    DES2PhaseTransport::SetSynchronizationFraction(). With 0.3 the first-order segregation case misses its
    tolerance (mean deviation 0.04, saturations up to 0.97); the volume is conserved with any fraction.
    @note What the cases guard is mainly the time increment: it must follow whichever of the processes is the
    fastest, and their sum where they act together, see DES2PhaseSlightlyCompressibleTransport::SaturationWaveRate().
*/
class DES2PhaseGravityCapillarity_Test : public Test {
  public:
    void run() override;

    void Test_Segregation();
    void Test_BuoyantFlow();
    void Test_CapillarySpreading();

    /// print results and intermediate values
    constexpr static bool verbose_ = true;
};

} // end csmp

#endif /* CSMP_DES_2PHASE_GRAVITY_CAPILLARITY_TEST_H */
