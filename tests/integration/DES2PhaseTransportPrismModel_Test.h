// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_TRANSPORT_PRISM_MODEL_TEST_H
#define CSMP_DES_2PHASE_TRANSPORT_PRISM_MODEL_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"
#include <cstddef>

namespace csmp {

/**
    Accuracy and performance of DES2PhaseSlightlyCompressibleTransport in a 3D model with mixed element types.

    <b>Model:</b> 'prism_test', a box of 10 m x 10 m x 7 m with three intersecting volumetric fractures:
    10,831 nodes, 50,417 tetrahedra, 767 pyramids and 2,637 prisms, the prisms and pyramids (some with large
    aspect ratios) making up the fractures. 'prism_test-configuration.txt' gives the fractures (region
    FRAC_VOLUMES) a permeability of 1e-10 m2 and a porosity of 1, the matrix 1e-12 m2 and 0.25, and fixes the
    fluid pressure at 2 MPa on LEFT and 1.5 MPa on RIGHT.

    <b>Problem:</b> the carbonic phase (0.5 mPa s) enters across LEFT at a saturation of 0.9 and displaces the
    aqueous phase (1 mPa s); no gravity, no capillary spreading, no residual saturations, Brooks-Corey parameter 3.
    The nodes on RIGHT are free, so that the carbonic phase can leave the model there. Each time interval of
    interval_ seconds starts with an update of the mobilities and a finite-element solution of the pressure
    equation (direct solver), followed by the transport over the interval with discrete event stepping (DES).
    The run ends at breakthrough: when the saturation of the carbonic phase at a node on RIGHT exceeds
    breakthrough_saturation_. This takes about 0.5 pore volumes of injection, by which time the flow through the
    fractures and their exchange with the matrix determine the result.

    <b>Accuracy</b>
    - Test_FluxBalance(): the total volume fluxes that the scheme uses must balance over every interior finite
      volume. With one velocity per element they balance in the tetrahedra only; at the prisms and pyramids the
      imbalance is several percent of the throughflow. With the conservative facet fluxes
      (DES2PhaseSlightlyCompressibleTransport::SetConservativeFacetFluxes(), the default) they balance everywhere.
      Both statements are asserted, so the test also shows that it can tell the difference.
    - Test_DisplacementUntilBreakthrough():
      - the saturation stays between 0 and the injected value at all nodes and at all times (no overshoot);
      - volume balance: until the carbonic phase reaches RIGHT, the volume of carbonic phase in the finite volumes
        of the free nodes equals the volume that entered across LEFT within 1 %. The inflow is computed
        independently, from the facet fluxes of the inlet nodes and the fractional flow upstream of each facet.
        The volume in place is taken at the model time, see
        DES2PhaseSlightlyCompressibleTransport::SynchronizedSaturation(): with DES every finite volume has its own
        time and the stored saturations lag behind (both sums are printed). The remaining difference of about
        0.12 % is the error of the injected volume, not of the scheme: the inflow is evaluated at the end of each
        interval, and on the facets where fluid flows from a free node towards an inlet node it follows the
        saturation of the free node, which rises during the interval;
      - conservation, sharply: at the end of every interval the rate at which the scheme is changing the volume in
        place (sum of rate of change times pore volume over the free nodes) equals the independently computed
        inflow of carbonic phase to rounding error. This holds because both finite volumes of a facet use the same
        flux, see DES2PhaseSlightlyCompressibleTransport::StoreOrRecallCarbonicFlux();
      - breakthrough occurs, at a number of injected pore volumes within a window around the observed 0.45.
    - Test_DESagainstTDS(): over the first tds_comparison_time_ seconds, DES and time-driven stepping (TDS) leave
      the same volume of carbonic phase in place within 2 %, and the volume balance of TDS, which updates all
      finite volumes together, is exact but for rounding.

    - Test_SecondOrderInSpace(): second order in space with DES over the first second_order_intervals_ intervals:
      saturation bounds and volume balance as above.

    <b>Performance</b>
    - Test_DisplacementUntilBreakthrough() prints the wall-clock time of each stage (set-up, construction of the
      scheme, mobility updates, pressure solutions, transport) and the transport time per node and interval.
    - Test_DESagainstTDS() prints the transport times of DES and TDS for the same stretch of model time. In this
      model the pore volumes and velocities of the finite volumes differ by orders of magnitude, which is what DES
      is made for. It is asserted that DES is the faster of the two; the measured ratio is printed.

    @note The run to breakthrough takes a few minutes in an optimised build and much longer in a debug build.
    Wall-clock times depend on the machine and its load; apart from 'DES faster than TDS' nothing is asserted on them.

    Fixtures (tests/dataset): prism_test.dat, prism_test.asc, prism_test-regions.txt,
    prism_test-configuration.txt, DES2PhaseTransportPrismModel_Test-variables.txt.
*/
class DES2PhaseTransportPrismModel_Test : public Test {
  public:
    void run() override;

    void Test_FluxBalance();
    void Test_DisplacementUntilBreakthrough();
    void Test_DESagainstTDS();
    void Test_SecondOrderInSpace();

    /// length of a time interval, i.e. the time between pressure updates, in seconds
    constexpr static double       interval_ = 2000.;
    /// the run is abandoned (and the test fails) if there is no breakthrough after this many intervals
    constexpr static std::size_t  max_intervals_ = 30;
    /// saturation of the carbonic phase at a node on RIGHT that counts as breakthrough
    constexpr static double       breakthrough_saturation_ = 0.1;
    /// model time over which DES and TDS are compared, in seconds
    constexpr static double       tds_comparison_time_ = 200.;
    /// number of intervals of the run with second order in space
    constexpr static std::size_t  second_order_intervals_ = 3;
};

} // end csmp

#endif /* CSMP_DES_2PHASE_TRANSPORT_PRISM_MODEL_TEST_H */
