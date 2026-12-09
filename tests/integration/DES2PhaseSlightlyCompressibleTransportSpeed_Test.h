// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_SPEED_TEST_H
#define CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_SPEED_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"
#include <cstddef>
#include <vector>

namespace csmp {

/**
    Benchmark of DES2PhaseSlightlyCompressibleTransport: where does the time of a two-phase displacement go?

    Problem: the carbonic phase displaces the aqueous phase from left to right through a square of 100 m x 100 m
    of n x n quadrilaterals, driven by a fixed pressure difference, without gravity and capillarity. The
    permeability varies from block to block over about three orders of magnitude (log-normal, fixed seed, the same
    pattern for every n), so that the finite volumes change at very different rates. This is the situation for
    which discrete event simulation (DES) is made: few fast finite volumes are updated often, the many slow ones
    rarely. As in DES2PhaseSlightlyCompressibleFlow_Example, each time interval starts with an update of the
    mobilities and a solution of the pressure equation (direct solver).

    The benchmark runs the same displacement with DES and with time-driven (TDS) stepping for each mesh size and
    measures the wall-clock time of the stages separately:
    - set-up: mesh, model, properties,
    - construction of the transport scheme (finite volumes, events),
    - mobility update,
    - pressure solution,
    - transport (AdvectVariable_DES or AdvectVariable_TDS).
    The times are printed as a table. Only the transport columns belong to the scheme; the others are there to
    put them into perspective.

    Assertions (sanity of the runs, not speed): the saturation stays between 0 and the injected value of 0.9,
    the carbonic phase has entered the model, and DES and TDS have the same amount of it in place within 5 %.
    @note The bound of 0.9 holds because the scheme uses facet fluxes that balance over the finite volumes, see
    DES2PhaseSlightlyCompressibleTransport::SetConservativeFacetFluxes(). With one velocity per quadrilateral
    the saturation overshoots in this heterogeneous model.

    To profile the scheme, build with debug information (and -pg for gprof) and run this test alone, e.g. from
    the suite for new and refactored tests; set full_ to true for the larger meshes.

    @note The times depend on the machine and on its load; no assertion is made on them.
*/
class DES2PhaseSlightlyCompressibleTransportSpeed_Test : public Test {
  public:
    void run() override;

    /// runs one mesh size with DES (true) or TDS (false) stepping and prints its times; for profiling
    void RunCase( std::size_t cells_per_side, bool discrete_event_stepping );

    /// cells along each side of the square, for a quick run and for a full benchmark
    static std::vector<std::size_t> MeshSizes( bool full );

    /// true: also the larger meshes (minutes instead of seconds)
    constexpr static bool full_ = false;

    /// number of time intervals, i.e. of pressure updates, and their length in seconds
    constexpr static std::size_t intervals_ = 10;
    constexpr static double      interval_  = 5.0e4;
};

} // end csmp

#endif /* CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_SPEED_TEST_H */
