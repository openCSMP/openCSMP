// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LEGACY_TRANSPORT_SCHEMES_TEST_H
#define LEGACY_TRANSPORT_SCHEMES_TEST_H

#include "Test.h"

namespace csmp {

/**
    Passive advection of a tracer with the node-centred finite-volume schemes of the legacy transport scheme,
    ExplicitNodeCenteredFiniteVolumeTransport and NodeCenteredFiniteVolumeTransport, on the folded layer of
    hexahedra, pyramids and tetrahedra with a fault and a well, see create_FoldedLayerOfAnalyticElements()
    (isoparametric variant). Steady flow from one end of the layer to the other; the tracer enters with the inflow.

    All schemes solve the same problem, so that the tracer mass in the model after the same time must agree and the
    concentration must stay between its initial and its inflow value (to 0.2 % of the latter):

    - TracerMassAndBounds: explicit first and second order, implicit first order, implicit second order in space
      without and with bijective mapping, implicit second order in space and time without and with bijective
      mapping, for time steps of one Courant increment.
    - OversteppingTheCourantIncrement: the implicit schemes with time steps of three Courant increments
      (not four: whether the last 8 of the 20 increments are taken in one or two steps would depend on round-off).
    - BijectiveMapping: the mapping from the finite-volume to the finite-element space reproduces a constant
      and approximates a linear concentration field; it does not change the node variable.
*/
class LegacyTransportSchemes_Test : public Test {
  public:
    explicit LegacyTransportSchemes_Test( bool verbose = false ) : verbose_( verbose ) {}
    void run() override;

    void TracerMassAndBounds();
    void OversteppingTheCourantIncrement();
    void BijectiveMapping();

  private:
    const bool verbose_;
};

} // end csmp
#endif
