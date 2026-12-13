// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef TRANSPORT_FRONT_SHARPENING_TEST_H
#define TRANSPORT_FRONT_SHARPENING_TEST_H

#include "Test.h"

namespace csmp {

/**
    Sharpness of a tracer front computed with the node-centred finite-volume schemes of the legacy transport scheme
    on a mesh of triangles with variable element size, and the fluxes through boundary finite volumes.

    Model: Square40x10GradientGrid, 40 m x 10 m, 10244 linear triangles, about 0.21 m wide in the upper and 0.83 m
    in the lower half. Uniform flow in the x direction, tracer concentration 1 prescribed at the inlet. The front is
    advected over 10 m with time steps of one Courant increment (of the smallest element).

    - FrontOnGradedTriangles: position of the front (concentration 0.5) and its width (between the concentrations
      0.9 and 0.1) in the finely and in the coarsely meshed half, for the implicit first-order scheme, the implicit
      scheme of second order in space, the one of second order in space and time without and with bijective mapping,
      and the explicit second-order scheme. The second-order schemes must be sharper than the first-order one, the
      front must be where it belongs irrespective of the element size, and the concentration must stay in [0,1],
      for the method of second order in time also with time steps of four Courant increments.
    - BoundaryFluxWithLineElements: the same mesh with its boundary line elements as cells of the transport region.
      NodeCenteredFiniteVolumeTransport::FluxThroughBoundaryFiniteVolume() must account for the flux in these
      elements as the accumulation of the stencils does, otherwise the boundaries along the flow are starved of
      tracer by the explicit schemes.
    - BoundaryFluxOfSubRegion: transport region that is part of a model (the cuboids of the folded layer, see
      create_FoldedLayerOfAnalyticElements()). Nodes on the perimeter of the region have parent elements outside
      of it, which have no stencil data in the region and must not be counted.
*/
class TransportFrontSharpening_Test : public Test {
  public:
    explicit TransportFrontSharpening_Test( bool verbose = false ) : verbose_( verbose ) {}
    void run() override;

    void FrontOnGradedTriangles();
    void BoundaryFluxWithLineElements();
    void BoundaryFluxOfSubRegion();

  private:
    const bool verbose_;
};

} // end csmp
#endif
