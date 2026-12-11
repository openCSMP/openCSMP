// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_FLUX_MISMATCH_TEST_H
#define CSMP_FLUX_MISMATCH_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

#include <functional>
#include <string>

namespace csmp {

template<uint32_t> class VSet;

/**
    Flux mismatch of the node-centred finite volumes: the volumetric flows across the facets of a finite volume
    in the interior of the model must add up to zero if the velocity field is divergence free
    (Paluszny, Matthai & Hohmeyer, Geofluids 7, 2007, section 'Finite-volume integration error').

    The mismatch is computed with NodeCenteredFiniteVolumeTransport::Divergence(), and independently in the test
    with the finite-volume interface of Element. It is reported relative to the throughflow of the finite volume,
    i.e. half the sum of the magnitudes of its facet flows (cf. equations 27 and 28 of the paper).

    Two velocity fields on a block of 3 x 3 x 3 regular hexahedra and on five meshes of distorted elements
    (hexahedra; prisms; pyramids; pyramids and hexahedra; prisms and hexahedra):

    1. prescribed, uniform and oblique to the mesh, ( 3, 7, 1 ) / sqrt(59). Expected: the relative mismatch vanishes
       to round-off (1.0e-12). This establishes that the facets of each finite volume form a closed surface, i.e.
       that facet areas and normals of the stencils are consistent across all element types.
    2. computed: Darcy velocity from the finite-element solution of the steady-state pressure equation for a pressure
       difference between two opposite faces of the block, obtained with the EigenSolver (direct solve).
       Expected on the regular mesh, where the pressure gradient is uniform: no mismatch, and the flow through the
       block given by Darcy's law, 3.03975e-3 m3/s. On the distorted meshes the velocity, which is constant per
       element, is not exactly divergence free with respect to the finite volumes: the mismatch must stay below 10%
       of the throughflow of any finite volume, in- and outflow of the model must agree within 1%, and the flow
       must be within 5% of the value for the undistorted block.

    All assertions use the _test() macro. For each mesh it is also asserted that no element has a negative volume,
    i.e. that the node order of all elements follows the numbering convention (pyramid: nodes 0..3 in the base,
    counter-clockwise when seen from the apex, node 4).

    The flow across the model boundary is the sum of the net flows of the finite volumes that are truncated by it;
    on these the mismatch is not evaluated.

    Why there is a mismatch on the distorted meshes in case 2 (it is neither a loss of mass by the finite-element
    method nor by the finite-volume method):
    - The Galerkin finite-element solution of the pressure equation is conservative in its own weak form, and the
      finite-volume method is locally conservative: each facet flow is added to one finite volume and subtracted
      from its neighbour. Case 1 shows that the barycentric tessellation into finite volumes is accurate on all
      meshes, including the distorted hexahedra.
    - The mismatch stems from the velocity field handed to the finite volumes. VelocityAndVolumeFlux stores one
      velocity per element, computed from the pressure gradient at a single point (for linear elements at the
      barycentre). The finite-volume scheme integrates this piecewise-constant field over the facets.
    - On linear simplices (tetrahedra) the pressure gradient is constant per element, so the facet flows of the
      barycentric finite volumes agree with the finite-element solution and the mismatch vanishes.
    - On distorted hexahedra the gradient of the trilinear pressure varies within the element; a single sampled value
      per element is not the flux that the Galerkin solution conserves. The interior finite volumes therefore see a
      small net divergence of the supplied velocity, a source or sink in that field.
    - Because the finite-volume scheme is locally conservative, the computed outflow - inflow of the model is exactly
      the sum of these interior divergences (every interior facet flow enters the sum twice with opposite signs).
    The mismatch thus measures how far the element-wise velocity is from being discretely divergence free on the dual
    mesh, and it grows with the distortion: 3.6% of the throughflow for the hexahedra, which are displaced by up
    to 20% of their size (outflow - inflow 0.5%), 1.2e-5 to 2.2e-5 for the other meshes, which are displaced by up
    to 1.0e-4 (outflow - inflow about 2e-6).

    The node displacements of the distorted meshes come from random-number generators with a fixed seed in
    vsetMakers.cpp, so that the meshes, and with them the results of this test, do not depend on which other code ran
    before it. The values may still differ between standard libraries (std::uniform_int_distribution and
    std::uniform_real_distribution are not specified bit for bit).
*/
class FluxMismatch_Test : public Test
{
  public:
    void run() override final;
    
  private:
    struct Result {
        double  largest_relative_mismatch = 0.;   ///< over the finite volumes in the interior
        double  largest_difference = 0.;          ///< between Divergence() and the test's own surface integral, relative
        double  smallest_throughflow = 0.;
        double  model_inflow = 0.;                ///< across the model boundary
        double  model_outflow = 0.;
        size_t  interior_finite_volumes = 0;
        size_t  inverted_elements = 0;            ///< elements with a volume <= 0
    };
    Result FluxMismatch( const std::string& mesh_name, const std::function<void(VSet<3U>&)>& mesh_maker,
                         bool prescribed_velocity );
    
    constexpr static bool verbose_ = true;
};

} // csmp

#endif
