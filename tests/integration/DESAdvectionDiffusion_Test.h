// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_ADVECTION_DIFFUSION_TEST_H
#define CSMP_DES_ADVECTION_DIFFUSION_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
    Tests of DESAdvectionDiffusion, the transport of a solute with discrete event stepping (DES) or time-driven
    stepping (TDS).

    - Test_Column(): a line of 100 m with 100 elements and a uniform velocity; fluid with concentration 1 enters
      at x = 0.
        - mass balance: the mass in place equals velocity times time, with DES (in several calls, and with the
          concentrations taken at the model time, see DESAdvectionDiffusion::SynchronizedConcentration()) and with
          TDS, to rounding error. With DES this holds because the finite volumes on both sides of a facet use the
          same solute flux;
        - the profiles of DES and TDS agree (in 1D the synchronisation fraction makes no difference to this);
        - DESAdvectionDiffusion::FlowChanged(): after the velocity has been doubled, the mass grows twice as fast;
        - TDS can follow DES in the same object.
    - Test_PrismModel(): the 3D model prism_test (tetrahedra, pyramids and prisms with large aspect ratios; three
      intersecting fracture volumes of 100 times the matrix permeability), with the steady-state pressure of the
      Galerkin finite-element method and the velocity that follows from it.
        - flux balance: with DESAdvectionDiffusion::UseConservativeFacetFluxes() the fluid fluxes balance over all
          interior finite volumes to rounding error. Without it they do not at the nodes of prisms and pyramids;
        - mass conservation in a closed system: a slug of solute in the interior is advected, with fixed
          concentrations nowhere. Until solute reaches the boundary its mass must not change. With the
          conservative facet fluxes it does not, with DES and TDS (rounding error); with the fluxes from the
          velocity of the elements it changes, because the scheme removes the imbalance of the fluid fluxes at
          the concentration of the node;
        - DES and TDS give the same distribution within a tolerance, more closely with the default
          synchronisation fraction of 0.3 than with 1, the behaviour before the fraction existed
          (DESAdvectionDiffusion::SetSynchronizationFraction()), and DES is faster (printed);
        - injection across LEFT: the concentration stays between 0 and 1, and the rate at which the scheme changes
          the mass in place equals the solute fluxes across the facets between the inlet nodes and the others.

    Fixtures (tests/dataset): prism_test.dat, prism_test.asc, prism_test-regions.txt, prism_test-configuration.txt,
    DES2PhaseTransportPrismModel_Test-variables.txt.

    @note The OpenMP variants of the scheme are not tested.
    @date December 2026
*/
class DESAdvectionDiffusion_Test : public Test
{
  public:
    void run() override;

  private:
    void Test_Column();
    void Test_PrismModel();
};

} // end csmp

#endif /* CSMP_DES_ADVECTION_DIFFUSION_TEST_H */
