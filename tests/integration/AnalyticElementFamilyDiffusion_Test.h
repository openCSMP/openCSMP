// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ANALYTIC_ELEMENT_FAMILY_DIFFUSION_TEST_H
#define ANALYTIC_ELEMENT_FAMILY_DIFFUSION_TEST_H

#include "Test.h"

#include <cstddef>
#include <vector>

namespace csmp {

/**
    Steady-state diffusion on a mesh that mixes all element types of the analytically integrated family (global
    coordinates): cuboids, pyramids, tetrahedra, rectangles, triangles and line elements, see
    create_FoldedLayerOfAnalyticElements().

    - MeshOfAllAnalyticElementTypes: the model contains all six types, the elements are valid and their volumes
      add up to that of the folded layer.
    - PatchTest: with an anisotropic conductivity tensor and a linear pressure prescribed on the hull, the solution
      must be this linear function at every interior node, to round-off. This only holds if the element matrices
      are exact and the elements are conforming across the cuboid - pyramid - tetrahedron transition.
    - FlowAlongLayer: pressure drop between the two ends of the layer with a conductive fault and well; the solution
      is compared with that on the same mesh made of the isoparametric (numerically integrated) elements.
*/
class AnalyticElementFamilyDiffusion_Test : public Test {
  public:
    explicit AnalyticElementFamilyDiffusion_Test( bool verbose = false ) : verbose_( verbose ) {}
    void run() override;

    void MeshOfAllAnalyticElementTypes();
    void PatchTest();
    void FlowAlongLayer();

  private:
    /// solves the flow along the layer and returns the pressure at the nodes, ordered by node number
    std::vector<double> SolveFlowAlongLayer( bool isoparametric, bool closed_form_operator, bool output );

    const bool verbose_;
};

} // end csmp
#endif
