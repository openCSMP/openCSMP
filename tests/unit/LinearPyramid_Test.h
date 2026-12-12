// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_LINEAR_PYRAMID_TEST_H
#define CSMP_LINEAR_PYRAMID_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
@brief Tests LinearPyramid, the analytically integrated pyramid in global coordinates.

The interpolation functions must be those of IsoparametricLinearPyramid, bilinear on the base as on a face of
LinearCuboid and linear on the triangular faces. The closed-form element matrices are compared with a numerical
integration that is exact for these rational functions, on pyramids with a parallelogram base, an apex that is
not above the centre of the base, and any orientation. Elements that are not such pyramids must be refused.
*/
class LinearPyramid_Test : public Test {
  public:
    explicit LinearPyramid_Test( bool verbose=false ) : verbose_(verbose) {}
    void run() override;

    void  TypeAndTopology();
    void  InterpolationFunctions();   ///< against IsoparametricLinearPyramid; values at nodes; linear fields
    void  TracesOnFaces();            ///< bilinear on the base, linear on the triangular faces
    void  Derivatives();              ///< against central differences; exact for linear fields
    void  ElementMatrices();          ///< closed form against exact numerical integration
    void  RotationInvariance();
    void  Misuse();

  private:
    const bool verbose_;
};

} // end namespace csmp

#endif
