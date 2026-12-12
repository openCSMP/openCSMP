// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_INTEGRAL_DNT_K_DN_TEST_H
#define CSMP_INTEGRAL_DNT_K_DN_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"

namespace csmp {

/**
@brief Tests FiniteElement::Integral_dNT_K_dN(), the element matrix of dN^T K dN for a constant tensor K.

The closed-form integrals of LinearCuboid and LinearRectangle are compared with a numerical integration over the
integration points of the isoparametric hexahedron and quadrilateral on the same geometry, for elements of any
size and orientation and for full tensors. Elements that are not cuboids or rectangles must be refused by the two
classes. The method itself must refuse elements that use local coordinates. The other closed-form methods of LinearCuboid and
LinearRectangle are tested on rotated elements as well.
*/
class Integral_dNT_K_dN_Test : public Test {
  public:
    explicit Integral_dNT_K_dN_Test( bool verbose=false ) : verbose_(verbose) {}
    void run() override;

    void  CuboidAgainstHexahedron();     ///< aligned and rotated cuboids, diagonal and full tensors
    void  CuboidRotationInvariance();    ///< rotating element and tensor together leaves the matrix unchanged
    void  CuboidMisuse();                ///< sheared, tapered, degenerate and inverted elements are refused
    void  CuboidOtherIntegrals();        ///< N, dN, IntegralNN and IntegraldNdN on a rotated cuboid
    void  LocalCoordinateElementsAreRefused(); ///< isoparametric elements are not served by this method
    void  RectangleAgainstQuadrilateral(); ///< in 2D and in a plane in 3D
    void  RectangleMisuse();
    void  RectangleMassMatrix();           ///< entries of the integral of N^T N are positive and add up to the area
    void  RectangleOtherIntegrals();       ///< N, dN, IntegralNN and IntegraldNdN on a rotated rectangle in 2D and 3D
    void  ElementsWithoutIntegral();     ///< elements with neither a closed form nor integration points throw

  private:
    const bool verbose_;
};

} // end namespace csmp

#endif
