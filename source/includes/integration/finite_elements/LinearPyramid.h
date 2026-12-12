// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_PYRAMID_H
#define LINEAR_PYRAMID_H

#include "FiniteElement.h"

namespace csmp {

/**
    @class LinearPyramid
    @brief Linear pyramid with 5 nodes that works in global coordinates and is integrated in closed form.

    @author SKM
    @date 2026

    The element belongs to the analytically integrated family (LinearTetrahedron, LinearCuboid, ...). It is the
    transition element between cuboids and tetrahedra: on its quadrilateral base the interpolation is bilinear, as
    on the face of a LinearCuboid, and on its four triangular faces it is linear, as on the face of a
    LinearTetrahedron.

    Nodes 0 to 3 are the corners of the base, numbered so that their normal by the right-hand rule points to the
    apex, node 4. Faces, segments and node connectivity are those of IsoparametricLinearPyramid.

    @section LinearPyramid_functions Interpolation functions

    The functions are the rational ones of Bedrosian (1992), also used by IsoparametricLinearPyramid. With the
    coordinates (r,s,t) of the reference pyramid, base -1 <= r,s <= 1 at t = 0 and apex at t = 1,

        N_i = 1/4 [ (1-t) + r_i r + s_i s + r_i s_i r s / (1-t) ],  i = 0..3,     N_4 = t

    where (r_i,s_i) = (-1,-1), (1,-1), (1,1), (-1,1). No polynomial functions are conforming on this element.

    @section LinearPyramid_integration Closed-form integration

    The base must be a parallelogram (a rectangle where the element adjoins a LinearCuboid). The element is then
    an affine image of the reference pyramid: x = x_c + r a/2 + s b/2 + t c, with x_c the centre of the base, a and
    b its edges from node 0 to nodes 1 and 3, and c the vector from x_c to the apex. The apex may lie anywhere
    above the base. The Jacobian is constant, and although the derivatives of the functions contain 1/(1-t), all
    products integrate to rational numbers over the reference pyramid. The element matrices are therefore these
    numbers, tabulated in LinearPyramid.cpp, combined with the constant Jacobian: no numerical integration is used.

    @attention Every method that uses the geometry throws std::invalid_argument if the base is not a
    parallelogram or the element is degenerate or inverted; use IsoparametricLinearPyramid for those.
    @attention The derivatives are not constant over the element and are not defined at the apex itself, where
    dN_At() and dN_AtNode() return their limit along the axis of the pyramid. dN() gives the derivatives at the
    centre of volume; element matrices must be taken from IntegraldNdN() or Integral_dNT_K_dN().
*/
class LinearPyramid final : public FiniteElement {
  public:
    LinearPyramid();

    bool GradientIsConstant() const noexcept override final { return false; }
    double    Volume() override final;
    void      EdgeLengths( std::vector<double>& ) override final;

    uint32_t  CornerNodes() const noexcept override final { return 5U; }
    uint32_t  MidSideNodes() const noexcept override final { return 0U; }
    void      CornerNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t  NodesPerFace( uint32_t face ) const noexcept override final { return face == 4U ? 4U : 3U; }
    void      NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;
    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t ) const noexcept override final { return LINEAR_BAR; }
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final { return face == 4U ? LINEAR_RECTANGLE : LINEAR_TRIANGLE3D; }
    /// outward unit normal of a face
    void      UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    /// interpolation functions at a point in global coordinates
    void      N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    /// interpolation functions at the centre of volume, a quarter of the height above the base
    void      N_AtBaryCenter( std::vector<double>& N ) override final;
    /// derivatives in global coordinates (3 x 5) at the centre of volume
    void      dN( DenseMatrix<DM_MIN>& B ) override final;
    /// derivatives in global coordinates (3 x 5) at a point in global coordinates; returns the volume
    double    dN_At( DenseMatrix<DM_MIN>& B, const std::vector<double>& xyz ) override final;
    /// derivatives in global coordinates (3 x 5) at the centre of volume; returns the volume
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& B ) override final;
    /// derivatives in global coordinates (3 x 5) at a node; returns the volume
    double    dN_AtNode( DenseMatrix<DM_MIN>& B, uint32_t node ) override final;

    /// closed-form integral of N^T N
    void      IntegralNN( DenseMatrix<DM_MIN>& M ) override final;
    /// closed-form integral of grad N . grad N
    void      IntegraldNdN( DenseMatrix<DM_MIN>& M ) const override final;
    /// closed-form integral of dN^T K dN for a constant, full 3 x 3 tensor K given in global coordinates
    void      Integral_dNT_K_dN( DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K ) const override final;

  private:
    /// affine map from the reference pyramid: centre of the base, and the rows of the inverse Jacobian
    struct Frame {
        double origin[3];
        double inverse[3][3];  ///< [r,s,t][x,y,z]: gradients of the reference coordinates
        double determinant;    ///< of the Jacobian; the volume is 4/3 of it
    };
    /// computes the map from XY; throws std::invalid_argument if the base is not a parallelogram or the element is degenerate or inverted
    Frame   LocalFrame() const;
    /// reference coordinates of a point given in global coordinates
    static void  LocalCoordinates( const Frame& f, const double* xyz, double rst[3] ) noexcept;
    /// derivatives in global coordinates at a point given in reference coordinates
    static void  GlobalDerivatives( const Frame& f, const double rst[3], DenseMatrix<DM_MIN>& B );
};

} // end namespace csmp

#endif // LINEAR_PYRAMID_H
