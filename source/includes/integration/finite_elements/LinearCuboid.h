// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_CUBOID_H
#define LINEAR_CUBOID_H

#include "FiniteElement.h"

namespace csmp {

/**
    @class LinearCuboid
    @author Hani Akbari (Jan. 2017)
    This class implements linear cuboid element, so each element has 8 nodes.

    The interpolation functions are trilinear in the coordinates along the three edges that meet at node 3,
    and all element integrals are evaluated in closed form. The cuboid may have any orientation in space:
    the three edge directions at node 3 (towards nodes 2, 7 and 0) are its local axes.

    @attention The eight nodes must be the corners of a cuboid (a right-angled box), in the node order given
    in LinearCuboid.cpp. Every method that uses the geometry checks this and throws std::invalid_argument
    for a sheared, tapered, degenerate or inverted element; use IsoparametricLinearHexahedron for those.
*/
class LinearCuboid final : public FiniteElement {
  public:
    LinearCuboid();

    bool GradientIsConstant() const noexcept override final { return false; }
    double     Volume() override final;
    double     AspectRatio() override final;
    double     InnerRadius() override final;
    uint32_t   CornerNodes() const noexcept override final { return 8U; }
    void	     EdgeLengths( std::vector<double>& ) override final;
    void       CornerNodes(std::vector<uint32_t>& ids) const override final;
    void       NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    void       UnitNormalToFace( uint32_t face, std::vector<double>& unrml) const override final;
    void	     OutputNodeDataToVTK(const char * file_name, const char * var_name, DenseMatrix<DM_MIN>& DATA) const override final;
    void       N(std::vector<double>& M, const std::vector<double>& xyz) override final;
    void       N_AtGlobalPoint(std::vector<double>& M, const std::vector<double>& xyz);
    void       N_AtBaryCenter(std::vector<double>& M) override final;
    void       IntegralNN(DenseMatrix<DM_MIN>& N) override final;
    void       IntegraldNdN(DenseMatrix<DM_MIN>& DN) const override final;
    double     dN_At(DenseMatrix<DM_MIN>& B, const std::vector<double>& xyz) override final;
    /// derivatives of the interpolation functions in global coordinates (3 x 8) at the barycentre; returns the volume
    double  dN_AtBarycenter( DenseMatrix<DM_MIN>& B ) override final;
    /// derivatives of the interpolation functions in global coordinates (3 x 8) at a node; returns the volume
    double  dN_AtNode( DenseMatrix<DM_MIN>& B, uint32_t node ) override final;
    /// closed-form integral of dN^T K dN for a constant, full 3 x 3 tensor K given in global coordinates
    void    Integral_dNT_K_dN( DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K ) const override final;

    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t) const noexcept override final { return LINEAR_BAR; };
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t) const noexcept override final { return LINEAR_RECTANGLE; };
    // void TestElementIntegrals(DenseMatrix<DM_MIN>& XY);
    
  private:
    /// local axes of the cuboid: origin at node 3, unit vectors along its three edges, and the edge lengths
    struct Frame {
        double origin[3];
        double axis[3][3];
        double length[3];
    };
    /// computes the local axes from XY; throws std::invalid_argument if the nodes are not the corners of a cuboid
    Frame   LocalFrame() const;
    /// coordinates of a global point along the local axes, each divided by the edge length (0 to 1 inside)
    static void  LocalCoordinates( const Frame& f, const double* xyz, double xi[3] ) noexcept;
    /// derivatives in global coordinates at a point given in local coordinates
    static void  GlobalDerivatives( const Frame& f, const double xi[3], DenseMatrix<DM_MIN>& B );

    void MidSideNodes(std::vector<uint32_t>& ids) const override;
    void CenterOfFacePoints(DenseMatrix<DM_MIN>& XF) const;
    void MidSegmentPoints(DenseMatrix<DM_MIN>& XS) const;
};

} // end csmp

#endif // LINEAR_CUBOID_H
