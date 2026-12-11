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
*/
class LinearCuboid final : public FiniteElement {
  public:
    LinearCuboid();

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

    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t) const noexcept override final { return LINEAR_BAR; };
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t) const noexcept override final { return LINEAR_RECTANGLE; };
    // void TestElementIntegrals(DenseMatrix<DM_MIN>& XY);
    
  private:
    double ConstVolume() const;
    void dN_Partial_At( double vol, std::vector<double>& V, const std::vector<double>& xyz, uint32_t partial) const;
    
    void MidSideNodes(std::vector<uint32_t>& ids) const;
    void CenterOfFacePoints(DenseMatrix<DM_MIN>& XF) const;
    void MidSegmentPoints(DenseMatrix<DM_MIN>& XS) const;
    mutable DenseMatrix<DM_MIN> M1_, M2_, M3_; // Auxiliary Dense Matrix
    mutable std::vector<double> V_; // Auxiliary vector
};

} // end csmp

#endif // LINEAR_CUBOID_H
