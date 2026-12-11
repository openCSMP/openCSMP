// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_TRIANGLE_H
#define LINEAR_TRIANGLE_H

#include "FiniteElement.h"

namespace csmp {

/// Straight-sided, analytically integrated triangular element for 2D calculations
class LinearTriangle final : public FiniteElement {
  public:
    LinearTriangle();

    double       Volume() override final;
    double       AspectRatio() override final;
    double       InnerRadius() override final;
    void           EdgeLengths( std::vector<double>& vec ) override final;
    void           NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    uint32_t       CornerNodes() const noexcept override final  { return 3U; }
    void           CornerNodes( std::vector<uint32_t>& ids ) const override final;
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return LINEAR_BAR; };

    /// outward-pointing normals
    void           UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    /// element interpolation functions at point in global coordinates
    void           N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void           N_AtBaryCenter( std::vector<double>& N ) override final;

    /// first derivatives of element interpolation functions
    void           dN( DenseMatrix<DM_MIN>& ) override final;
    double     dN_At( DenseMatrix<DM_MIN>&, const std::vector<double>& xyz ) override final;
    double     dN_AtBarycenter( DenseMatrix<DM_MIN>& ) override final;

    /// integrals over interpolation functions products returned into DenseMatrix
    void           IntegralNN( DenseMatrix<DM_MIN>& ) override final;
    
    void           OutputNodeDataToVTK( const char* file_name,
                                                const char* var_name,
                                                DenseMatrix<DM_MIN>& DATA ) const override final;
  private:
    void TestFunctionCoefficients( DenseMatrix<DM_MIN>& M );

    double a[3U], b[3U], c[3U]; ///< test function coefficients
};

} // end namespace csmp

#endif




