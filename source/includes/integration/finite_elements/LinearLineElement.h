// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_LINE_ELEMENT_H
#define LINEAR_LINE_ELEMENT_H

#include "CSMP_definitions.h"
#include "FiniteElement.h"

namespace csmp {

class LinearLineElement final : public FiniteElement {
  public:
    explicit LinearLineElement( uint32_t dimensions=2 );

    double   Volume() override final;
    void     CornerNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t CornerNodes() const noexcept override final { return 2U; }

    void     NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;

    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t ) const noexcept override final { return LINEAR_BAR; }

    void     N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void     dN( DenseMatrix<DM_MIN>& M ) override final;
    double   dN_At( DenseMatrix<DM_MIN>& DN2, const std::vector<double>& xyz  ) override final;
    double   dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double   dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;
	  void     N_AtBaryCenter(std::vector<double>& N) override final;

    void     IntegralN( DenseMatrix<DM_MIN>& M );
    void     IntegralNN( DenseMatrix<DM_MIN>& M ) override final;

    /// returns the unit normal computed as the cross-product between the line and the supplied vector vc
    std::vector<double> UnitNormal() const override final;
    
    /// 2 normals located on the nodes and aligned with the elements
    void     UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    void     OutputNodeDataToVTK( const char* file_name,
                                          const char* var_name,
                                          DenseMatrix<DM_MIN>& DATA ) const override final;
};

/**

@class LinearLineElement  LinearLineElement "finite_elements/LinearLineElement.h"
@date 2002
@author S.K. Matthaei
@author S. Geiger */

} // end csmp


#endif





