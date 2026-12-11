// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_TETRAHEDRON_H
#define LINEAR_TETRAHEDRON_H

#include "FiniteElement.h"

namespace csmp {

class LinearTetrahedron final : public FiniteElement {
  public:

    LinearTetrahedron();

    double  Volume() override final;
    void    CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
    uint32_t  CornerNodes() const noexcept override final  { return 4U; }
    void    CornerNodes( std::vector<uint32_t>& ids ) const override final;
    void    NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;
    
    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return LINEAR_BAR; };
  
    void UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;
    
    void N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void dN( DenseMatrix<DM_MIN>& M ) override final;
    void IntegralNN( DenseMatrix<DM_MIN>& M ) override final;

  private:
    uint32_t n( uint32_t i, uint32_t a ) noexcept;
    void   UpdateFor();
};

/**

@class LinearTetrahedron  LinearTetrahedron "finite_elements/LinearTetrahedron.h"
@date 1998
@author S.K. Matthaei
@author Stephen G. Roberts */


} // end namespace csmp

#endif


