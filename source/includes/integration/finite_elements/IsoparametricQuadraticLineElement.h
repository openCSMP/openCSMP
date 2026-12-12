// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_QUADRATIC_LINE_ELEMENT_H
#define ISOPARAMETRIC_QUADRATIC_LINE_ELEMENT_H

#include "FiniteElement.h"

namespace csmp {

class IsoparametricQuadraticLineElement final : public FiniteElement {

public:

    explicit IsoparametricQuadraticLineElement( uint32_t dimensions=2 );

    double      Volume() override final;
    void        CornerNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t    CornerNodes() const noexcept override final { return 2U; }
    void        MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t    MidSideNodes() const noexcept override final { return 1U; }
    void        NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    /// the faces of a line element are its two end points
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    void        N_AtBaryCenter( std::vector<double>& N ) override final;
    void        CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
    void        EdgeLengths( std::vector<double>& vec ) override final;

    double    WeightAtIntegrationPoint( uint32_t i ) const override final;
    void      N_AtIntegrationPoint( uint32_t IP, std::vector<double>& N ) override final;
    
    void      JacobianAtIntegrationPoint( uint32_t IP ) override final;
    double    JacobianInverse() noexcept override final; // returns determinant J for values of previous function
    double    JacobianDeterminant() noexcept override final { return current_detJ; }
    
    void      dN( DenseMatrix<DM_MIN>& M ) override final;
    double    dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double    dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t IP ) override final;
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    void      IntegralN( DenseMatrix<DM_MIN>& M );

    std::vector<double>  UnitNormal() const override final;
    void   UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    void      IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final;
    void      ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                  const std::vector<double>& IVAR, 
                                                                  std::vector<double>& NVAR ) const override final; 
    void        OutputNodeDataToVTK( const char* file_name,
                                           const char* var_name, 
                                           DenseMatrix<DM_MIN>& DATA ) const override final;

    void        Nr( double r, std::vector<double>& nr ) const override final;
    void        Nr( double r, double* nr ) const noexcept;
    void        dNr( double r, std::vector<double>& dnr ) const noexcept override final;
    
    void        ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;
	  
  private: 

    // Methods return determinants of Jacobians as scale factors: dx = J * dr
    double            JacobianFor( const std::vector<double>& DNR, uint32_t spatial_dimension ) const;
    double            Jacobian1D( const std::vector<double>& DNR ) const;
    double            Jacobian2D( const std::vector<double>& DNR ) const;
    double            Jacobian3D( const std::vector<double>& DNR ) const;

    std::vector<double> IP, W; // gauss-point coordinates and weights
    double            NX[3];
    mutable double    DNXYZ[3];
    double            current_detJ;
};

/**

@class IsoparametricQuadraticLineElement  IsoparametricQuadraticLineElement "finite_elements/IsoparametricQuadraticLineElement.h"
@date 2002
@author S.K. Matthaei */

} // end namespace csmp

#endif




