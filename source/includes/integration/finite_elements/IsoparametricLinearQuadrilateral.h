// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_LINEAR_QUADRILATERAL_H
#define ISOPARAMETRIC_LINEAR_QUADRILATERAL_H

#include "FiniteElement.h"

namespace csmp {

class IsoparametricLinearQuadrilateral final : public FiniteElement {

public:

    explicit IsoparametricLinearQuadrilateral( uint32_t dimensions = 2 );

    double  Volume() override final;
    double  AspectRatio() override final;
    double  InnerRadius() override final;
    void    EdgeLengths( std::vector<double>& vec ) override final;
    void    NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    void    CornerNodes( std::vector<uint32_t>& ids ) const override final;
    void    MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    void    CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
    uint32_t  MidSideNodes() const noexcept override final { return 0; }
    uint32_t  CornerNodes() const noexcept override final  { return 4; }
    
    std::vector<double>  UnitNormal() const override final;
    void      UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;
    
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final {
      return ISOPARAMETRIC_LINEAR_BAR; };

    void    IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final;
    double    WeightAtIntegrationPoint( uint32_t i ) const noexcept override final;

    void      N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void      N_AtIntegrationPoint( uint32_t ip, std::vector<double>& N ) override final;
    void      N_AtBaryCenter( std::vector<double>& N ) override final;

    double    dN( DenseMatrix<DM_MIN>& dn, const std::vector<double>& xyz  );
    void      dN( DenseMatrix<DM_MIN>& M ) override final;
    double    dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t gauss_point ) override final;
    double    dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    void      JacobianAtIntegrationPoint( uint32_t ip ) override final;
    double    JacobianInverse() override final;
    void      JacobianAt( const std::vector<double>& rst ) override final;
    double    JacobianDeterminant() override final;

    void      Nrs( double r, double s, std::vector<double>& nrst ) const override final;
    void      Nrs( double r, double s, double* nrst ) const noexcept;
    void      dNr( double r, double s, std::vector<double>& dNr ) const override final;
    void      dNs( double r, double s, std::vector<double>& dNs ) const override final;

    void    ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                  const std::vector<double>& IVAR,
                                                                  std::vector<double>& NVAR ) const override final;

    void              IntegrationPointsFromParToPhys(DenseMatrix<DM_MIN>&  IPPHYS);

    void      ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;

    void      OutputNodeDataToVTK( const char* file_name,
                                           const char* var_name,
                                           DenseMatrix<DM_MIN>& DATA ) const override final;

  private:
  
    std::vector<double>    rr;  ///< (Gauss) integration point coordinates
    std::vector<double>    ss;  ///< (Gauss) integration point coordinates
    std::vector<double>    W;   ///< (Gauss) integration weights
    DenseMatrix<DM_MIN>    NXY;
    DenseMatrix<DM_MIN>    DN;
    DenseMatrix<DM_MIN>    JMAT;
    std::vector<double>    LXY;
    std::vector<double>    RS;
    bool                   use2Dto3Djacobi;
    static const uint32_t  parametricDimehsions=2;

    void Dimensions( uint32_t dimensions );

    double  Jacobi( const std::vector<double>& rs, std::vector<double>& EFG,
                       DenseMatrix<DM_MIN>& J );

    double  Jacobi( const std::vector<double>& rs );

    //Local &  Global coordinates
    void ParametricToPhysical(std::vector<double> &rst, std::vector<double> &xyz);
    void PhysicalToParametric(std::vector<double>& rst,const std::vector<double>& xyz);

};


/**

@class IsoparametricLinearQuadrilateral  IsoparametricLinearQuadrilateral "finite_elements/IsoparametricLinearQuadrilateral.h"
@date 2001
@author S.K. Matthaei
@author S. Geiger


@section IsoparametricLinearQuadrilateral_h_motivation Motivation

Linear Quadrilateral finite-element with local interpolation function
and Jacobian transformation capability. Element numbering:


           / s-axis (of local coordinate system)
         /
 4o--------o3
  |        |
  |        |
  |        |
  o ------ o -----> r-axis
 1          2


The segment nodes are represented by IntegrationPoint variables. The local
coordinates of the integration points are stored in the array objects 'ri'
and 'si'.


@section IsoparametricLinearQuadrilateral_h_implementation Implementation

Since the quadratic triangle uses local shape functions, the integration
procedure is as follows.

The weights of the interpolation functions always must add up to 1. Thus,
since there are 3 integration points, each weight is 0.33...

*/

} // end namespace csmp

#endif




