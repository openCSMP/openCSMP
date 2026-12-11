// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_LINEAR_TRIANGLE_H
#define ISOPARAMETRIC_LINEAR_TRIANGLE_H

#include "FiniteElement.h"

namespace csmp {

/// 3-noded triangle with a choice of Gaussian quadrature points and construction options for 2D and 3D models
class IsoparametricLinearTriangle final : public FiniteElement {
  public:
    explicit IsoparametricLinearTriangle( uint32_t dimensions=2,
                                          uint32_t ipoints=3 );

    // standard interfaces
    double    Volume() override final;
    double    AspectRatio() override final;
    double    InnerRadius() override final;
    void      EdgeLengths( std::vector<double>& vec ) override final;
    void      NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    void      CornerNodes( std::vector<uint32_t>& ids ) const override final;
    void      MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    void      CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
    uint32_t  MidSideNodes() const noexcept override final { return 0; }
    uint32_t  CornerNodes() const noexcept override final  { return 3U; }
    
    std::vector<double> UnitNormal() const override final;
    void      UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return ISOPARAMETRIC_LINEAR_BAR; };

    // shape functions
    void      N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void      N_AtIntegrationPoint( uint32_t ip, std::vector<double>& N ) override final;
    void      N_AtBaryCenter( std::vector<double>& N ) override final;
    void      JacobianAtIntegrationPoint( uint32_t ip ) override final;
    double    JacobianInverse() override final;
    void      JacobianAt( const std::vector<double>& rst ) override final;
    double    JacobianDeterminant() override final;

    // partial derivatives of individual interpolation functions at corresponding nodes
    double    dN( DenseMatrix<DM_MIN>& dn, const std::vector<double>& xyz  );
    void      dN( DenseMatrix<DM_MIN>& M ) override final;

    // partial derivatives of all interpolation functions at indicated gauss point 'xy'
    double    dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t gauss_point ) override final;
    double    dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    // interpolation functions and their derivatives in local coordinates r,s,t.
    void      Nrs( double r, double s, std::vector<double>& nrst ) const override final;
    void      Nrs( double r, double s, double* nrst ) const noexcept;
    void      dNr( double r, double s, std::vector<double>& dNr ) const override final;
    void      dNs( double r, double s, std::vector<double>& dNs ) const override final;

    void      ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                  const std::vector<double>& IVAR,
                                                                  std::vector<double>& NVAR ) const override final;

    double    WeightAtIntegrationPoint( uint32_t i ) const noexcept override final;
    void      IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final; // in global coords

    void      OutputNodeDataToVTK( const char* file_name,
                                           const char* var_name,
                                           DenseMatrix<DM_MIN>& DATA ) const override final;

    void              IntegrationPointsFromParToPhys(DenseMatrix<DM_MIN>&  IPPHYS);

    void      ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;


  private:
    // (Gauss) integration point coordinates, and weights
    std::vector<double>   rr_;
    std::vector<double>   ss_;
    std::vector<double>   W_;
    DenseMatrix<DM_MIN>   NXY_;
    DenseMatrix<DM_MIN>   JMAT_;
    std::vector<double>   RS_;
    bool                  use2Dto3Djacobi_;

    static const uint32_t parametricDimensions_ = 2;

    void Dimensions( uint32_t dimensions );

    double  Jacobi( const std::vector<double>& rs,
                    std::vector<double>& EFG,
                    DenseMatrix<DM_MIN>& J );

    double  Jacobi( const std::vector<double>& rs );

    //Local &  Global coordinates
    void ParametricToPhysical( std::vector<double> &rst, std::vector<double> &xyz );
    void PhysicalToParametric( std::vector<double>& rst, const std::vector<double>& xyz );

};


/**

@class  IsoparametricLinearTriangle IsoparametricLinearTriangle "finite_elements/IsoparametricLinearTriangle.h"

@section IsoparametricLinearTriangle_h_motivation Motivation


Linear Triangle finite-element with local interpolation function
and Jacobian transformation capability. Element numbering:


  | s-axis (of local coordinate system)
  |
  o3
  |
  |
  |
  o ---- o -----> r-axis
 1          2


@section IsoparametricLinearTriangle_h_implementation Implementation

Since the linear triangle uses local shape functions, the integration
procedure is as follows.


The weights of the interpolation functions always must add up to 1. Thus,
since there are 4 integration points, each weight is 0.25
*/

} // end namespace csp

#endif




