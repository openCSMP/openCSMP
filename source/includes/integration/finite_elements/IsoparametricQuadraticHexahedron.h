// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_QUADRATIC_HEXAHEDRON_H
#define ISOPARAMETRIC_QUADRATIC_HEXAHEDRON_H

#include "FiniteElement.h"

namespace csmp {

class IsoparametricQuadraticHexahedron final : public FiniteElement {

public:
    /// 4, 6 or 8 integration points are possible
    explicit IsoparametricQuadraticHexahedron( uint32_t integrationPoints = 8 );

    double    Volume() override final;
    double    AspectRatio() override final;
    double    InnerRadius() override final;
    void      EdgeLengths( std::vector<double>& vec ) override final;
    void      CornerNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t  CornerNodes() const noexcept override final  { return 8; }
    void      MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t  MidSideNodes() const noexcept override final { return 12; }
    void      CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
  
    void      ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                  const std::vector<double>& IVAR,
                                                                  std::vector<double>& NVAR ) const override final;

    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return ISOPARAMETRIC_QUADRATIC_BAR; };

    void        NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
  
    void    N(std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void    N_AtIntegrationPoint( uint32_t ip, std::vector<double>& N ) override final;
    void    N_AtBaryCenter( std::vector<double>& N ) override final;
    void    JacobianAtIntegrationPoint( uint32_t ip ) override final;

    double    dN( DenseMatrix<DM_MIN>& dn, const std::vector<double>& xyz  );
    void      dN( DenseMatrix<DM_MIN>& DN8 ) override final;
    double    dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double    dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t gauss_point ) override final;
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    void      Nrst( double r, double s, double t, std::vector<double>& nrst ) const override final;
    void      Nrst( double r, double s, double t, double* nrst ) const noexcept;
    void      dNr( double r, double s, double t, std::vector<double>& dNr ) const override final;
    void      dNs( double r, double s, double t, std::vector<double>& dNs ) const override final;
    void      dNt( double r, double s, double t, std::vector<double>& dNt ) const override final;

    void    IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final;
    double    WeightAtIntegrationPoint( uint32_t i ) const noexcept override final;
    void      ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;

    void OutputNodeDataToVTK( const char* file_name,
                              const char* var_name,
                              DenseMatrix<DM_MIN>& DATA ) const override;
  private:

    std::vector<double>   W;
    DenseMatrix<DM_MIN>     DN, NXYZ, IP, JETAL;

    void ExtrapolateNodalValToIntegrationPoints( uint32_t NumOfVariables,
                                                 std::vector<double>& Ni,
                                                 DenseMatrix<DM_MIN>& IpValues );

    /// transformations of coordinatea: local->global directly, global->local iteratively
    void ParametricToPhysical(std::vector<double>& rst, std::vector<double>& xyz );
    void PhysicalToParametric(std::vector<double>& rst, const std::vector<double>& xyz );
};

/**

@class IsoparametricQuadraticHexahedron  IsoparametricQuadraticHexahedron "finite_elements/IsoparametricQuadraticHexahedron.h"
@date 1998
@author S.K. Matthaei
@author Stephen G. Roberts */


}// csp namespace

#endif


