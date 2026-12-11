// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_LINEAR_HEXAHEDRON_H
#define ISOPARAMETRIC_LINEAR_HEXAHEDRON_H

#include "FiniteElement.h"

namespace csmp {

class IsoparametricLinearHexahedron final : public FiniteElement {

public:

    /// options are 1, 4, or 8 integration points
    explicit IsoparametricLinearHexahedron( uint32_t integrationPoints = 8 );

    double    Volume() override final;
    double    AspectRatio() override final;
    double    InnerRadius() override final;
    void      EdgeLengths( std::vector<double>& vec ) override final;
    void      CornerNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t  CornerNodes() const noexcept override final  { return 8; }
    void      MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    void      CounterClockwiseNodes( std::vector<uint32_t>& ids ) const;
    uint32_t   MidSideNodes() const noexcept override final { return 0U; }

    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return ISOPARAMETRIC_LINEAR_BAR; };

    void        NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;

    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
  
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;

    void        UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const override final;

    void        N(std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void        N_AtIntegrationPoint( uint32_t ip, std::vector<double>& N ) override final;
    void        N_AtBaryCenter( std::vector<double>& N ) override final;
    void        JacobianAtIntegrationPoint( uint32_t ip ) override final;
    void        JacobianAt( const std::vector<double>& rst ) override final;

    double      dN_At( DenseMatrix<DM_MIN>& dn, const std::vector<double>& xyz  ) override final;
    void        dN( DenseMatrix<DM_MIN>& DN8 ) override final;
    double      dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double      dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t gauss_point ) override final;
    double      dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    void        Nrst( double r, double s, double t, std::vector<double>& nrst ) const override final;
    void        Nrst( double r, double s, double t, double* nrst ) const noexcept;
    void        dNr( double r, double s, double t, std::vector<double>& dNr ) const override final;
    void        dNs( double r, double s, double t, std::vector<double>& dNs ) const override final;
    void        dNt( double r, double s, double t, std::vector<double>& dNt ) const override final;

    double      WeightAtIntegrationPoint( uint32_t i ) const noexcept override final;
    void        IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final;

    void        ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                    const std::vector<double>& IVAR,
                                                                    std::vector<double>& NVAR ) const override final;
                                                                    
    /// output node coordinates from parametric space to physical space
    void        ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;

    /// project integration points from parametric space to physical the IPs
    void                IntegrationPointsFromParToPhys(DenseMatrix<DM_MIN>&  IPPHYS );

    /// generic projection from cube space to physical space ...
    void                ReferenceCubeParametricToPhysical(std::vector<double> &rst, std::vector<double> &xyz );

    void                OutputElementToRhino( const char* file_name, bool NodesOn, bool IP_PointsVolOn, bool IP_PointsFaceOn );

    void        OutputNodeDataToVTK( const char* file_name, const char* var_name,
                                             DenseMatrix<DM_MIN>& DATA ) const override final;

	void	   Integral_dNT_K_dN(DenseMatrix<DM_MIN>& M, DenseMatrix<DM_MIN>& K);

  private:

    std::vector<double>   W, Vx_, Vy_, Vz_, V_;
    DenseMatrix<DM_MIN>   DN, NXYZ, IP, B, BT;

    double VolumeOfTetra (
                        uint32_t verticeIndex1,
                        uint32_t verticeIndex2,
                        uint32_t verticeIndex3,
                        uint32_t verticeIndex4
                        );

    // Correct indexes of VolHexaCSP_Ind
    double VolumeOfHexa();

    //Local &  Global coordinates
    void ParametricToPhysical(std::vector<double> &rst, std::vector<double> &xyz);
    void PhysicalToParametric(std::vector<double>& rst,const std::vector<double>& xyz);

};



/**

@class IsoparametricLinearHexahedron  IsoparametricLinearHexahedron "finite_elements/IsoparametricLinearHexahedron.h"
@date 1998
@author S.K. Matthaei
@author Stephen G. Roberts
*/


} // end namespace csp

#endif


