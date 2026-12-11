// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef ISOPARAMETRIC_QUADRATIC_TETRAHEDRON_H
#define ISOPARAMETRIC_QUADRATIC_TETRAHEDRON_H

#include "FiniteElement.h"

namespace csmp {

class IsoparametricQuadraticTetrahedron final : public FiniteElement {
  public:
    IsoparametricQuadraticTetrahedron();

    double    Volume() override final;
    double    AspectRatio() override final;
    double    InnerRadius() override final;
    void        EdgeLengths( std::vector<double>& vec ) override final;
    void        NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const override final;

    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const override final;
    void        CornerNodes( std::vector<uint32_t>& ids ) const override final;
    void        MidSideNodes( std::vector<uint32_t>& ids ) const override final;
    uint32_t      MidSideNodes() const noexcept override final { return 6U; }
    uint32_t      CornerNodes() const noexcept override final  { return 4U; }
    CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t face ) const noexcept override final;
    CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t /* segment */ ) const noexcept override final { return ISOPARAMETRIC_QUADRATIC_BAR; };

    void        UnitNormalAtFaceBarycenter( uint32_t face, std::vector<double>& nrml ) override final;
    //virtual void      UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const;

    void        ExtrapolateIntegrationPointVariableToNodes( uint32_t nvars,
                                                                    const std::vector<double>& IVAR,
                                                                    std::vector<double>&       NVAR ) const override final;

    void      N( std::vector<double>& N, const std::vector<double>& xyz ) override final;
    void      N_AtIntegrationPoint( uint32_t ip, std::vector<double>& N ) override final;
    void      N_AtBaryCenter( std::vector<double>& N ) override final;
    void      JacobianAtIntegrationPoint( uint32_t ip ) override final;
    void      JacobianAt(const std::vector<double>& rst) override final;

    double    dN_At( DenseMatrix<DM_MIN>& DN2, const std::vector<double>& xyz  ) override final;
    void        dN( DenseMatrix<DM_MIN>& M ) override final;
    double    dN_AtIntegrationPoint( DenseMatrix<DM_MIN>& M, uint32_t gauss_point ) override final;
    double    dN_AtNode( DenseMatrix<DM_MIN>& M, uint32_t node ) override final;
    double    dN_AtBarycenter( DenseMatrix<DM_MIN>& M ) override final;

    void        Nrst( double r, double s, double t, std::vector<double>& nrst ) const override final;
    void        Nrst( double r, double s, double t, double* nrst ) const noexcept;
    void        dNr( double r, double s, double t, std::vector<double>& dNr ) const override final;
    void        dNs( double r, double s, double t, std::vector<double>& dNs ) const override final;
    void        dNt( double r, double s, double t, std::vector<double>& dNt ) const override final;

    double    WeightAtIntegrationPoint( uint32_t i ) const noexcept override final;
    void      IntegrationPoint( uint32_t i, std::vector<double>& xyz ) const override final;

    void        OutputNodeDataToVTK( const char* file_name,
                                             const char* var_name,
                                             DenseMatrix<DM_MIN>& DATA ) const override final;
                                             
    void        ReferenceCoordinates(DenseMatrix<DM_MIN> & matCoords) const override final;

    /// underintegrate element by just using a single quadrature point located at the barycentre
    void QuadratureRules_1Point();

    /// integrate element by using a 4 quadrature points
    void QuadratureRules_4Points();
    void QuadratureRules_5Points();
    void QuadratureRules_11Points();
    void QuadratureRules_14Points();
    void QuadratureRules_24Points();
    void QuadratureRules_45Points();

  private:
    /// returns interpolation function values at barycenter of the element faces
    std::array<double, 10> N_AtFaceBarycenter( uint32_t i) const;

    /// returns coordinates of barycenters of the element faces
    void FaceBarycenterCoordinates( uint32_t face, std::vector<double>& barycenterCoord );
  
  private:
    // (Gauss) integration point coordinates, and weights
    DenseMatrix<DM_MIN>  NXYZ, DN, IP, BEE;
    std::vector<double> W;
    double RST[3], LXY[4];
    double accDistance;
    uint32_t totIterations;
    uint32_t nonConvergenceOfProjections;
    uint32_t projectionCalledNTimes;
    // 3x3 matrix operations
    double Determinant( DenseMatrix<DM_MIN>& M ) const;
    double InvertMatrix( DenseMatrix<DM_MIN>& M ) const;

    //Local &  Global coordinates
    void ParametricToPhysical(std::vector<double> &rst, std::vector<double> &xyz);
    void PhysicalToParametric(std::vector<double>& rst,const std::vector<double>& xyz);
    uint32_t n( uint32_t i, uint32_t a ) const;
};


/**

@class IsoparametricQuadraticTetrahedron  IsoparametricQuadraticTetrahedron "finite_elements/IsoparametricQuadraticTetrahedron.h"
@date 2000
@author S.K. Matthai
@author S. Geiger

Inherited from the FiniteElement base class.


@section IsoparametricQuadraticTetrahedron_h_collaboration Collaboration

In an element-centered finite volume computation, the IsoparametricQuadraticTetrahedron
collaborates with the QuadraticTriangle element.


@section IsoparametricQuadraticTetrahedron_h_implementation Implementation

Quadratic tetrahedral finite-element with local interpolation function
and Jacobian transformation capability. The node numbering of the
tetrahedron with regard to the local coordinate frame is:

          ^ t
          |
          |

        4 o
          | \
          |   \
        8 o     o 10
          |      \
   9 o    |        \
        1 o -- o --- o 3  --> s
         /     7
       /
   5 o     o 6
   /
  /
o 2
r

Note that this numbering scheme is different from that used by ICEMCFD
where node 7 (0..n-1) is the midside node of the edge 0-3, node 8 of
edge 1-3, and node 9 of edge 2-3.
*/

///  loop mapping over the nodes of the element. @test AM o.k.
inline uint32_t IsoparametricQuadraticTetrahedron::n( uint32_t i, uint32_t a ) const {
     if ( i+a >= 4 ) return i+a-4;
     return i+a;
}


} // end namespace csmp

#endif




