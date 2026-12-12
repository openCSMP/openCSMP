// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Integral_dNT_K_dN_Test.h"
#include "DenseMatrix.h"
#include "FiniteElement.h"
#include "IsoparametricLinearHexahedron.h"
#include "IsoparametricLinearQuadrilateral.h"
#include "LinearCuboid.h"
#include "LinearRectangle.h"
#include "LinearTriangle.h"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

namespace csmp {

namespace {

using Vec = array<double,3>;
using Mat = array<Vec,3>;

/// position of the nodes of LinearCuboid along its three edges from node 3
constexpr uint32_t cuboid_corner[8][3] = { {0,0,1}, {1,0,1}, {1,0,0}, {0,0,0}, {0,1,1}, {1,1,1}, {1,1,0}, {0,1,0} };
/// node of the isoparametric hexahedron at the same corner as each node of LinearCuboid
constexpr uint32_t hexahedron_node[8] = { 4u, 5u, 1u, 0u, 7u, 6u, 2u, 3u };

/// rotation about the axis (1,2,3)/sqrt(14) by the given angle
Mat rotation( double angle )
 {
    const double n = sqrt(14.), u[3] = { 1./n, 2./n, 3./n }, c = cos(angle), s = sin(angle);
    Mat R;
    for ( uint32_t i{0u}; i<3u; ++i )
      for ( uint32_t j{0u}; j<3u; ++j ) R[i][j] = ( i == j ? c : 0. ) + ( 1. - c ) * u[i] * u[j];
    R[0][1] -= s*u[2]; R[0][2] += s*u[1];
    R[1][0] += s*u[2]; R[1][2] -= s*u[0];
    R[2][0] -= s*u[1]; R[2][1] += s*u[0];
    return R;
 }

constexpr Mat identity{{ {1.,0.,0.}, {0.,1.,0.}, {0.,0.,1.} }};

Vec apply( const Mat& R, const Vec& x )
 {
    return { R[0][0]*x[0] + R[0][1]*x[1] + R[0][2]*x[2], R[1][0]*x[0] + R[1][1]*x[1] + R[1][2]*x[2], R[2][0]*x[0] + R[2][1]*x[1] + R[2][2]*x[2] };
 }

/// corners of a cuboid with the given edge lengths, rotated and shifted, in the node order of LinearCuboid
array<Vec,8> cuboidCorners( const Vec& size, const Mat& R, const Vec& shift )
 {
    array<Vec,8> X;
    for ( uint32_t i{0u}; i<8u; ++i ) {
         const Vec local{ cuboid_corner[i][0]*size[0], cuboid_corner[i][1]*size[1], cuboid_corner[i][2]*size[2] };
         X[i] = apply( R, local );
         for ( uint32_t c{0u}; c<3u; ++c ) X[i][c] += shift[c];
      }
    return X;
 }

void setCuboid( LinearCuboid& fe, const array<Vec,8>& X )
 {
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t c{0u}; c<3u; ++c ) fe.XYZ( i, c, X[i][c] );
 }

void setHexahedron( IsoparametricLinearHexahedron& fe, const array<Vec,8>& X )
 {
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t c{0u}; c<3u; ++c ) fe.XYZ( hexahedron_node[i], c, X[i][c] );
 }

DenseMatrix<DM3> tensor( const Mat& K, uint32_t dim=3u )
 {
    DenseMatrix<DM3> T(dim,dim);
    for ( uint32_t i{0u}; i<dim; ++i )
      for ( uint32_t j{0u}; j<dim; ++j ) T(i,j) = K[i][j];
    return T;
 }

/// R K R^T
Mat rotated( const Mat& K, const Mat& R )
 {
    Mat T{};
    for ( uint32_t i{0u}; i<3u; ++i )
      for ( uint32_t j{0u}; j<3u; ++j )
        for ( uint32_t a{0u}; a<3u; ++a )
          for ( uint32_t b{0u}; b<3u; ++b ) T[i][j] += R[i][a] * K[a][b] * R[j][b];
    return T;
 }

constexpr Mat diagonal_tensor{{ {3.,0.,0.}, {0.,0.5,0.}, {0.,0.,7.} }};
constexpr Mat full_tensor{{ {3.,0.4,-0.7}, {0.4,0.5,0.2}, {-0.7,0.2,7.} }};
constexpr Mat unsymmetric_tensor{{ {3.,0.4,-0.7}, {0.1,0.5,0.2}, {0.3,-0.6,7.} }};

/// reference: numerical integration of dN^T K dN with the integration points of an isoparametric element
void numericalIntegral( FiniteElement& fe, uint32_t nodes, DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K )
 {
    M.Resize( nodes, nodes );
    M.Zero();
    DenseMatrix<DM_MIN> B;
    for ( uint32_t ip{0u}; ip<fe.IntegrationPoints(); ++ip ) {
         const double detJ   = fe.dN_AtIntegrationPoint( B, ip );
         const double weight = fe.WeightAtIntegrationPoint(ip) * detJ;
         for ( uint32_t i{0u}; i<nodes; ++i )
           for ( uint32_t j{0u}; j<nodes; ++j ) {
                double sum{0.};
                for ( uint32_t a{0u}; a<B.Rows(); ++a )
                  for ( uint32_t b{0u}; b<B.Rows(); ++b ) sum += B(a,i) * K(a,b) * B(b,j);
                M(i,j) += weight * sum;
             }
      }
 }

double largest( const DenseMatrix<DM_MIN>& M, uint32_t n )
 {
    double m{0.};
    for ( uint32_t i{0u}; i<n; ++i )
      for ( uint32_t j{0u}; j<n; ++j ) m = max( m, fabs( M(i,j) ) );
    return m;
 }

} // end anonymous namespace


void Integral_dNT_K_dN_Test::run()
 {
    CuboidAgainstHexahedron();
    CuboidRotationInvariance();
    CuboidMisuse();
    CuboidOtherIntegrals();
    LocalCoordinateElementsAreRefused();
    RectangleAgainstQuadrilateral();
    RectangleMisuse();
    RectangleMassMatrix();
    RectangleOtherIntegrals();
    ElementsWithoutIntegral();
 }


void Integral_dNT_K_dN_Test::CuboidAgainstHexahedron()
 {
    LinearCuboid cuboid;
    IsoparametricLinearHexahedron hexahedron;
    const FiniteElement& analytical = cuboid;   // as the element policy calls it
    DenseMatrix<DM_MIN> A, N;

    const Vec sizes[3]  = { {1.,1.,1.}, {2.,0.5,3.}, {0.01,40.,7.} };
    const Mat frames[3] = { identity, rotation(0.7), rotation(-2.3) };
    const Mat tensors[3] = { diagonal_tensor, full_tensor, unsymmetric_tensor };

    for ( const Vec& size : sizes )
      for ( const Mat& R : frames )
        for ( const Mat& K : tensors ) {
             const array<Vec,8> X = cuboidCorners( size, R, {10.,-4.,2.5} );
             setCuboid( cuboid, X );
             setHexahedron( hexahedron, X );
             const DenseMatrix<DM3> T = tensor(K);
             analytical.Integral_dNT_K_dN( A, T );
             numericalIntegral( hexahedron, 8u, N, T );
             _test( A.Rows() == 8u && A.Cols() == 8u && N.Rows() == 8u && N.Cols() == 8u );
             const double scale = largest( N, 8u );
             for ( uint32_t i{0u}; i<8u; ++i ) {
                  double row{0.};
                  for ( uint32_t j{0u}; j<8u; ++j ) {
                       _equal( A(i,j), N(hexahedron_node[i],hexahedron_node[j]), 1e-11*scale );
                       row += A(i,j);
                    }
                  // a constant field has no gradient
                  _equal( row, 0., 1e-11*scale );
               }
             // symmetric tensors give symmetric matrices
             if ( &K != &tensors[2] )
               for ( uint32_t i{0u}; i<8u; ++i )
                 for ( uint32_t j{0u}; j<i; ++j ) _equal( A(i,j), A(j,i), 1e-12*scale );
             // a linear field u = g.x has the energy g.Kg times the volume
             const Vec g{ 0.3, -1.1, 0.6 };
             double energy{0.};
             for ( uint32_t i{0u}; i<8u; ++i )
               for ( uint32_t j{0u}; j<8u; ++j )
                 energy += ( g[0]*X[i][0] + g[1]*X[i][1] + g[2]*X[i][2] ) * A(i,j) * ( g[0]*X[j][0] + g[1]*X[j][1] + g[2]*X[j][2] );
             const Vec Kg = apply( K, g );
             const double expected = ( g[0]*Kg[0] + g[1]*Kg[1] + g[2]*Kg[2] ) * size[0]*size[1]*size[2];
             _equal( energy, expected, 1e-7*fabs(expected) ); // limited by cancellation between the node values
          }
 }


void Integral_dNT_K_dN_Test::CuboidRotationInvariance()
 {
    LinearCuboid cuboid;
    DenseMatrix<DM_MIN> A, B;
    const Vec size{ 2., 0.5, 3. };
    setCuboid( cuboid, cuboidCorners( size, identity, {0.,0.,0.} ) );
    cuboid.Integral_dNT_K_dN( A, tensor(full_tensor) );
    const Mat R = rotation(1.9);
    setCuboid( cuboid, cuboidCorners( size, R, {5.,6.,7.} ) );
    cuboid.Integral_dNT_K_dN( B, tensor( rotated( full_tensor, R ) ) );
    const double scale = largest( A, 8u );
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) _equal( A(i,j), B(i,j), 1e-12*scale );
    // the identity tensor gives the integral of grad N . grad N
    cuboid.Integral_dNT_K_dN( A, tensor(identity) );
    cuboid.IntegraldNdN( B );
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) _equal( A(i,j), B(i,j), 1e-12*scale );
 }


void Integral_dNT_K_dN_Test::CuboidMisuse()
 {
    LinearCuboid cuboid;
    DenseMatrix<DM_MIN> A;
    const DenseMatrix<DM3> T = tensor(full_tensor);
    const array<Vec,8> good = cuboidCorners( {2.,0.5,3.}, rotation(0.4), {1.,2.,3.} );

    const auto refused = [&]( const array<Vec,8>& X ) {
        setCuboid( cuboid, X );
        try { cuboid.Integral_dNT_K_dN( A, T ); }
        catch ( const invalid_argument& ) { return true; }
        return false;
    };
    _test( !refused( good ) );

    array<Vec,8> X = good;                       // one node moved: tapered
    X[5][0] += 0.01;
    _test( refused( X ) );

    X = good;                                    // sheared: a parallelepiped
    for ( uint32_t i{0u}; i<8u; ++i ) X[i][0] += 0.05 * good[i][1];
    _test( refused( X ) );

    X = good;                                    // inverted: two opposite faces exchanged
    for ( uint32_t i{0u}; i<4u; ++i ) swap( X[i], X[i+4u] );
    _test( refused( X ) );

    for ( uint32_t i{0u}; i<8u; ++i ) X[i] = good[3]; // no extent
    _test( refused( X ) );

    // the other methods refuse the same elements
    X = good;
    X[5][0] += 0.01;
    setCuboid( cuboid, X );
    bool thrown{false};
    try { cuboid.Volume(); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
    thrown = false;
    try { cuboid.IntegralNN( A ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );

    // the tensor must be 3 x 3
    setCuboid( cuboid, good );
    thrown = false;
    try { cuboid.Integral_dNT_K_dN( A, tensor( full_tensor, 2u ) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
 }


void Integral_dNT_K_dN_Test::CuboidOtherIntegrals()
 {
    LinearCuboid cuboid;
    const Vec size{ 2., 0.5, 3. };
    const Mat R = rotation(0.7);
    const array<Vec,8> X = cuboidCorners( size, R, {10.,-4.,2.5} );
    setCuboid( cuboid, X );
    const double volume = size[0]*size[1]*size[2];
    _equal( cuboid.Volume(), volume, 1e-12 );

    // interpolation functions: 1 at their own node, 0 at the others; partition of unity inside
    vector<double> N(8);
    for ( uint32_t i{0u}; i<8u; ++i ) {
         cuboid.N( N, { X[i][0], X[i][1], X[i][2] } );
         for ( uint32_t j{0u}; j<8u; ++j ) _equal( N[j], ( i == j ? 1. : 0. ), 1e-12 );
      }
    const Vec p = apply( R, { 0.3*size[0], 0.8*size[1], 0.45*size[2] } );
    const vector<double> point{ p[0]+10., p[1]-4., p[2]+2.5 };
    cuboid.N( N, point );
    double sum{0.};
    Vec interpolated{};
    for ( uint32_t j{0u}; j<8u; ++j ) {
         sum += N[j];
         for ( uint32_t c{0u}; c<3u; ++c ) interpolated[c] += N[j] * X[j][c];
      }
    _equal( sum, 1., 1e-12 );
    for ( uint32_t c{0u}; c<3u; ++c ) _equal( interpolated[c], point[c], 1e-11 );
    cuboid.N_AtBaryCenter( N );
    for ( uint32_t j{0u}; j<8u; ++j ) _equal( N[j], 0.125, 1e-14 );

    // derivatives against central differences of the interpolation functions
    DenseMatrix<DM_MIN> B;
    cuboid.dN_At( B, point );
    _test( B.Rows() == 3u && B.Cols() == 8u );
    const double h{1e-5};
    vector<double> Np(8), Nm(8);
    for ( uint32_t c{0u}; c<3u; ++c ) {
         vector<double> xp = point, xm = point;
         xp[c] += h; xm[c] -= h;
         cuboid.N( Np, xp );
         cuboid.N( Nm, xm );
         for ( uint32_t j{0u}; j<8u; ++j ) _equal( B(c,j), ( Np[j] - Nm[j] ) / ( 2.*h ), 1e-8 );
      }
    // at the barycentre and at a node; both return the volume
    DenseMatrix<DM_MIN> C;
    const Vec centre = apply( R, { 0.5*size[0], 0.5*size[1], 0.5*size[2] } );
    cuboid.dN_At( B, { centre[0]+10., centre[1]-4., centre[2]+2.5 } );
    _equal( cuboid.dN_AtBarycenter( C ), volume, 1e-12 );
    for ( uint32_t c{0u}; c<3u; ++c )
      for ( uint32_t j{0u}; j<8u; ++j ) _equal( C(c,j), B(c,j), 1e-12 );
    cuboid.dN_At( B, { X[6][0], X[6][1], X[6][2] } );
    _equal( cuboid.dN_AtNode( C, 6u ), volume, 1e-12 );
    for ( uint32_t c{0u}; c<3u; ++c )
      for ( uint32_t j{0u}; j<8u; ++j ) _equal( C(c,j), B(c,j), 1e-12 );

    // mass matrix: entries add up to the volume; the same as for the cuboid before rotation
    DenseMatrix<DM_MIN> M, M0;
    cuboid.IntegralNN( M );
    sum = 0.;
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) sum += M(i,j);
    _equal( sum, volume, 1e-12 );
    _equal( M(3,3), volume/27., 1e-13 );
    _equal( M(3,2), volume/54., 1e-13 );   // nodes on one edge
    _equal( M(3,6), volume/108., 1e-13 );  // across a face
    _equal( M(3,5), volume/216., 1e-13 );  // across the element
    setCuboid( cuboid, cuboidCorners( size, identity, {0.,0.,0.} ) );
    cuboid.IntegralNN( M0 );
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) _equal( M(i,j), M0(i,j), 1e-13 );

    // edge lengths and outward face normals follow the rotation
    setCuboid( cuboid, X );
    vector<double> lengths;
    cuboid.EdgeLengths( lengths );
    _test( lengths.size() == 12u );
    vector<uint32_t> ids;
    for ( uint32_t s{0u}; s<12u; ++s ) {
         cuboid.NodesOfSegment( s, ids );
         double l2{0.};
         for ( uint32_t c{0u}; c<3u; ++c ) l2 += ( X[ids[0]][c] - X[ids[1]][c] ) * ( X[ids[0]][c] - X[ids[1]][c] );
         _equal( lengths[s], sqrt(l2), 1e-12 );
      }
    const Vec middle{ centre[0]+10., centre[1]-4., centre[2]+2.5 };
    vector<double> normal;
    for ( uint32_t f{0u}; f<6u; ++f ) {
         cuboid.UnitNormalToFace( f, normal );
         const vector<uint32_t> face = cuboid.NodesOfFace(f);
         _test( face.size() == 4u );
         // normal to both diagonals of the face, pointing away from the centre
         double d1{0.}, d2{0.}, out{0.};
         for ( uint32_t c{0u}; c<3u; ++c ) {
              d1  += normal[c] * ( X[face[2]][c] - X[face[0]][c] );
              d2  += normal[c] * ( X[face[3]][c] - X[face[1]][c] );
              out += normal[c] * ( X[face[0]][c] - middle[c] );
           }
         _equal( d1, 0., 1e-12 );
         _equal( d2, 0., 1e-12 );
         _test( out > 0. );
      }
 }


void Integral_dNT_K_dN_Test::LocalCoordinateElementsAreRefused()
 {
    // elements that use local coordinates are not integrated through this method, so that the analytically
    // integrated family and the numerically integrated one cannot be mixed by accident
    IsoparametricLinearHexahedron hexahedron;
    IsoparametricLinearQuadrilateral quadrilateral( 2U );
    setHexahedron( hexahedron, cuboidCorners( {2.,1.,1.5}, identity, {0.,0.,0.} ) );
    const double X[4][2] = { {0.,0.}, {2.,0.}, {2.,1.}, {0.,1.} };
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t d{0u}; d<2u; ++d ) quadrilateral.XYZ( i, d, X[i][d] );
    DenseMatrix<DM_MIN> M;
    bool thrown{false};
    try { static_cast<const FiniteElement&>(hexahedron).Integral_dNT_K_dN( M, tensor(full_tensor) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
    thrown = false;
    try { static_cast<const FiniteElement&>(quadrilateral).Integral_dNT_K_dN( M, tensor( full_tensor, 2u ) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
 }


void Integral_dNT_K_dN_Test::RectangleAgainstQuadrilateral()
 {
    DenseMatrix<DM_MIN> A, N;
    // 2D: sizes and in-plane rotations
    for ( const double angle : { 0., 0.6, -2.1 } )
      for ( const auto& size : { array<double,2>{1.,1.}, array<double,2>{2.,0.5}, array<double,2>{0.02,30.} } ) {
           LinearRectangle rectangle( 2U );
           IsoparametricLinearQuadrilateral quadrilateral( 2U );
           const FiniteElement& analytical = rectangle;
           const double c = cos(angle), s = sin(angle);
           const double local[4][2] = { {0.,0.}, {size[0],0.}, {size[0],size[1]}, {0.,size[1]} };
           double X[4][2];
           for ( uint32_t i{0u}; i<4u; ++i ) {
                X[i][0] = 3. + c*local[i][0] - s*local[i][1];
                X[i][1] = -1. + s*local[i][0] + c*local[i][1];
                for ( uint32_t d{0u}; d<2u; ++d ) { rectangle.XYZ( i, d, X[i][d] ); quadrilateral.XYZ( i, d, X[i][d] ); }
             }
           for ( const Mat& K : { diagonal_tensor, full_tensor, unsymmetric_tensor } ) {
                const DenseMatrix<DM3> T = tensor( K, 2u );
                analytical.Integral_dNT_K_dN( A, T );
                numericalIntegral( quadrilateral, 4u, N, T );
                _test( A.Rows() == 4u && A.Cols() == 4u );
                const double scale = largest( N, 4u );
                for ( uint32_t i{0u}; i<4u; ++i ) {
                     double row{0.};
                     for ( uint32_t j{0u}; j<4u; ++j ) {
                          _equal( A(i,j), N(i,j), 1e-11*scale );
                          row += A(i,j);
                       }
                     _equal( row, 0., 1e-11*scale );
                  }
                // energy of a linear field
                const double g[2] = { 0.3, -1.1 };
                double energy{0.};
                for ( uint32_t i{0u}; i<4u; ++i )
                  for ( uint32_t j{0u}; j<4u; ++j )
                    energy += ( g[0]*X[i][0] + g[1]*X[i][1] ) * A(i,j) * ( g[0]*X[j][0] + g[1]*X[j][1] );
                const double expected = ( g[0]*( K[0][0]*g[0] + K[0][1]*g[1] ) + g[1]*( K[1][0]*g[0] + K[1][1]*g[1] ) ) * size[0]*size[1];
                _equal( energy, expected, 1e-7*fabs(expected) ); // limited by cancellation between the node values
             }
        }

    // a rectangle in a plane in 3D: the same matrix as in 2D when rectangle and tensor are rotated together
    LinearRectangle flat( 2U ), tilted( 3U );
    const double local[4][2] = { {0.,0.}, {2.,0.}, {2.,0.5}, {0.,0.5} };
    const Mat R = rotation(1.2);
    Mat K2{};
    for ( uint32_t i{0u}; i<2u; ++i )
      for ( uint32_t j{0u}; j<2u; ++j ) K2[i][j] = full_tensor[i][j];
    K2[2][2] = 1.; // the tensor of the flat problem, extended across the plane
    for ( uint32_t i{0u}; i<4u; ++i ) {
         flat.XYZ( i, 0u, local[i][0] ); flat.XYZ( i, 1u, local[i][1] );
         const Vec x = apply( R, { local[i][0], local[i][1], 0. } );
         for ( uint32_t c{0u}; c<3u; ++c ) tilted.XYZ( i, c, x[c] + 4. );
      }
    flat.Integral_dNT_K_dN( A, tensor( K2, 2u ) );
    tilted.Integral_dNT_K_dN( N, tensor( rotated( K2, R ) ) );
    const double scale = largest( A, 4u );
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t j{0u}; j<4u; ++j ) _equal( A(i,j), N(i,j), 1e-12*scale );
 }


void Integral_dNT_K_dN_Test::RectangleMisuse()
 {
    LinearRectangle rectangle( 2U );
    DenseMatrix<DM_MIN> A;
    const DenseMatrix<DM3> T = tensor( full_tensor, 2u );
    const auto refused = [&]( const double X[4][2] ) {
        for ( uint32_t i{0u}; i<4u; ++i )
          for ( uint32_t d{0u}; d<2u; ++d ) rectangle.XYZ( i, d, X[i][d] );
        try { rectangle.Integral_dNT_K_dN( A, T ); }
        catch ( const invalid_argument& ) { return true; }
        return false;
    };
    const double good[4][2]      = { {0.,0.}, {2.,0.}, {2.,1.}, {0.,1.} };
    const double sheared[4][2]   = { {0.,0.}, {2.,0.}, {2.3,1.}, {0.3,1.} };
    const double trapezium[4][2] = { {0.,0.}, {2.,0.}, {1.8,1.}, {0.,1.} };
    const double collapsed[4][2] = { {0.,0.}, {0.,0.}, {0.,1.}, {0.,1.} };
    _test( !refused( good ) );
    _test( refused( sheared ) );
    _test( refused( trapezium ) );
    _test( refused( collapsed ) );
    // numbered clockwise
    const double clockwise[4][2] = { {0.,0.}, {0.,1.}, {2.,1.}, {2.,0.} };
    _test( refused( clockwise ) );
    // the other methods refuse the same elements
    bool thrown{false};
    try { rectangle.Volume(); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
    vector<double> N;
    thrown = false;
    try { rectangle.N( N, {0.5,0.5} ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
 }


void Integral_dNT_K_dN_Test::RectangleMassMatrix()
 {
    LinearRectangle rectangle( 2U );
    const double X[4][2] = { {1.,2.}, {3.,2.}, {3.,2.5}, {1.,2.5} };
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t d{0u}; d<2u; ++d ) rectangle.XYZ( i, d, X[i][d] );
    DenseMatrix<DM_MIN> M(4,4);
    rectangle.IntegralNN( M );
    const double area{1.};
    double sum{0.};
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t j{0u}; j<4u; ++j ) {
           _test( M(i,j) > 0. );
           sum += M(i,j);
        }
    _equal( sum, area, 1e-13 );
    _equal( M(0,0), area/9., 1e-14 );
    _equal( M(0,1), area/18., 1e-14 );
    _equal( M(0,2), area/36., 1e-14 );
 }


void Integral_dNT_K_dN_Test::RectangleOtherIntegrals()
 {
    const double size[2] = { 2., 0.5 }, area{1.};
    const double local[4][2] = { {0.,0.}, {size[0],0.}, {size[0],size[1]}, {0.,size[1]} };
    const Mat R = rotation(1.2);
    // the same rectangle rotated in 2D, and tilted in 3D
    for ( const uint32_t dim : { 2u, 3u } ) {
         LinearRectangle rectangle( dim );
         const Vec shift{ 4., -2., 1. };
         array<Vec,4> X{};
         const Vec e0 = dim == 2u ? Vec{ cos(0.6), sin(0.6), 0. } : apply( R, {1.,0.,0.} );
         const Vec e1 = dim == 2u ? Vec{ -sin(0.6), cos(0.6), 0. } : apply( R, {0.,1.,0.} );
         for ( uint32_t i{0u}; i<4u; ++i )
           for ( uint32_t c{0u}; c<dim; ++c ) {
                X[i][c] = shift[c] + local[i][0]*e0[c] + local[i][1]*e1[c];
                rectangle.XYZ( i, c, X[i][c] );
             }
         _equal( rectangle.Volume(), area, 1e-13 );
         vector<double> lengths;
         rectangle.EdgeLengths( lengths );
         _test( lengths.size() == 4u );
         _equal( lengths[0], size[0], 1e-13 ); _equal( lengths[1], size[1], 1e-13 );
         _equal( lengths[2], size[0], 1e-13 ); _equal( lengths[3], size[1], 1e-13 );

         // interpolation functions
         vector<double> N;
         for ( uint32_t i{0u}; i<4u; ++i ) {
              rectangle.N( N, vector<double>( X[i].begin(), X[i].begin()+dim ) );
              for ( uint32_t j{0u}; j<4u; ++j ) _equal( N[j], ( i == j ? 1. : 0. ), 1e-12 );
           }
         vector<double> point(dim);
         for ( uint32_t c{0u}; c<dim; ++c ) point[c] = shift[c] + 0.3*size[0]*e0[c] + 0.8*size[1]*e1[c];
         rectangle.N( N, point );
         double sum{0.};
         Vec interpolated{};
         for ( uint32_t j{0u}; j<4u; ++j ) {
              sum += N[j];
              for ( uint32_t c{0u}; c<dim; ++c ) interpolated[c] += N[j] * X[j][c];
           }
         _equal( sum, 1., 1e-12 );
         for ( uint32_t c{0u}; c<dim; ++c ) _equal( interpolated[c], point[c], 1e-12 );
         rectangle.N_AtBaryCenter( N );
         for ( uint32_t j{0u}; j<4u; ++j ) _equal( N[j], 0.25, 1e-14 );

         // derivatives: along the two edges against central differences, none across the plane
         DenseMatrix<DM_MIN> B, C;
         _equal( rectangle.dN_At( B, point ), area, 1e-13 );
         _test( B.Rows() == dim && B.Cols() == 4u );
         const double h{1e-5};
         vector<double> Np, Nm;
         for ( const Vec& e : { e0, e1 } ) {
              vector<double> xp = point, xm = point;
              for ( uint32_t c{0u}; c<dim; ++c ) { xp[c] += h*e[c]; xm[c] -= h*e[c]; }
              rectangle.N( Np, xp );
              rectangle.N( Nm, xm );
              for ( uint32_t j{0u}; j<4u; ++j ) {
                   double directional{0.};
                   for ( uint32_t c{0u}; c<dim; ++c ) directional += B(c,j) * e[c];
                   _equal( directional, ( Np[j] - Nm[j] ) / ( 2.*h ), 1e-8 );
                }
           }
         if ( dim == 3u ) {
              const Vec n = apply( R, {0.,0.,1.} );
              for ( uint32_t j{0u}; j<4u; ++j ) _equal( B(0,j)*n[0] + B(1,j)*n[1] + B(2,j)*n[2], 0., 1e-12 );
           }
         // dN() and dN_AtBarycenter() are the derivatives at the barycentre
         vector<double> centre(dim);
         for ( uint32_t c{0u}; c<dim; ++c ) centre[c] = shift[c] + 0.5*size[0]*e0[c] + 0.5*size[1]*e1[c];
         rectangle.dN_At( B, centre );
         _equal( rectangle.dN_AtBarycenter( C ), area, 1e-13 );
         for ( uint32_t c{0u}; c<dim; ++c )
           for ( uint32_t j{0u}; j<4u; ++j ) _equal( C(c,j), B(c,j), 1e-12 );
         rectangle.dN( C );
         for ( uint32_t c{0u}; c<dim; ++c )
           for ( uint32_t j{0u}; j<4u; ++j ) _equal( C(c,j), B(c,j), 1e-12 );
         rectangle.dN_At( B, vector<double>( X[2].begin(), X[2].begin()+dim ) );
         _equal( rectangle.dN_AtNode( C, 2u ), area, 1e-13 );
         for ( uint32_t c{0u}; c<dim; ++c )
           for ( uint32_t j{0u}; j<4u; ++j ) _equal( C(c,j), B(c,j), 1e-12 );

         // mass matrix of the rotated element, and the integral of grad N . grad N
         DenseMatrix<DM_MIN> M, S;
         rectangle.IntegralNN( M );
         sum = 0.;
         for ( uint32_t i{0u}; i<4u; ++i )
           for ( uint32_t j{0u}; j<4u; ++j ) sum += M(i,j);
         _equal( sum, area, 1e-13 );
         _equal( M(0,0), area/9., 1e-14 ); _equal( M(0,1), area/18., 1e-14 ); _equal( M(0,2), area/36., 1e-14 );
         rectangle.IntegraldNdN( S );
         rectangle.Integral_dNT_K_dN( M, tensor( identity, dim ) );
         for ( uint32_t i{0u}; i<4u; ++i )
           for ( uint32_t j{0u}; j<4u; ++j ) _equal( S(i,j), M(i,j), 1e-12 );
      }
 }


void Integral_dNT_K_dN_Test::ElementsWithoutIntegral()
 {
    // analytically integrated elements other than cuboid and rectangle have no implementation
    LinearTriangle triangle;
    const FiniteElement& fe = triangle;
    DenseMatrix<DM_MIN> A;
    bool thrown{false};
    try { fe.Integral_dNT_K_dN( A, tensor( full_tensor, 2u ) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
 }

} // end namespace csmp
