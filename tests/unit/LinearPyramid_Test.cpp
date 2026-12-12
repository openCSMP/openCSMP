// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "LinearPyramid_Test.h"
#include "DenseMatrix.h"
#include "FiniteElement.h"
#include "IsoparametricLinearPyramid.h"
#include "LinearPyramid.h"
#include "LinearRectangle.h"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

namespace csmp {

namespace {

using Vec = array<double,3>;
using Mat = array<Vec,3>;
using Nodes = array<Vec,5>;

Vec operator+( const Vec& a, const Vec& b ) { return { a[0]+b[0], a[1]+b[1], a[2]+b[2] }; }
Vec operator-( const Vec& a, const Vec& b ) { return { a[0]-b[0], a[1]-b[1], a[2]-b[2] }; }
Vec operator*( double s, const Vec& a ) { return { s*a[0], s*a[1], s*a[2] }; }
double dot( const Vec& a, const Vec& b ) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
Vec cross( const Vec& a, const Vec& b ) { return { a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0] }; }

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
constexpr Mat full_tensor{{ {3.,0.4,-0.7}, {0.4,0.5,0.2}, {-0.7,0.2,7.} }};
constexpr Mat unsymmetric_tensor{{ {3.,0.4,-0.7}, {0.1,0.5,0.2}, {0.3,-0.6,7.} }};

Vec apply( const Mat& R, const Vec& x ) { return { dot(R[0],x), dot(R[1],x), dot(R[2],x) }; }

Mat rotated( const Mat& K, const Mat& R ) // R K R^T
 {
    Mat T{};
    for ( uint32_t i{0u}; i<3u; ++i )
      for ( uint32_t j{0u}; j<3u; ++j )
        for ( uint32_t a{0u}; a<3u; ++a )
          for ( uint32_t b{0u}; b<3u; ++b ) T[i][j] += R[i][a] * K[a][b] * R[j][b];
    return T;
 }

DenseMatrix<DM3> tensor( const Mat& K, uint32_t dim=3u )
 {
    DenseMatrix<DM3> T(dim,dim);
    for ( uint32_t i{0u}; i<dim; ++i )
      for ( uint32_t j{0u}; j<dim; ++j ) T(i,j) = K[i][j];
    return T;
 }

/// pyramid with base edges a and b from node 0 and the apex at the base centre plus c, rotated and shifted
Nodes pyramid( const Vec& a, const Vec& b, const Vec& c, const Mat& R, const Vec& shift )
 {
    const Vec centre = 0.5 * ( a + b );
    const Nodes local{ Vec{0.,0.,0.}, a, a + b, b, centre + c };
    Nodes X;
    for ( uint32_t i{0u}; i<5u; ++i ) X[i] = apply( R, local[i] ) + shift;
    return X;
 }

/// the reference pyramid itself
constexpr Nodes reference{ Vec{-1.,-1.,0.}, Vec{1.,-1.,0.}, Vec{1.,1.,0.}, Vec{-1.,1.,0.}, Vec{0.,0.,1.} };

template<class ELEMENT>
void set( ELEMENT& fe, const Nodes& X )
 {
    for ( uint32_t i{0u}; i<5u; ++i )
      for ( uint32_t c{0u}; c<3u; ++c ) fe.XYZ( i, c, X[i][c] );
 }

/// the pyramids of the tests: the reference element, a rectangular base with the apex above its centre,
/// and a parallelogram base with the apex well to one side, rotated
vector<Nodes> testPyramids()
 {
    return { reference,
             pyramid( {2.,0.,0.}, {0.,0.5,0.}, {0.,0.,3.}, identity, {0.,0.,0.} ),
             pyramid( {2.,0.,0.}, {0.3,0.8,0.}, {0.9,-0.4,1.5}, rotation(0.7), {10.,-4.,2.5} ),
             pyramid( {0.02,0.,0.}, {0.,30.,0.}, {0.,5.,4.}, rotation(-2.3), {1.,2.,3.} ) };
 }

/// global point of a pyramid from reference coordinates
Vec point( const Nodes& X, double r, double s, double t )
 {
    const Vec centre = 0.25 * ( X[0] + X[1] + X[2] + X[3] );
    return centre + 0.5*r * ( X[1] - X[0] ) + 0.5*s * ( X[3] - X[0] ) + t * ( X[4] - centre );
 }

double volume( const Nodes& X )
 {
    const Vec centre = 0.25 * ( X[0] + X[1] + X[2] + X[3] );
    return dot( cross( X[1] - X[0], X[3] - X[0] ), X[4] - centre ) / 3.;
 }

vector<double> vec( const Vec& x ) { return { x[0], x[1], x[2] }; }

/// 4-point Gauss-Legendre rule on [-1,1]
constexpr double gauss_x[4] = { -0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526 };
constexpr double gauss_w[4] = {  0.3478548451374538,  0.6521451548625461, 0.6521451548625461, 0.3478548451374538 };

/**
Numerical integration over the pyramid in the collapsed coordinates r = u(1-t), s = v(1-t): in (u,v,t) the
integrands of the element matrices are polynomials, which the 4 x 4 x 4 Gauss rule integrates exactly.
Calls f( global point, weight ).
*/
template<class F>
void integrate( const Nodes& X, F f )
 {
    const double detJ = 0.75 * volume(X);
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t j{0u}; j<4u; ++j )
        for ( uint32_t k{0u}; k<4u; ++k ) {
             const double t = 0.5 * ( gauss_x[k] + 1. ), h = 1. - t;
             f( point( X, gauss_x[i]*h, gauss_x[j]*h, t ), gauss_w[i] * gauss_w[j] * 0.5*gauss_w[k] * h*h * detJ );
          }
 }

} // end anonymous namespace


void LinearPyramid_Test::run()
 {
    TypeAndTopology();
    InterpolationFunctions();
    TracesOnFaces();
    Derivatives();
    ElementMatrices();
    RotationInvariance();
    Misuse();
 }


void LinearPyramid_Test::TypeAndTopology()
 {
    LinearPyramid pyramid;
    IsoparametricLinearPyramid isoparametric;
    _test( pyramid.ElementType() == LINEAR_PYRAMID );
    _test( !pyramid.UsesLocalCoordinates() );
    _test( !pyramid.Isoparametric() );
    _test( pyramid.Nodes() == 5u );
    _test( pyramid.CornerNodes() == 5u );
    _test( pyramid.MidSideNodes() == 0u );
    _test( pyramid.IntegrationPoints() == 0u );
    // the type is known to the parsing functions
    _test( parseFiniteElementType( string("LINEAR_PYRAMID") ) == LINEAR_PYRAMID );
    _test( string( parseFiniteElementType( LINEAR_PYRAMID ) ) == "LINEAR_PYRAMID" );
    _test( parseFiniteElementDimension( LINEAR_PYRAMID ) == VOLUME );
    _test( parseFiniteElementTypeEnum( static_cast<int8_t>(LINEAR_PYRAMID) ) == LINEAR_PYRAMID );
    // the types that existed before keep their numbers
    _test( static_cast<int>(LINEAR_PYRAMID) == static_cast<int>(EXPERIMENTAL_ELEMENT) + 1 );

    // faces, segments and connectivity as in the isoparametric pyramid
    vector<uint32_t> a, b;
    for ( uint32_t s{0u}; s<8u; ++s ) {
         pyramid.NodesOfSegment( s, a );
         isoparametric.NodesOfSegment( s, b );
         _test( a == b );
      }
    for ( uint32_t f{0u}; f<5u; ++f ) {
         _test( pyramid.NodesOfFace(f) == isoparametric.NodesOfFace(f) );
         _test( pyramid.NodesPerFace(f) == isoparametric.NodesPerFace(f) );
         _test( pyramid.CornerNodesOfFace(f).size() == pyramid.NodesPerFace(f) );
         _test( pyramid.ElementTypeOfFace(f) == ( f == 4u ? LINEAR_RECTANGLE : LINEAR_TRIANGLE3D ) );
      }
    for ( uint32_t n{0u}; n<5u; ++n ) _test( pyramid.NodesConnectedTo(n) == isoparametric.NodesConnectedTo(n) );

    for ( const Nodes& X : testPyramids() ) {
         set( pyramid, X );
         _equal( pyramid.Volume(), volume(X), 1e-12*volume(X) );
         vector<double> lengths;
         pyramid.EdgeLengths( lengths );
         _test( lengths.size() == 8u );
         for ( uint32_t s{0u}; s<8u; ++s ) {
              pyramid.NodesOfSegment( s, a );
              const Vec d = X[a[1]] - X[a[0]];
              _equal( lengths[s], sqrt( dot(d,d) ), 1e-12*lengths[s] );
           }
         // unit normals of the faces: normal to the face, pointing away from the centre of volume
         const Vec centre = point( X, 0., 0., 0.25 );
         vector<double> n;
         for ( uint32_t f{0u}; f<5u; ++f ) {
              pyramid.UnitNormalToFace( f, n );
              const Vec normal{ n[0], n[1], n[2] };
              _equal( dot(normal,normal), 1., 1e-12 );
              const vector<uint32_t> ids = pyramid.NodesOfFace(f);
              const double size = sqrt( dot( X[ids[1]]-X[ids[0]], X[ids[1]]-X[ids[0]] ) );
              for ( uint32_t k{1u}; k<ids.size(); ++k ) _equal( dot( normal, X[ids[k]] - X[ids[0]] ) / size, 0., 1e-9 );
              _test( dot( normal, X[ids[0]] - centre ) > 0. );
           }
      }
 }


void LinearPyramid_Test::InterpolationFunctions()
 {
    LinearPyramid pyramid;
    IsoparametricLinearPyramid isoparametric;
    vector<double> N, Nref;
    const double points[6][3] = { {0.,0.,0.25}, {0.3,-0.2,0.4}, {-0.55,0.1,0.3}, {0.05,0.05,0.9}, {0.9,-0.9,0.05}, {-0.2,0.6,0.}} ;

    for ( const Nodes& X : testPyramids() ) {
         set( pyramid, X );
         // the functions of IsoparametricLinearPyramid at the same reference coordinates
         for ( const auto& p : points ) {
              pyramid.N( N, vec( point( X, p[0], p[1], p[2] ) ) );
              isoparametric.Nrst( p[0], p[1], p[2], Nref );
              _test( N.size() == 5u );
              double sum{0.};
              Vec interpolated{};
              for ( uint32_t k{0u}; k<5u; ++k ) {
                   _equal( N[k], Nref[k], 1e-12 );
                   sum += N[k];
                   interpolated = interpolated + N[k] * X[k];
                }
              _equal( sum, 1., 1e-13 );
              // linear fields are reproduced, here the coordinates themselves
              const Vec x = point( X, p[0], p[1], p[2] );
              const double size = sqrt( dot( X[2]-X[0], X[2]-X[0] ) );
              for ( uint32_t c{0u}; c<3u; ++c ) _equal( interpolated[c] / size, x[c] / size, 1e-11 );
           }
         // 1 at their own node, 0 at the others, including the apex
         for ( uint32_t i{0u}; i<5u; ++i ) {
              pyramid.N( N, vec( X[i] ) );
              for ( uint32_t k{0u}; k<5u; ++k ) _equal( N[k], ( i == k ? 1. : 0. ), 1e-11 );
           }
         pyramid.N_AtBaryCenter( N );
         pyramid.N( Nref, vec( point( X, 0., 0., 0.25 ) ) );
         for ( uint32_t k{0u}; k<5u; ++k ) _equal( N[k], Nref[k], 1e-12 );
      }
 }


void LinearPyramid_Test::TracesOnFaces()
 {
    LinearPyramid pyramid;
    vector<double> N, Nface;

    // base: the bilinear functions of LinearRectangle, i.e. of a face of LinearCuboid
    const Nodes X = csmp::pyramid( {2.,0.,0.}, {0.,0.5,0.}, {0.3,-0.2,3.}, rotation(0.7), {10.,-4.,2.5} );
    set( pyramid, X );
    LinearRectangle rectangle( 3U );
    for ( uint32_t i{0u}; i<4u; ++i )
      for ( uint32_t c{0u}; c<3u; ++c ) rectangle.XYZ( i, c, X[i][c] );
    for ( const auto& p : { array<double,2>{0.,0.}, array<double,2>{0.4,-0.7}, array<double,2>{-0.9,0.2}, array<double,2>{1.,0.3} } ) {
         const vector<double> x = vec( point( X, p[0], p[1], 0. ) );
         pyramid.N( N, x );
         rectangle.N( Nface, x );
         for ( uint32_t k{0u}; k<4u; ++k ) _equal( N[k], Nface[k], 1e-12 );
         _equal( N[4], 0., 1e-12 );
      }

    // triangular faces: linear, the nodes off the face do not contribute
    for ( const Nodes& Y : testPyramids() ) {
         set( pyramid, Y );
         for ( uint32_t f{0u}; f<4u; ++f ) {
              const vector<uint32_t> ids = pyramid.NodesOfFace(f);
              const double l[3] = { 0.2, 0.5, 0.3 }; // barycentric coordinates in the face
              const Vec x = l[0]*Y[ids[0]] + l[1]*Y[ids[1]] + l[2]*Y[ids[2]];
              pyramid.N( N, vec(x) );
              for ( uint32_t k{0u}; k<3u; ++k ) _equal( N[ids[k]], l[k], 1e-10 );
              for ( uint32_t n{0u}; n<5u; ++n )
                if ( n != ids[0] && n != ids[1] && n != ids[2] ) _equal( N[n], 0., 1e-10 );
           }
      }
 }


void LinearPyramid_Test::Derivatives()
 {
    LinearPyramid pyramid;
    DenseMatrix<DM_MIN> B, C;
    vector<double> Np, Nm;
    const double points[4][3] = { {0.,0.,0.25}, {0.3,-0.2,0.4}, {-0.55,0.1,0.3}, {0.1,0.2,0.05} };

    for ( const Nodes& X : testPyramids() ) {
         set( pyramid, X );
         const double size = cbrt( volume(X) );
         for ( const auto& p : points ) {
              const Vec x = point( X, p[0], p[1], p[2] );
              _equal( pyramid.dN_At( B, vec(x) ), volume(X), 1e-12*volume(X) );
              _test( B.Rows() == 3u && B.Cols() == 5u );
              // central differences of the interpolation functions
              const double h = 1e-6 * size;
              for ( uint32_t c{0u}; c<3u; ++c ) {
                   Vec xp = x, xm = x;
                   xp[c] += h; xm[c] -= h;
                   pyramid.N( Np, vec(xp) );
                   pyramid.N( Nm, vec(xm) );
                   for ( uint32_t k{0u}; k<5u; ++k ) _equal( B(c,k) * size, ( Np[k] - Nm[k] ) / ( 2.*h ) * size, 2e-5 );
                }
              // the gradient of a linear field u = g.x is g; a constant field has none
              const Vec g{ 0.3, -1.1, 0.6 };
              for ( uint32_t c{0u}; c<3u; ++c ) {
                   double gradient{0.}, sum{0.};
                   for ( uint32_t k{0u}; k<5u; ++k ) { gradient += B(c,k) * dot( g, X[k] ); sum += B(c,k); }
                   _equal( gradient, g[c], 1e-9 );
                   _equal( sum * size, 0., 1e-10 );
                }
           }
         // at the centre of volume and at the nodes
         pyramid.dN_At( B, vec( point( X, 0., 0., 0.25 ) ) );
         _equal( pyramid.dN_AtBarycenter( C ), volume(X), 1e-12*volume(X) );
         for ( uint32_t c{0u}; c<3u; ++c )
           for ( uint32_t k{0u}; k<5u; ++k ) _equal( C(c,k) * size, B(c,k) * size, 1e-10 );
         pyramid.dN( C );
         for ( uint32_t c{0u}; c<3u; ++c )
           for ( uint32_t k{0u}; k<5u; ++k ) _equal( C(c,k) * size, B(c,k) * size, 1e-10 );
         for ( uint32_t node{0u}; node<5u; ++node ) {
              pyramid.dN_At( B, vec( X[node] ) );
              pyramid.dN_AtNode( C, node );
              for ( uint32_t c{0u}; c<3u; ++c )
                for ( uint32_t k{0u}; k<5u; ++k ) _equal( C(c,k) * size, B(c,k) * size, node < 4u ? 1e-8 : 1e-6 );
           }
      }
 }


void LinearPyramid_Test::ElementMatrices()
 {
    LinearPyramid pyramid;
    const FiniteElement& fe = pyramid; // as the element policy calls it
    DenseMatrix<DM_MIN> A, B;
    vector<double> N;

    for ( const Nodes& X : testPyramids() ) {
         set( pyramid, X );
         const double V = volume(X);

         // mass matrix
         double mass[5][5] = {};
         integrate( X, [&]( const Vec& x, double w ) {
             pyramid.N( N, vec(x) );
             for ( uint32_t i{0u}; i<5u; ++i )
               for ( uint32_t j{0u}; j<5u; ++j ) mass[i][j] += w * N[i] * N[j];
         } );
         pyramid.IntegralNN( A );
         _test( A.Rows() == 5u && A.Cols() == 5u );
         double sum{0.};
         for ( uint32_t i{0u}; i<5u; ++i )
           for ( uint32_t j{0u}; j<5u; ++j ) {
                _equal( A(i,j) / V, mass[i][j] / V, 1e-12 );
                sum += A(i,j);
             }
         _equal( sum / V, 1., 1e-12 );

         // stiffness matrices
         for ( const Mat* tensor_ptr : { &identity, &full_tensor, &unsymmetric_tensor } ) {
              const Mat& K = *tensor_ptr;
              double stiffness[5][5] = {};
              integrate( X, [&]( const Vec& x, double w ) {
                  pyramid.dN_At( B, vec(x) );
                  for ( uint32_t i{0u}; i<5u; ++i )
                    for ( uint32_t j{0u}; j<5u; ++j ) {
                         double s{0.};
                         for ( uint32_t a{0u}; a<3u; ++a )
                           for ( uint32_t b{0u}; b<3u; ++b ) s += B(a,i) * K[a][b] * B(b,j);
                         stiffness[i][j] += w * s;
                      }
              } );
              fe.Integral_dNT_K_dN( A, tensor(K) );
              _test( A.Rows() == 5u && A.Cols() == 5u );
              double scale{0.};
              for ( uint32_t i{0u}; i<5u; ++i )
                for ( uint32_t j{0u}; j<5u; ++j ) scale = max( scale, fabs( stiffness[i][j] ) );
              for ( uint32_t i{0u}; i<5u; ++i ) {
                   double row{0.};
                   for ( uint32_t j{0u}; j<5u; ++j ) {
                        _equal( A(i,j) / scale, stiffness[i][j] / scale, 1e-11 );
                        row += A(i,j);
                     }
                   _equal( row / scale, 0., 1e-11 );
                   _test( A(i,i) > 0. );
                }
              if ( &K != &unsymmetric_tensor )
                for ( uint32_t i{0u}; i<5u; ++i )
                  for ( uint32_t j{0u}; j<i; ++j ) _equal( A(i,j) / scale, A(j,i) / scale, 1e-12 );
              // a linear field u = g.x has the energy g.Kg times the volume
              const Vec g{ 0.3, -1.1, 0.6 };
              double energy{0.};
              for ( uint32_t i{0u}; i<5u; ++i )
                for ( uint32_t j{0u}; j<5u; ++j ) energy += dot( g, X[i] ) * A(i,j) * dot( g, X[j] );
              const double expected = dot( g, apply( K, g ) ) * V;
              _equal( energy / expected, 1., 1e-7 ); // limited by cancellation between the node values
              // the identity tensor gives the integral of grad N . grad N
              if ( &K == &identity ) {
                   pyramid.IntegraldNdN( B );
                   for ( uint32_t i{0u}; i<5u; ++i )
                     for ( uint32_t j{0u}; j<5u; ++j ) _equal( B(i,j) / scale, A(i,j) / scale, 1e-13 );
                }
           }
      }
 }


void LinearPyramid_Test::RotationInvariance()
 {
    LinearPyramid pyramid;
    DenseMatrix<DM_MIN> A, B;
    const Vec a{2.,0.,0.}, b{0.3,0.8,0.}, c{0.9,-0.4,1.5};
    set( pyramid, csmp::pyramid( a, b, c, identity, {0.,0.,0.} ) );
    pyramid.Integral_dNT_K_dN( A, tensor(full_tensor) );
    const Mat R = rotation(1.9);
    set( pyramid, csmp::pyramid( a, b, c, R, {5.,6.,7.} ) );
    pyramid.Integral_dNT_K_dN( B, tensor( rotated( full_tensor, R ) ) );
    for ( uint32_t i{0u}; i<5u; ++i )
      for ( uint32_t j{0u}; j<5u; ++j ) _equal( A(i,j), B(i,j), 1e-12 );
    set( pyramid, csmp::pyramid( a, b, c, identity, {0.,0.,0.} ) );
    pyramid.IntegralNN( A );
    set( pyramid, csmp::pyramid( a, b, c, R, {5.,6.,7.} ) );
    pyramid.IntegralNN( B );
    for ( uint32_t i{0u}; i<5u; ++i )
      for ( uint32_t j{0u}; j<5u; ++j ) _equal( A(i,j), B(i,j), 1e-13 );
 }


void LinearPyramid_Test::Misuse()
 {
    LinearPyramid pyramid;
    DenseMatrix<DM_MIN> A;
    const DenseMatrix<DM3> T = tensor(full_tensor);
    const Nodes good = csmp::pyramid( {2.,0.,0.}, {0.3,0.8,0.}, {0.9,-0.4,1.5}, rotation(0.4), {1.,2.,3.} );

    const auto refused = [&]( const Nodes& X ) {
        set( pyramid, X );
        try { pyramid.Integral_dNT_K_dN( A, T ); }
        catch ( const invalid_argument& ) { return true; }
        return false;
    };
    _test( !refused( good ) );

    Nodes X = good;                              // base not a parallelogram
    X[2][0] += 0.01;
    _test( refused( X ) );

    X = good;                                    // inverted: apex mirrored to the other side of the base
    const Vec centre = 0.25 * ( good[0] + good[1] + good[2] + good[3] );
    X[4] = centre - ( good[4] - centre );
    _test( refused( X ) );

    X = good;                                    // no volume: apex in the plane of the base
    X[4] = centre + 0.3 * ( good[1] - good[0] );
    _test( refused( X ) );

    for ( uint32_t i{0u}; i<5u; ++i ) X[i] = good[0]; // all nodes coincide
    _test( refused( X ) );

    // the other methods refuse the same elements
    X = good;
    X[2][0] += 0.01;
    set( pyramid, X );
    bool thrown{false};
    try { pyramid.Volume(); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
    thrown = false;
    vector<double> N;
    try { pyramid.N( N, vec( good[0] ) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
    thrown = false;
    try { pyramid.IntegralNN( A ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );

    // the tensor must be 3 x 3
    set( pyramid, good );
    thrown = false;
    try { pyramid.Integral_dNT_K_dN( A, tensor( full_tensor, 2u ) ); } catch ( const invalid_argument& ) { thrown = true; }
    _test( thrown );
 }

} // end namespace csmp
