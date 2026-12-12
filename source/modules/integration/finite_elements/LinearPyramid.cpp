// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "LinearPyramid.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>

using namespace std;

namespace csmp {

namespace {

/// position of the base nodes in the reference pyramid
constexpr double corner[4][2] = { {-1.,-1.}, {1.,-1.}, {1.,1.}, {-1.,1.} };

/// below this distance from the apex, in reference coordinates, the limit along the axis is used
constexpr double apex_tolerance = 1e-12;

// The following integrals over the reference pyramid ( |r|,|s| <= 1-t, 0 <= t <= 1 ) are exact rational numbers.

/// integral of N_i N_j over the reference pyramid (volume 4/3)
constexpr double reference_mass[5][5] =
    { {    4./45.,    2./45.,    1./45.,    2./45.,    1./20. },
      {    2./45.,    4./45.,    2./45.,    1./45.,    1./20. },
      {    1./45.,    2./45.,    4./45.,    2./45.,    1./20. },
      {    2./45.,    1./45.,    2./45.,    4./45.,    1./20. },
      {    1./20.,    1./20.,    1./20.,    1./20.,    2./15. } };

/// integrals of dN_i/da dN_j/db over the reference pyramid, a and b in (r,s,t); [a][b][i][j]
constexpr double reference_stiffness[3][3][5][5] = {
  {
    // d/dr, d/dr
    { {     1./9.,    -1./9.,   -1./18.,    1./18.,        0. },
      {    -1./9.,     1./9.,    1./18.,   -1./18.,        0. },
      {   -1./18.,    1./18.,     1./9.,    -1./9.,        0. },
      {    1./18.,   -1./18.,    -1./9.,     1./9.,        0. },
      {        0.,        0.,        0.,        0.,        0. } },
    // d/dr, d/ds
    { {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {   -1./12.,   -1./12.,    1./12.,    1./12.,        0. },
      {   -1./12.,   -1./12.,    1./12.,    1./12.,        0. },
      {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {        0.,        0.,        0.,        0.,        0. } },
    // d/dr, d/dt
    { {    1./12.,    1./12.,    1./12.,    1./12.,    -1./3. },
      {   -1./12.,   -1./12.,   -1./12.,   -1./12.,     1./3. },
      {   -1./12.,   -1./12.,   -1./12.,   -1./12.,     1./3. },
      {    1./12.,    1./12.,    1./12.,    1./12.,    -1./3. },
      {        0.,        0.,        0.,        0.,        0. } },
  },
  {
    // d/ds, d/dr
    { {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {   -1./12.,    1./12.,    1./12.,   -1./12.,        0. },
      {   -1./12.,    1./12.,    1./12.,   -1./12.,        0. },
      {        0.,        0.,        0.,        0.,        0. } },
    // d/ds, d/ds
    { {     1./9.,    1./18.,   -1./18.,    -1./9.,        0. },
      {    1./18.,     1./9.,    -1./9.,   -1./18.,        0. },
      {   -1./18.,    -1./9.,     1./9.,    1./18.,        0. },
      {    -1./9.,   -1./18.,    1./18.,     1./9.,        0. },
      {        0.,        0.,        0.,        0.,        0. } },
    // d/ds, d/dt
    { {    1./12.,    1./12.,    1./12.,    1./12.,    -1./3. },
      {    1./12.,    1./12.,    1./12.,    1./12.,    -1./3. },
      {   -1./12.,   -1./12.,   -1./12.,   -1./12.,     1./3. },
      {   -1./12.,   -1./12.,   -1./12.,   -1./12.,     1./3. },
      {        0.,        0.,        0.,        0.,        0. } },
  },
  {
    // d/dt, d/dr
    { {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {    1./12.,   -1./12.,   -1./12.,    1./12.,        0. },
      {    -1./3.,     1./3.,     1./3.,    -1./3.,        0. } },
    // d/dt, d/ds
    { {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {    1./12.,    1./12.,   -1./12.,   -1./12.,        0. },
      {    -1./3.,    -1./3.,     1./3.,     1./3.,        0. } },
    // d/dt, d/dt
    { {    5./54.,    2./27.,    5./54.,    2./27.,    -1./3. },
      {    2./27.,    5./54.,    2./27.,    5./54.,    -1./3. },
      {    5./54.,    2./27.,    5./54.,    2./27.,    -1./3. },
      {    2./27.,    5./54.,    2./27.,    5./54.,    -1./3. },
      {    -1./3.,    -1./3.,    -1./3.,    -1./3.,     4./3. } },
  },
};

/// interpolation functions at a point of the reference pyramid
void referenceN( const double rst[3], double N[5] ) noexcept
 {
    const double r = rst[0], s = rst[1], u = 1. - rst[2];
    const double rs_over_u = u > apex_tolerance ? r * s / u : 0.;
    for ( uint32_t i{0u}; i<4u; ++i )
      N[i] = 0.25 * ( u + corner[i][0]*r + corner[i][1]*s + corner[i][0]*corner[i][1]*rs_over_u );
    N[4] = rst[2];
 }

/// their derivatives with respect to r, s and t
void referenceDerivatives( const double rst[3], double dN[5][3] ) noexcept
 {
    const double r = rst[0], s = rst[1], u = 1. - rst[2];
    const bool at_apex = !( u > apex_tolerance );
    const double r_over_u = at_apex ? 0. : r / u, s_over_u = at_apex ? 0. : s / u;
    for ( uint32_t i{0u}; i<4u; ++i ) {
         const double cross = corner[i][0] * corner[i][1];
         dN[i][0] = 0.25 * ( corner[i][0] + cross * s_over_u );
         dN[i][1] = 0.25 * ( corner[i][1] + cross * r_over_u );
         dN[i][2] = 0.25 * ( -1. + cross * r_over_u * s_over_u );
      }
    dN[4][0] = 0.; dN[4][1] = 0.; dN[4][2] = 1.;
 }

} // end anonymous namespace


LinearPyramid::LinearPyramid()
  // CSMP_FEM_TYPE, isoparametric(y/n), uses_local_coordinates(y/n), order_of_shape_functions
  : FiniteElement( LINEAR_PYRAMID, false, false, 1U )
 {
    dim = 3;
    itp = 1;
    npf = 4;
    npe = 5;
    fpe = 5;
    spe = 8;
    epe = 5;
    nne = 6;
    cne = 0;
    gpe = 0;

    XY.Resize(npe,dim);
    UsesLocalCoordinates(false);
    Isoparametric(false);
    VolumeElement();
    ElementType(LINEAR_PYRAMID);
 }


LinearPyramid::Frame LinearPyramid::LocalFrame() const
 {
    Frame f;
    double J[3][3]; // columns of the Jacobian: half the base edges and the vector from the base centre to the apex
    double longest{0.};
    for ( uint32_t c{0u}; c<3u; ++c ) {
         f.origin[c] = 0.25 * ( XY(0,c) + XY(1,c) + XY(2,c) + XY(3,c) );
         J[0][c] = 0.5 * ( XY(1,c) - XY(0,c) );
         J[1][c] = 0.5 * ( XY(3,c) - XY(0,c) );
         J[2][c] = XY(4,c) - f.origin[c];
      }
    for ( uint32_t d{0u}; d<3u; ++d )
      longest = max( longest, sqrt( J[d][0]*J[d][0] + J[d][1]*J[d][1] + J[d][2]*J[d][2] ) );
    if ( !( longest > 0. ) )
      throw invalid_argument("LinearPyramid: degenerate element, all nodes coincide");
    // the base is a parallelogram
    for ( uint32_t c{0u}; c<3u; ++c )
      if ( fabs( XY(1,c) + XY(3,c) - XY(0,c) - XY(2,c) ) > 1e-8 * longest )
        throw invalid_argument("LinearPyramid: the base of the element is not a parallelogram; use IsoparametricLinearPyramid");

    const double cross[3][3] = { { J[1][1]*J[2][2] - J[1][2]*J[2][1], J[1][2]*J[2][0] - J[1][0]*J[2][2], J[1][0]*J[2][1] - J[1][1]*J[2][0] },
                                 { J[2][1]*J[0][2] - J[2][2]*J[0][1], J[2][2]*J[0][0] - J[2][0]*J[0][2], J[2][0]*J[0][1] - J[2][1]*J[0][0] },
                                 { J[0][1]*J[1][2] - J[0][2]*J[1][1], J[0][2]*J[1][0] - J[0][0]*J[1][2], J[0][0]*J[1][1] - J[0][1]*J[1][0] } };
    f.determinant = J[0][0]*cross[0][0] + J[0][1]*cross[0][1] + J[0][2]*cross[0][2];
    if ( f.determinant < -1e-12 * longest*longest*longest )
      throw invalid_argument("LinearPyramid: inverted element, the apex lies below the base as seen from the node order");
    if ( !( f.determinant > 1e-12 * longest*longest*longest ) )
      throw invalid_argument("LinearPyramid: degenerate element, it has no volume");
    for ( uint32_t d{0u}; d<3u; ++d )
      for ( uint32_t c{0u}; c<3u; ++c ) f.inverse[d][c] = cross[d][c] / f.determinant;
    return f;
 }


void LinearPyramid::LocalCoordinates( const Frame& f, const double* xyz, double rst[3] ) noexcept
 {
    for ( uint32_t d{0u}; d<3u; ++d )
      rst[d] = ( xyz[0] - f.origin[0] ) * f.inverse[d][0] + ( xyz[1] - f.origin[1] ) * f.inverse[d][1] + ( xyz[2] - f.origin[2] ) * f.inverse[d][2];
 }


void LinearPyramid::GlobalDerivatives( const Frame& f, const double rst[3], DenseMatrix<DM_MIN>& B )
 {
    double dN[5][3];
    referenceDerivatives( rst, dN );
    B.Resize(3, 5);
    for ( uint32_t k{0u}; k<5u; ++k )
      for ( uint32_t c{0u}; c<3u; ++c )
        B(c,k) = dN[k][0]*f.inverse[0][c] + dN[k][1]*f.inverse[1][c] + dN[k][2]*f.inverse[2][c];
 }


double LinearPyramid::Volume()
 {
    return 4./3. * LocalFrame().determinant;
 }


void LinearPyramid::EdgeLengths( std::vector<double>& v )
 {
    LocalFrame(); // checks the geometry
    constexpr uint32_t segment[8][2] = { {0,1}, {1,2}, {2,3}, {3,0}, {0,4}, {1,4}, {2,4}, {3,4} };
    v.resize(8);
    for ( uint32_t i{0u}; i<8u; ++i ) {
         double l2{0.};
         for ( uint32_t c{0u}; c<3u; ++c ) {
              const double d = XY(segment[i][1],c) - XY(segment[i][0],c);
              l2 += d*d;
           }
         v[i] = sqrt(l2);
      }
 }


void LinearPyramid::CornerNodes( std::vector<uint32_t>& ids ) const
 {
    ids = { 0U, 1U, 2U, 3U, 4U };
 }


void LinearPyramid::NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const
 {
    constexpr uint32_t segment[8][2] = { {0,1}, {1,2}, {2,3}, {3,0}, {0,4}, {1,4}, {2,4}, {3,4} };
    if ( segm_id >= 8U ) throw invalid_argument("LinearPyramid::NodesOfSegment: segment does not exist");
    snids = { segment[segm_id][0], segment[segm_id][1] };
 }


vector<uint32_t> LinearPyramid::NodesOfFace( uint32_t face_id ) const
 {
    switch ( face_id ) {
        case 0: return vector<uint32_t>{0,1,4};
        case 1: return vector<uint32_t>{1,2,4};
        case 2: return vector<uint32_t>{2,3,4};
        case 3: return vector<uint32_t>{3,0,4};
        case 4: return vector<uint32_t>{0,3,2,1};
      }
    throw invalid_argument("LinearPyramid::NodesOfFace: face does not exist");
 }


vector<uint32_t> LinearPyramid::CornerNodesOfFace( uint32_t face_id ) const
 {
    return NodesOfFace( face_id );
 }


vector<uint32_t> LinearPyramid::NodesConnectedTo( uint32_t node_id ) const
 {
    switch ( node_id ) {
        case 0: return vector<uint32_t>{1,3,4};
        case 1: return vector<uint32_t>{0,2,4};
        case 2: return vector<uint32_t>{1,3,4};
        case 3: return vector<uint32_t>{0,2,4};
        case 4: return vector<uint32_t>{0,1,2,3};
      }
    throw invalid_argument("LinearPyramid::NodesConnectedTo: node does not exist");
 }


void LinearPyramid::UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const
 {
    LocalFrame(); // checks the geometry
    // the node order of every face runs counter-clockwise seen from outside
    const vector<uint32_t> ids = NodesOfFace( face );
    double a[3], b[3];
    for ( uint32_t c{0u}; c<3u; ++c ) {
         a[c] = XY(ids[1],c) - XY(ids[0],c);
         b[c] = XY(ids[2],c) - XY(ids[0],c);
      }
    unrml = { a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0] };
    const double length = sqrt( unrml[0]*unrml[0] + unrml[1]*unrml[1] + unrml[2]*unrml[2] );
    for ( double& x : unrml ) x /= length;
 }


void LinearPyramid::N( std::vector<double>& N, const std::vector<double>& xyz )
 {
    const Frame f = LocalFrame();
    double rst[3];
    LocalCoordinates( f, xyz.data(), rst );
    N.resize(5);
    referenceN( rst, N.data() );
 }


void LinearPyramid::N_AtBaryCenter( std::vector<double>& N )
 {
    LocalFrame(); // checks the geometry
    N = { 0.1875, 0.1875, 0.1875, 0.1875, 0.25 };
 }


void LinearPyramid::dN( DenseMatrix<DM_MIN>& B )
 {
    dN_AtBarycenter( B );
 }


double LinearPyramid::dN_At( DenseMatrix<DM_MIN>& B, const std::vector<double>& xyz )
 {
    const Frame f = LocalFrame();
    double rst[3];
    LocalCoordinates( f, xyz.data(), rst );
    GlobalDerivatives( f, rst, B );
    return 4./3. * f.determinant;
 }


double LinearPyramid::dN_AtBarycenter( DenseMatrix<DM_MIN>& B )
 {
    const Frame f = LocalFrame();
    const double rst[3] = { 0., 0., 0.25 };
    GlobalDerivatives( f, rst, B );
    return 4./3. * f.determinant;
 }


double LinearPyramid::dN_AtNode( DenseMatrix<DM_MIN>& B, uint32_t node )
 {
    assert( node < 5U );
    const Frame f = LocalFrame();
    const double rst[3] = { node < 4U ? corner[node][0] : 0., node < 4U ? corner[node][1] : 0., node < 4U ? 0. : 1. };
    GlobalDerivatives( f, rst, B );
    return 4./3. * f.determinant;
 }


void LinearPyramid::IntegralNN( DenseMatrix<DM_MIN>& M )
 {
    const Frame f = LocalFrame();
    M.Resize(5, 5);
    for ( uint32_t i{0u}; i<5u; ++i )
      for ( uint32_t j{0u}; j<5u; ++j ) M(i,j) = f.determinant * reference_mass[i][j];
 }


void LinearPyramid::IntegraldNdN( DenseMatrix<DM_MIN>& M ) const
 {
    const Frame f = LocalFrame();
    M.Resize(5, 5);
    M.Zero();
    for ( uint32_t a{0u}; a<3u; ++a )
      for ( uint32_t b{0u}; b<3u; ++b ) {
           const double G = f.determinant * ( f.inverse[a][0]*f.inverse[b][0] + f.inverse[a][1]*f.inverse[b][1] + f.inverse[a][2]*f.inverse[b][2] );
           for ( uint32_t i{0u}; i<5u; ++i )
             for ( uint32_t j{0u}; j<5u; ++j ) M(i,j) += G * reference_stiffness[a][b][i][j];
        }
 }


/**
Integral of grad N_i . K grad N_j over the element for a constant tensor K in global coordinates.
With the constant inverse Jacobian the tensor is taken to the reference coordinates, G(a,b) = det J grad(a) . K grad(b),
and contracted with the tabulated integrals of the reference pyramid.
*/
void LinearPyramid::Integral_dNT_K_dN( DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K ) const
 {
    if ( K.Rows() != 3u || K.Cols() != 3u )
      throw invalid_argument("LinearPyramid::Integral_dNT_K_dN: the material tensor must be 3 x 3");
    const Frame f = LocalFrame();
    M.Resize(5, 5);
    M.Zero();
    for ( uint32_t a{0u}; a<3u; ++a )
      for ( uint32_t b{0u}; b<3u; ++b ) {
           double G{0.};
           for ( uint32_t c{0u}; c<3u; ++c )
             for ( uint32_t d{0u}; d<3u; ++d ) G += f.inverse[a][c] * K(c,d) * f.inverse[b][d];
           G *= f.determinant;
           for ( uint32_t i{0u}; i<5u; ++i )
             for ( uint32_t j{0u}; j<5u; ++j ) M(i,j) += G * reference_stiffness[a][b][i][j];
        }
 }

} // end namespace csmp
