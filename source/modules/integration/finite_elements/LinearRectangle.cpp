// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/**          __________ 
^s         3|         |2
|           |         |
|_____>r   0|_________|1
*/

#include "LinearRectangle.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>

using namespace std;

namespace csmp {

LinearRectangle::LinearRectangle( uint32_t dims) : FiniteElement(LINEAR_RECTANGLE, false, false, 1U)
	{
		dim = dims;       /**< spatial dimension of element */
		itp = 1;       /**< degree of interpolation */
		npf = 2;       /**< nodes per face */
		npe = 4;       /**< nodes per element  */
		spe = 4;       /**< segments per element  */
		fpe = 4;       /**< faces per element  */
		epe = 4;       /**< neighbors of element */
		nne = 4;       /**< typical number of elements that share each node */
		cne = 0;       /**< typical number of elements that share each integration point */
		gpe = 0;       /**< Gauss points per element for numerical integration */

		XY.Resize(npe, dim);
		UsesLocalCoordinates(false);
		Isoparametric(false);
		SurfaceElement();
		ElementType(LINEAR_RECTANGLE);
	}





namespace {

/// position of each node along the two local axes
constexpr uint32_t corner[4][2] = { {0,0}, {1,0}, {1,1}, {0,1} };

/// 1D integrals of the linear interpolation functions over an edge of length l
inline double mass( uint32_t a, uint32_t b, double l ) noexcept      { return a == b ? l/3. : l/6.; }   ///< phi_a phi_b
inline double stiffness( uint32_t a, uint32_t b, double l ) noexcept { return a == b ? 1./l : -1./l; }  ///< phi_a' phi_b'
inline double mixed( uint32_t a ) noexcept                           { return a == 1u ? 0.5 : -0.5; }   ///< phi_a' phi_b

} // end anonymous namespace


LinearRectangle::Frame LinearRectangle::LocalFrame() const
	{
		Frame f{};
		for ( uint32_t c = 0; c < dim; ++c ) {
			f.origin[c]  = XY(0, c);
			f.axis[0][c] = XY(1, c) - XY(0, c);
			f.axis[1][c] = XY(3, c) - XY(0, c);
		}
		for ( uint32_t d = 0; d < 2; ++d )
			f.length[d] = std::sqrt( f.axis[d][0]*f.axis[d][0] + f.axis[d][1]*f.axis[d][1] + f.axis[d][2]*f.axis[d][2] );
		const double tolerance = 1e-8 * std::max( f.length[0], f.length[1] );
		if ( !( f.length[0] > tolerance ) || !( f.length[1] > tolerance ) )
			throw std::invalid_argument("LinearRectangle: degenerate element, an edge has no length");
		for ( uint32_t d = 0; d < 2; ++d )
			for ( uint32_t c = 0; c < 3; ++c ) f.axis[d][c] /= f.length[d];
		if ( std::fabs( f.axis[0][0]*f.axis[1][0] + f.axis[0][1]*f.axis[1][1] + f.axis[0][2]*f.axis[1][2] ) > 1e-8 )
			throw std::invalid_argument("LinearRectangle: the edges of the element are not at right angles; use IsoparametricLinearQuadrilateral");
		if ( dim == 2 && f.axis[0][0]*f.axis[1][1] - f.axis[0][1]*f.axis[1][0] < 0. )
			throw std::invalid_argument("LinearRectangle: inverted element, the nodes are not numbered counter-clockwise");
		for ( uint32_t c = 0; c < dim; ++c )
			if ( std::fabs( f.origin[c] + f.length[0]*f.axis[0][c] + f.length[1]*f.axis[1][c] - XY(2, c) ) > tolerance )
				throw std::invalid_argument("LinearRectangle: the nodes are not the corners of a rectangle; use IsoparametricLinearQuadrilateral");
		return f;
	}


void LinearRectangle::GlobalDerivatives( const Frame& f, const double xi[2], DenseMatrix<DM_MIN>& DN ) const
	{
		DN.Resize(dim, npe);
		for ( uint32_t k = 0; k < 4; ++k ) {
			const double phi[2]   = { corner[k][0] ? xi[0] : 1. - xi[0], corner[k][1] ? xi[1] : 1. - xi[1] };
			const double dphi[2]  = { ( corner[k][0] ? 1. : -1. ) / f.length[0], ( corner[k][1] ? 1. : -1. ) / f.length[1] };
			const double local[2] = { dphi[0]*phi[1], phi[0]*dphi[1] };
			for ( uint32_t c = 0; c < dim; ++c )
				DN(c, k) = local[0]*f.axis[0][c] + local[1]*f.axis[1][c];
		}
	}


/** Integral of N_i N_j over the element: the product of the 1D integrals along the two edges. */
void LinearRectangle::IntegralNN( DenseMatrix<DM_MIN>& M )
	{
		const Frame f = LocalFrame();
		M.Resize(4, 4);
		for ( uint32_t i = 0; i < 4; ++i)
			for ( uint32_t j = 0; j < 4; ++j)
				M(i, j) = mass( corner[i][0], corner[j][0], f.length[0] ) * mass( corner[i][1], corner[j][1], f.length[1] );
	}


/** Integral of grad N_i . grad N_j over the element. */
void LinearRectangle::IntegraldNdN( DenseMatrix<DM_MIN>& M ) const
	{
		const Frame f = LocalFrame();
		M.Resize(4, 4);
		for ( uint32_t i = 0; i < 4; ++i)
			for ( uint32_t j = 0; j < 4; ++j)
				M(i, j) = stiffness( corner[i][0], corner[j][0], f.length[0] ) * mass( corner[i][1], corner[j][1], f.length[1] )
				        + stiffness( corner[i][1], corner[j][1], f.length[1] ) * mass( corner[i][0], corner[j][0], f.length[0] );
	}


/** Interpolation functions at a point given in global coordinates; the point is projected onto the plane of the element. */
void LinearRectangle::N(std::vector<double>& N, const std::vector<double>& xyz)
	{
		const Frame f = LocalFrame();
		double xi[2] = { 0., 0. };
		for ( uint32_t d = 0; d < 2; ++d ) {
			for ( uint32_t c = 0; c < dim; ++c ) xi[d] += ( xyz[c] - f.origin[c] ) * f.axis[d][c];
			xi[d] /= f.length[d];
		}
		N.resize(4);
		for ( uint32_t k = 0; k < 4; ++k )
			N[k] = ( corner[k][0] ? xi[0] : 1. - xi[0] ) * ( corner[k][1] ? xi[1] : 1. - xi[1] );
	}


/** Derivatives at the barycentre. They are not constant over the element, see the class description. */
void LinearRectangle::dN(DenseMatrix<DM_MIN>& DN)
	{
		dN_AtBarycenter( DN );
	}


double LinearRectangle::dN_AtBarycenter(DenseMatrix<DM_MIN>& DN)
	{
		const Frame f = LocalFrame();
		const double xi[2] = { 0.5, 0.5 };
		GlobalDerivatives( f, xi, DN );
		return f.length[0] * f.length[1];
	}


double LinearRectangle::dN_AtNode(DenseMatrix<DM_MIN>& DN, uint32_t node)
	{
		assert( node < 4 );
		const Frame f = LocalFrame();
		const double xi[2] = { static_cast<double>(corner[node][0]), static_cast<double>(corner[node][1]) };
		GlobalDerivatives( f, xi, DN );
		return f.length[0] * f.length[1];
	}


double LinearRectangle::dN_At(DenseMatrix<DM_MIN>& DN, const std::vector<double>& xyz)
	{
		const Frame f = LocalFrame();
		double xi[2] = { 0., 0. };
		for ( uint32_t d = 0; d < 2; ++d ) {
			for ( uint32_t c = 0; c < dim; ++c ) xi[d] += ( xyz[c] - f.origin[c] ) * f.axis[d][c];
			xi[d] /= f.length[d];
		}
		GlobalDerivatives( f, xi, DN );
		return f.length[0] * f.length[1];
	}


void LinearRectangle::CornerNodes(std::vector<uint32_t>& ids) const noexcept { ids = { 0, 1, 2, 3 }; }


void LinearRectangle::NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids) const noexcept
	{
		snids.resize(2);
		if (segm_id == 0) {
			snids[0] = 0;
			snids[1] = 1;
		}
		else if (segm_id == 1) {
			snids[0] = 1;
			snids[1] = 2;
		}
		else if (segm_id == 2) {
			snids[0] = 2;
			snids[1] = 3;
		}
		else if (segm_id == 3) {
			snids[0] = 3;
			snids[1] = 0;
		}
		else
			std::cerr << "\nIsoparametricLinearQuadrilateral::NodesOfSegment: Erratic segment id requested: " << segm_id << std::endl;

	} // end NodesOfSegment




vector<uint32_t>  LinearRectangle::NodesOfFace( uint32_t face_id ) const noexcept
 {
		switch (face_id) {
        case 0: return vector<uint32_t>{0,1};
        case 1: return vector<uint32_t>{1,2};
        case 2: return vector<uint32_t>{2,3};
        case 3: return vector<uint32_t>{3,0};
      }
    cerr <<"\nLinearRectangle::NodesOfFace: face "<< face_id <<" does not exist.";
    return vector<uint32_t>{};
 }


vector<uint32_t>  LinearRectangle::CornerNodesOfFace( uint32_t face_id ) const noexcept
 {
		switch (face_id) {
        case 0: return vector<uint32_t>{0,1};
        case 1: return vector<uint32_t>{1,2};
        case 2: return vector<uint32_t>{2,3};
        case 3: return vector<uint32_t>{3,0};
      }
    cerr <<"\nLinearRectangle::CornerNodesOfFace: face "<< face_id <<" does not exist.";
    return vector<uint32_t>{};
 }



vector<uint32_t>  LinearRectangle::NodesConnectedTo( uint32_t node_id ) const noexcept
  {
		switch ( node_id ) {
        // local corner node numbers are returned in ascending order
        case 0: return vector<uint32_t>{1,3};
        case 1: return vector<uint32_t>{0,2};
        case 2: return vector<uint32_t>{1,3};
        case 3: return vector<uint32_t>{0,2};
        default:
          cerr <<"\nLinearRectangle::NodesConnectedTo: node "<< node_id <<" does not exist.";
      }
    return vector<uint32_t>{};
  }



/**
Integral of grad N_i . K grad N_j over the rectangle for a constant tensor K in global coordinates.
The local axes are the edges from node 0 to node 1 and from node 0 to node 3. K is transformed to these axes,
so that rectangles of any size and orientation (in 2D, or in a plane in 3D) and tensors with off-diagonal terms
are integrated exactly.
*/
void LinearRectangle::Integral_dNT_K_dN(DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K) const
	{
		if ( K.Rows() < dim || K.Cols() < dim )
			throw std::invalid_argument("LinearRectangle::Integral_dNT_K_dN: the material tensor is smaller than the dimension of the element");
		const Frame f = LocalFrame();

		// tensor along the local axes
		double KL[2][2];
		for ( uint32_t d = 0; d < 2; ++d )
			for ( uint32_t e = 0; e < 2; ++e ) {
				KL[d][e] = 0.;
				for ( uint32_t a = 0; a < dim; ++a )
					for ( uint32_t b = 0; b < dim; ++b ) KL[d][e] += f.axis[d][a] * K(a, b) * f.axis[e][b];
			}

		M.Resize(4, 4);
		for ( uint32_t i = 0; i < 4; ++i)
			for ( uint32_t j = 0; j < 4; ++j)
				M(i, j) = KL[0][0] * stiffness( corner[i][0], corner[j][0], f.length[0] ) * mass( corner[i][1], corner[j][1], f.length[1] )
				        + KL[1][1] * stiffness( corner[i][1], corner[j][1], f.length[1] ) * mass( corner[i][0], corner[j][0], f.length[0] )
				        + KL[0][1] * mixed( corner[i][0] ) * mixed( corner[j][1] )
				        + KL[1][0] * mixed( corner[i][1] ) * mixed( corner[j][0] );
	}


void LinearRectangle::N_AtBaryCenter(std::vector<double>& N)
	{
		LocalFrame(); // checks the geometry
		N.assign(4, 0.25);
	}


double LinearRectangle::Volume()
	{
		const Frame f = LocalFrame();
		return f.length[0] * f.length[1];
	}


void LinearRectangle::EdgeLengths(std::vector<double>& vec)
	{
		const Frame f = LocalFrame();
		vec = { f.length[0], f.length[1], f.length[0], f.length[1] };
	}


vector<double> LinearRectangle::UnitNormal() const
	{
		if (dim == 2) {
      vector<double> vc(2);
			vc.resize(3); // points perpendicular to plane
			vc[0] = vc[1] = static_cast<double>(0.0);
			vc[2] = static_cast<double>(1.0);
			return vc;
		}
    
    // 3D case
    vector<double> vc(3);
		// cross product of two vectors
		// Vec1 = X1 - X0; Vec2 = X3 - X0 
		double  X1 = XY(1, 0) - XY(0, 0), // X
			X2 = XY(3, 0) - XY(0, 0),
			Y1 = XY(1, 1) - XY(0, 1), // Y
			Y2 = XY(3, 1) - XY(0, 1),
			Z1 = XY(1, 2) - XY(0, 2), // Z
			Z2 = XY(3, 2) - XY(0, 2);
		// Second : cross product (normal to quad)
		vc.resize(3);
    vc[0] = Z2*Y1 - Y2*Z1;
    vc[1] = Z1*X2 - X1*Z2;
		vc[2] = Y2*X1 - X2*Y1;
		// Third : normalization to unit length
		double length = sqrt(vc[0] * vc[0] + vc[1] * vc[1] + vc[2] * vc[2]);
		vc[0] /= length;
		vc[1] /= length;
		vc[2] /= length;
  
    return vc;
	}
  
} // end csmp
