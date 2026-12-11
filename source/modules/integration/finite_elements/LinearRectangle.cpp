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





void LinearRectangle::IntegralNN( DenseMatrix<DM_MIN>& M )
	{
		double vol = Volume();
		V_ = { vol / 9.,   vol / 18.,  vol / 36.,  vol / 18.,
			     vol / 18.,  vol / 9.,   vol / 18.,  vol / 36.,
			     vol / 36.,  vol / 18.,  vol / 9.,   vol / 18.,
			     vol / 18.,  vol / 36.,  vol / 18.,  vol / 9. };
		uint32_t k(0);
		for ( uint32_t i = 0; i < 4; ++i)
			for ( uint32_t j = 0; j < 4; ++j)
				M(i, j) = V_[k++];
	}


void LinearRectangle::N(std::vector<double>& M, const std::vector<double>& xyz)
	{
		if (dim == 2) { nrs(M, XY, xyz); return; }
		uint32_t r = 0, s = 1; // Nodes on xy-plane
		if ((XY(0, 0) == XY(1, 0)) && (XY(1, 0) == XY(2, 0))) { r = 1; s = 2; } // nodes on yz-plane
		else if ((XY(0, 1) == XY(1, 1)) && (XY(1, 1) == XY(2, 1))) { r = 0; s = 2; } // nodes on xz-plane
		M1_.Resize(npe, 2);
		for ( uint32_t i = 0; i < npe; ++i) { M1_(i, 0) = XY(i, r); M1_(i, 1) = XY(i, s); }
		nrs(M, M1_, { xyz[r],xyz[s] });
	}

	// dN returns dN at barcy center of the element (Stephan's opinion)
	void LinearRectangle::dN(DenseMatrix<DM_MIN>& DN) 
	{
		uint32_t r = 0, s = 1; // Nodes on xy-plane
		if (dim == 3){
			if ((XY(0, 0) == XY(1, 0)) && (XY(1, 0) == XY(2, 0))) { r = 1; s = 2; } // nodes on yz-plane
			else if ((XY(0, 1) == XY(1, 1)) && (XY(1, 1) == XY(2, 1))) { r = 1; s = 2; } // nodes on xz-plane
		}

		//double  rc = 0.5*(XY(2, r) + XY(0, r)), sc = 0.5*(XY(2, s) + XY(0, s)), // bary center
		double  rc = XY(0, r) + (XY(2, r) - XY(0, r))/sqrt(3.), sc = XY(0, s) + (XY(2, s) - XY(0, s))/sqrt(3.), //
				area = (XY(1, r) - XY(0, r))*(XY(3, s) - XY(0, s));

		uint32_t indV = 0;
		V_ = { (sc - XY(2,s)) / area, -(sc - XY(3,s)) / area, (sc - XY(0,s)) / area, -(sc - XY(1,s)) / area,
			   (rc - XY(2,r)) / area, -(rc - XY(3,r)) / area, (rc - XY(0,r)) / area, -(rc - XY(1,r)) / area };

		DN.Resize(dim, npe);
		DN.Zero();
		for ( uint32_t  i : { r , s })
			for ( uint32_t j = 0; j < npe; ++j)
				DN(i, j) = V_[indV++];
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
void LinearRectangle::Integral_dNT_K_dN(DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K)
	{
		constexpr uint32_t corner[4][2] = { {0,0}, {1,0}, {1,1}, {0,1} };
		if ( K.Rows() < dim || K.Cols() < dim )
			throw std::invalid_argument("LinearRectangle::Integral_dNT_K_dN: the material tensor is smaller than the dimension of the element");

		double axis[2][3] = {}, length[2];
		for ( uint32_t c = 0; c < dim; ++c ) {
			axis[0][c] = XY(1, c) - XY(0, c);
			axis[1][c] = XY(3, c) - XY(0, c);
		}
		for ( uint32_t d = 0; d < 2; ++d )
			length[d] = std::sqrt( axis[d][0]*axis[d][0] + axis[d][1]*axis[d][1] + axis[d][2]*axis[d][2] );
		const double tolerance = 1e-8 * std::max( length[0], length[1] );
		if ( !( length[0] > tolerance ) || !( length[1] > tolerance ) )
			throw std::invalid_argument("LinearRectangle::Integral_dNT_K_dN: degenerate element, an edge has no length");
		for ( uint32_t d = 0; d < 2; ++d )
			for ( uint32_t c = 0; c < 3; ++c ) axis[d][c] /= length[d];
		if ( std::fabs( axis[0][0]*axis[1][0] + axis[0][1]*axis[1][1] + axis[0][2]*axis[1][2] ) > 1e-8 )
			throw std::invalid_argument("LinearRectangle::Integral_dNT_K_dN: the edges of the element are not at right angles; use IsoparametricLinearQuadrilateral");
		for ( uint32_t c = 0; c < dim; ++c )
			if ( std::fabs( XY(0, c) + length[0]*axis[0][c] + length[1]*axis[1][c] - XY(2, c) ) > tolerance )
				throw std::invalid_argument("LinearRectangle::Integral_dNT_K_dN: the nodes are not the corners of a rectangle; use IsoparametricLinearQuadrilateral");

		// tensor along the local axes
		double KL[2][2];
		for ( uint32_t d = 0; d < 2; ++d )
			for ( uint32_t e = 0; e < 2; ++e ) {
				KL[d][e] = 0.;
				for ( uint32_t a = 0; a < dim; ++a )
					for ( uint32_t b = 0; b < dim; ++b ) KL[d][e] += axis[d][a] * K(a, b) * axis[e][b];
			}

		// 1D integrals of the linear interpolation functions over an edge of length l
		const auto mass      = []( uint32_t a, uint32_t b, double l ) { return a == b ? l/3. : l/6.; };
		const auto stiffness = []( uint32_t a, uint32_t b, double l ) { return a == b ? 1./l : -1./l; };
		const auto mixed     = []( uint32_t a ) { return a == 1u ? 0.5 : -0.5; };

		M.Resize(4, 4);
		for ( uint32_t i = 0; i < 4; ++i)
			for ( uint32_t j = 0; j < 4; ++j)
				M(i, j) = KL[0][0] * stiffness( corner[i][0], corner[j][0], length[0] ) * mass( corner[i][1], corner[j][1], length[1] )
				        + KL[1][1] * stiffness( corner[i][1], corner[j][1], length[1] ) * mass( corner[i][0], corner[j][0], length[0] )
				        + KL[0][1] * mixed( corner[i][0] ) * mixed( corner[j][1] )
				        + KL[1][0] * mixed( corner[i][1] ) * mixed( corner[j][0] );
	}



	void LinearRectangle::nrs(std::vector<double>& M, DenseMatrix<DM_MIN>& RS, const std::vector<double>& rs)
	{
		const double vol = (RS(1, 0) - RS(0, 0))*(RS(3, 1) - RS(0, 1));
		if (vol < 0) { cout << "\n negative vol Rectangle\n"; getchar(); }
		M.resize(4);
		M = { +vol*(rs[0] - RS(2, 0))*(rs[1] - RS(2, 1)),
			    -vol*(rs[0] - RS(3, 0))*(rs[1] - RS(3, 1)),
			    +vol*(rs[0] - RS(0, 0))*(rs[1] - RS(0, 1)),
			    -vol*(rs[0] - RS(1, 0))*(rs[1] - RS(1, 1)) };
	}
	
 
 
	void LinearRectangle::N_AtBaryCenter(std::vector<double>& M)
	{
		if (dim == 3) {
			N(M, { 0.5*(XY(2,0) + XY(0,0)), 0.5*(XY(2,1) + XY(0,1)), 0.5*(XY(2,2) + XY(0,2)) });
			return;
		}
		N(M, { 0.5*(XY(2,0) + XY(0,0)), 0.5*(XY(2,1) + XY(0,1)) });
	}



	double LinearRectangle::Volume()
	{ 
		if (dim == 2) return (XY(1, 0) - XY(0, 0)) * (XY(3, 1) - XY(0, 1)); 

		// Vec1 = X1 - X0; Vec2 = X3 - X0 
		double  X1 = XY(1, 0) - XY(0, 0), // X
			X2 = XY(3, 0) - XY(0, 0),
			Y1 = XY(1, 1) - XY(0, 1), // Y
			Y2 = XY(3, 1) - XY(0, 1),
			Z1 = XY(1, 2) - XY(0, 2), // Z
			Z2 = XY(3, 2) - XY(0, 2);

		return std::sqrt((X1*X1 + Y1*Y1 + Z1*Z1)*(X2*X2 + Y2*Y2 + Z2*Z2));
	}



	void LinearRectangle::EdgeLengths(std::vector<double>& vec)
	{
		double L0 = sqrt((XY(0, 0) - XY(1, 0))*(XY(0, 0) - XY(1, 0)) 
			             + (XY(0, 1) - XY(1, 1))*(XY(0, 1) - XY(1, 1))
		                 + (XY(0, 2) - XY(1, 2))*(XY(0, 2) - XY(1, 2)));

		double L1 = sqrt((XY(0, 0) - XY(3, 0))*(XY(0, 0) - XY(3, 0))
					     + (XY(0, 1) - XY(3, 1))*(XY(0, 1) - XY(3, 1))
					     + (XY(0, 2) - XY(3, 2))*(XY(0, 2) - XY(3, 2)));

		vec = {L0 , L1, L0, L1};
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
