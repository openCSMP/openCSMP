// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/**
Standard ordering:
Assume center of cuboid (barycenter) is located on (0,0,0).
Node 0 : x,y < 0 , z > 0
Node 1 : x,z > 0 , y < 0
Node 2 : x > 0 , y,z < 0 
Node 3 : x,y,z < 0 
Nodes 4,5,6,7 are above nodes 0,1,2,3 respectively. (change y > 0).

NodesOfSegment() and NodesOfFace() determine order of segments and faces respectively.
*/
#include "LinearCuboid.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>

using namespace std;

namespace csmp {

LinearCuboid::LinearCuboid() : FiniteElement(LINEAR_CUBOID,false,false,1U)
	{
		VolumeElement();
		dim = 3;       /**< spatial dimension of element */
		itp = 1;       /**< degree of interpolation */
		npf = 4;       /**< nodes per face */
		npe = 8;       /**< nodes per element  */
		spe = 12;       /**< segments per element  */
		fpe = 6;       /**< faces per element  */
		epe = 6;       /**< neighbors of element */
		nne = 4;       /**< typical number of elements that share each node */
		cne = 1;       /**< typical number of elements that share each integration point */
		gpe = 1;       /**< Gauss points per element for numerical integration */

		UsesLocalCoordinates(false);
		Isoparametric(false);
	}

namespace {

/// position of each node along the local axes: 0 at the end of node 3, 1 at the other end
constexpr uint32_t corner[8][3] = { {0,0,1}, {1,0,1}, {1,0,0}, {0,0,0}, {0,1,1}, {1,1,1}, {1,1,0}, {0,1,0} };

/// 1D integrals of the linear interpolation functions over an edge of length l
inline double mass( uint32_t a, uint32_t b, double l ) noexcept      { return a == b ? l/3. : l/6.; }   ///< phi_a phi_b
inline double stiffness( uint32_t a, uint32_t b, double l ) noexcept { return a == b ? 1./l : -1./l; }  ///< phi_a' phi_b'
inline double mixed( uint32_t a ) noexcept                           { return a == 1u ? 0.5 : -0.5; }   ///< phi_a' phi_b

} // end anonymous namespace


LinearCuboid::Frame LinearCuboid::LocalFrame() const
 {
    constexpr uint32_t neighbour[3] = { 2u, 7u, 0u }; // nodes at the far end of the edges from node 3
    Frame f;
    double longest{0.};
    for ( uint32_t c{0u}; c<3u; ++c ) f.origin[c] = XY(3,c);
    for ( uint32_t d{0u}; d<3u; ++d ) {
         double l2{0.};
         for ( uint32_t c{0u}; c<3u; ++c ) {
              f.axis[d][c] = XY(neighbour[d],c) - XY(3,c);
              l2 += f.axis[d][c] * f.axis[d][c];
           }
         f.length[d] = sqrt(l2);
         longest = max( longest, f.length[d] );
      }
    const double tolerance = 1e-8 * longest;
    for ( uint32_t d{0u}; d<3u; ++d ) {
         if ( !( f.length[d] > tolerance ) )
           throw invalid_argument("LinearCuboid: degenerate element, an edge has no length");
         for ( uint32_t c{0u}; c<3u; ++c ) f.axis[d][c] /= f.length[d];
      }
    // right angles between the edges
    for ( uint32_t d{0u}; d<3u; ++d ) {
         const uint32_t e = (d+1u) % 3u;
         const double cosine = f.axis[d][0]*f.axis[e][0] + f.axis[d][1]*f.axis[e][1] + f.axis[d][2]*f.axis[e][2];
         if ( fabs(cosine) > 1e-8 )
           throw invalid_argument("LinearCuboid: the edges of the element are not at right angles; use IsoparametricLinearHexahedron");
      }
    // node order: the axes towards nodes 2, 7 and 0 form a right-handed system
    const double triple = f.axis[0][0] * ( f.axis[1][1]*f.axis[2][2] - f.axis[1][2]*f.axis[2][1] )
                        + f.axis[0][1] * ( f.axis[1][2]*f.axis[2][0] - f.axis[1][0]*f.axis[2][2] )
                        + f.axis[0][2] * ( f.axis[1][0]*f.axis[2][1] - f.axis[1][1]*f.axis[2][0] );
    if ( triple < 0. )
      throw invalid_argument("LinearCuboid: inverted element, the node order does not follow the convention of the class");
    // all eight nodes at the corners of the box
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t c{0u}; c<3u; ++c ) {
           double x = f.origin[c];
           for ( uint32_t d{0u}; d<3u; ++d ) x += corner[i][d] * f.length[d] * f.axis[d][c];
           if ( fabs( x - XY(i,c) ) > tolerance )
             throw invalid_argument("LinearCuboid: the nodes are not the corners of a cuboid; use IsoparametricLinearHexahedron");
        }
    return f;
 }


void LinearCuboid::LocalCoordinates( const Frame& f, const double* xyz, double xi[3] ) noexcept
 {
    for ( uint32_t d{0u}; d<3u; ++d ) {
         xi[d] = 0.;
         for ( uint32_t c{0u}; c<3u; ++c ) xi[d] += ( xyz[c] - f.origin[c] ) * f.axis[d][c];
         xi[d] /= f.length[d];
      }
 }


void LinearCuboid::GlobalDerivatives( const Frame& f, const double xi[3], DenseMatrix<DM_MIN>& B )
 {
    B.Resize(3, 8);
    for ( uint32_t k{0u}; k<8u; ++k ) {
         double phi[3], dphi[3];
         for ( uint32_t d{0u}; d<3u; ++d ) {
              phi[d]  = corner[k][d] ? xi[d] : 1. - xi[d];
              dphi[d] = ( corner[k][d] ? 1. : -1. ) / f.length[d];
           }
         const double local[3] = { dphi[0]*phi[1]*phi[2], phi[0]*dphi[1]*phi[2], phi[0]*phi[1]*dphi[2] };
         for ( uint32_t c{0u}; c<3u; ++c )
           B(c,k) = local[0]*f.axis[0][c] + local[1]*f.axis[1][c] + local[2]*f.axis[2][c];
      }
 }


double LinearCuboid::Volume()
 {
    const Frame f = LocalFrame();
    return f.length[0] * f.length[1] * f.length[2];
 }


double LinearCuboid::AspectRatio()
 {
    const Frame f = LocalFrame();
    return max({f.length[0],f.length[1],f.length[2]}) / min({f.length[0],f.length[1],f.length[2]}) / 2.0;
 }


/** In cuboid diameter of the biggest inside sphere is the minimum edge length */
double LinearCuboid::InnerRadius()
 {
    const Frame f = LocalFrame();
    return min({f.length[0],f.length[1],f.length[2]}) / 2.0;
 }


/** Integral of N_i N_j over the element: the product of the 1D integrals along the three edges. */
void LinearCuboid::IntegralNN( DenseMatrix<DM_MIN>& V )
 {
    const Frame f = LocalFrame();
    V.Resize(8, 8);
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j )
        V(i,j) = mass( corner[i][0], corner[j][0], f.length[0] )
               * mass( corner[i][1], corner[j][1], f.length[1] )
               * mass( corner[i][2], corner[j][2], f.length[2] );
 }


/** Integral of grad N_i . grad N_j over the element. */
void LinearCuboid::IntegraldNdN( DenseMatrix<DM_MIN>& V ) const
 {
    const Frame f = LocalFrame();
    V.Resize(8, 8);
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) {
           double sum{0.};
           for ( uint32_t d{0u}; d<3u; ++d ) {
                const uint32_t e = (d+1u) % 3u, g = (d+2u) % 3u;
                sum += stiffness( corner[i][d], corner[j][d], f.length[d] )
                     * mass( corner[i][e], corner[j][e], f.length[e] ) * mass( corner[i][g], corner[j][g], f.length[g] );
             }
           V(i,j) = sum;
        }
 }


/**
Integral of grad N_i . K grad N_j over the element for a constant tensor K in global coordinates.
K is transformed to the local axes of the cuboid, K'(d,e) = axis_d . K axis_e, so that rotated cuboids and
tensors with off-diagonal terms are integrated exactly. Each term is a product of 1D integrals.
*/
void LinearCuboid::Integral_dNT_K_dN( DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K ) const
 {
    if ( K.Rows() != 3u || K.Cols() != 3u )
      throw invalid_argument("LinearCuboid::Integral_dNT_K_dN: the material tensor must be 3 x 3");
    const Frame f = LocalFrame();
    double KL[3][3];
    for ( uint32_t d{0u}; d<3u; ++d )
      for ( uint32_t e{0u}; e<3u; ++e ) {
           KL[d][e] = 0.;
           for ( uint32_t a{0u}; a<3u; ++a )
             for ( uint32_t b{0u}; b<3u; ++b ) KL[d][e] += f.axis[d][a] * K(a,b) * f.axis[e][b];
        }
    M.Resize(8, 8);
    for ( uint32_t i{0u}; i<8u; ++i )
      for ( uint32_t j{0u}; j<8u; ++j ) {
           double sum{0.};
           for ( uint32_t d{0u}; d<3u; ++d )
             for ( uint32_t e{0u}; e<3u; ++e ) {
                  double term;
                  if ( d == e ) {
                       const uint32_t g = (d+1u) % 3u, h = (d+2u) % 3u;
                       term = stiffness( corner[i][d], corner[j][d], f.length[d] )
                            * mass( corner[i][g], corner[j][g], f.length[g] ) * mass( corner[i][h], corner[j][h], f.length[h] );
                    }
                  else {
                       const uint32_t g = 3u - d - e;
                       // derivative of N_i along d, of N_j along e
                       term = mixed( corner[i][d] ) * mixed( corner[j][e] ) * mass( corner[i][g], corner[j][g], f.length[g] );
                    }
                  sum += KL[d][e] * term;
               }
           M(i,j) = sum;
        }
 }


/** Interpolation functions at a point given in global coordinates. */
void LinearCuboid::N( std::vector<double>& N, const std::vector<double>& xyz )
 {
    const Frame f = LocalFrame();
    double xi[3];
    LocalCoordinates( f, xyz.data(), xi );
    N.resize(8);
    for ( uint32_t k{0u}; k<8u; ++k )
      N[k] = ( corner[k][0] ? xi[0] : 1. - xi[0] ) * ( corner[k][1] ? xi[1] : 1. - xi[1] ) * ( corner[k][2] ? xi[2] : 1. - xi[2] );
 }


void LinearCuboid::N_AtGlobalPoint( std::vector<double>& M, const std::vector<double>& xyz )
 {
    return N(M, xyz);
 }


void LinearCuboid::N_AtBaryCenter( std::vector<double>& N )
 {
    LocalFrame(); // checks the geometry
    N.assign(8, 0.125);
 }


/** Outputs shape function derivative matrix of the form:
        dN0dx ... dN7dx
   DN = dN0dy ... dN7dy
        dN0dz ... dN7dz
*/
double LinearCuboid::dN_At( DenseMatrix<DM_MIN>& DN, const vector<double>& xyz )
 {
    const Frame f = LocalFrame();
    double xi[3];
    LocalCoordinates( f, xyz.data(), xi );
    GlobalDerivatives( f, xi, DN );
    return 0.0; // To satisfy base function and compiler!
 }


double LinearCuboid::dN_AtBarycenter( DenseMatrix<DM_MIN>& B )
 {
    const Frame f = LocalFrame();
    const double xi[3] = { 0.5, 0.5, 0.5 };
    GlobalDerivatives( f, xi, B );
    return f.length[0] * f.length[1] * f.length[2];
 }


double LinearCuboid::dN_AtNode( DenseMatrix<DM_MIN>& B, uint32_t node )
 {
    assert( node < 8u );
    const Frame f = LocalFrame();
    const double xi[3] = { static_cast<double>(corner[node][0]), static_cast<double>(corner[node][1]), static_cast<double>(corner[node][2]) };
    GlobalDerivatives( f, xi, B );
    return f.length[0] * f.length[1] * f.length[2];
 }


void LinearCuboid::MidSideNodes(std::vector<uint32_t>& ids) const
	{
		cerr << "\nIsoparametricLinearCuboid::MidSideNodes WARNING: MidSideNodes not present " << endl;
		ids[0] = 0;
	}


// mid-sigments by averaging of corresponding nodes
void LinearCuboid::MidSegmentPoints(DenseMatrix<DM_MIN>& XS) const
	{
		XS.Resize(12, 3); // 12 npe , 3 coordinates
		for (uint32_t i = 0; i < 3; ++i) {
			XS(0, i) = 0.5*(XY(0, i) + XY(1, i));
			XS(1, i) = 0.5*(XY(1, i) + XY(2, i));
			XS(2, i) = 0.5*(XY(2, i) + XY(3, i));
			XS(3, i) = 0.5*(XY(0, i) + XY(3, i));
			XS(4, i) = 0.5*(XY(0, i) + XY(4, i));
			XS(5, i) = 0.5*(XY(1, i) + XY(5, i));
			XS(6, i) = 0.5*(XY(2, i) + XY(6, i));
			XS(7, i) = 0.5*(XY(3, i) + XY(7, i));
			XS(8, i) = 0.5*(XY(4, i) + XY(5, i));
			XS(9, i) = 0.5*(XY(5, i) + XY(6, i));
			XS(10, i) = 0.5*(XY(6, i) + XY(7, i));
			XS(11, i) = 0.5*(XY(4, i) + XY(7, i));
		}
	}



//center of each face by average of mid-sigments
void LinearCuboid::CenterOfFacePoints(DenseMatrix<DM_MIN>& XF) const
	{
		XF.Resize(6, 3); // 6 number of faces, 3 coordinates
		for (uint32_t i = 0; i < 3; ++i) {
			XF(0, i) = 0.5*(XY(0, i) + XY(2, i));
			XF(1, i) = 0.5*(XY(0, i) + XY(5, i));
			XF(2, i) = 0.5*(XY(1, i) + XY(6, i));
			XF(3, i) = 0.5*(XY(2, i) + XY(7, i));
			XF(4, i) = 0.5*(XY(0, i) + XY(7, i));
			XF(5, i) = 0.5*(XY(5, i) + XY(7, i));
		}
	}

	/** for cuboid and with standard ordering */
void LinearCuboid::EdgeLengths( std::vector<double>& v )
	{
		const Frame f = LocalFrame();
		const double dx = f.length[0], dy = f.length[1], dz = f.length[2];
		v = {dx,dz,dx,dz,dy,dy,dy,dy,dx,dz,dx,dz};
	}


void LinearCuboid::CornerNodes(std::vector<uint32_t>& ids) const
	{
		ids.resize(8);
		ids[0] = 0; ids[1] = 1; ids[2] = 2; ids[3] = 3;
		ids[4] = 4; ids[5] = 5; ids[6] = 6; ids[7] = 7;
	}


void LinearCuboid::NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids ) const
	{
		snids.resize(2);
		switch (segm_id) {
		case 0: snids = {0,1}; break;
		case 1: snids = {1,2}; break;
		case 2: snids = {2,3}; break;
		case 3: snids = {0,3}; break;
		case 4: snids = {0,4}; break;
		case 5: snids = {1,5}; break;
		case 6: snids = {2,6}; break;
		case 7: snids = {3,7}; break;
		case 8: snids = {4,5}; break;
		case 9: snids = {5,6}; break;
		case 10: snids = {6,7}; break;
		case 11: snids = {4,7}; break;
		}
	}


/// returns the local  numbers of the nodes at the other end of the sgment that the argument node is on
std::vector<uint32_t>  LinearCuboid::NodesConnectedTo( uint32_t node_id ) const
  {
		switch ( node_id ) {
        // local corner node numbers are returned in ascending order
        case 0: return vector<uint32_t>{1,3,4};
        case 1: return vector<uint32_t>{0,2,5};
        case 2: return vector<uint32_t>{1,3,6};
        case 3: return vector<uint32_t>{0,2,7};
        case 4: return vector<uint32_t>{0,5,7};
        case 5: return vector<uint32_t>{1,4,6};
        case 6: return vector<uint32_t>{2,5,7};
        case 7: return vector<uint32_t>{3,4,6};
        default:
          cerr <<"\nLinearCuboid::NodesConnectedTo: node "<< node_id <<" does not exist.";
      }
    return vector<uint32_t>{};
  }




vector<uint32_t>  LinearCuboid::NodesOfFace( uint32_t face_id ) const
 {
		switch (face_id) {
        case 0: return vector<uint32_t>{0,3,2,1};
        case 1: return vector<uint32_t>{0,1,5,4};
        case 2: return vector<uint32_t>{1,2,6,5};
        case 3: return vector<uint32_t>{2,3,7,6};
        case 4: return vector<uint32_t>{0,4,7,3};
        case 5: return vector<uint32_t>{4,5,6,7};
      }
    cerr <<"\nLinearCuboid::NodesOfFace: face "<< face_id <<" does not exist.";
    return vector<uint32_t>{};
 }



vector<uint32_t>  LinearCuboid::CornerNodesOfFace( uint32_t face_id ) const
 {
		switch (face_id) {
        case 0: return vector<uint32_t>{0,3,2,1};
        case 1: return vector<uint32_t>{0,1,5,4};
        case 2: return vector<uint32_t>{1,2,6,5};
        case 3: return vector<uint32_t>{2,3,7,6};
        case 4: return vector<uint32_t>{0,4,7,3};
        case 5: return vector<uint32_t>{4,5,6,7};
      }
    cerr <<"\nLinearCuboid::CornerNodesOfFace: face "<< face_id <<" does not exist.";
    return vector<uint32_t>{};
 }



void LinearCuboid::UnitNormalToFace( uint32_t face, std::vector<double>& unrml ) const
	{
		// outward normals along the local axes: faces 0 and 5 across the second axis, 1 and 3 across the third, 2 and 4 across the first
		constexpr uint32_t axis[6] = { 1u, 2u, 0u, 2u, 0u, 1u };
		constexpr double   sign[6] = { -1., 1., 1., -1., -1., 1. };
		assert( face < 6u );
		const Frame f = LocalFrame();
		unrml.resize(3);
		for ( uint32_t c{0u}; c<3u; ++c ) unrml[c] = sign[face] * f.axis[axis[face]][c];
	}


void LinearCuboid::OutputNodeDataToVTK( const char* file_name, const char* var_name,
		                                    DenseMatrix<DM_MIN>& DATA ) const
	{
		char  outfile[NAME_STRING], elmt[30];
		strcpy(outfile, file_name);
    snprintf( elmt, sizeof(elmt), "%zu", CurrentID() );
		strcat(outfile, elmt);
		strcat(outfile, ".vtk");

		// 0. opening data output file in ascii format
		ofstream ofs;
		ofs.open(outfile, ios::out | ios::trunc);
		if (!ofs)
		{
			cout << "\nLinearCuboid::OutputNodeDataToVTK ";
			cout << "Output file could not be opened." << endl;
			return;
		}

		// 1. writing the file header
		// --------------------------
		ofs << "# vtk DataFile Version 2.0" << endl;
		ofs << "Finite-element dataset (CSMP): variable: " << var_name << endl;
		ofs << "ASCII" << endl << endl;

		// 2. writing node coordinates
		// ---------------------------
		DenseMatrix<DM_MIN> COORD(XY);
		ofs << "DATASET UNSTRUCTURED_GRID" << endl;
		ofs << "POINTS " << npe << " float" << endl;
		for (auto i = 0; i<npe; i++)
		{
			for ( auto j = 0; j<dim; j++) ofs << COORD(i, j) << " ";
			ofs << endl;
		}
		ofs << endl;

		// 3. writing CELLS (cell-size and member nodes (point)) -corect
		// Cells
		// -----------------------------------------------------
		ofs << "CELLS " << 1 << " " << 9 << endl;
		// (1+4)X8
		// the 4 corner hexahedra
		ofs << 8 << " 0 1 2 3 4 5 6 7" << endl;
		ofs << endl;

		// 4. writing CELL_TYPES - for the
		// ---------------------
		ofs << "CELL_TYPES " << 1 << endl;
		ofs << 12 << endl; // VTK_HEX
		ofs << endl;

		// 5. writing POINT_DATA point-type data values
		// --------------------------------------------
		// Unfortunately the data can only be output as nodal variables
		ofs << "POINT_DATA " << npe << endl;
		ofs.setf(ios::scientific);

		if (DATA.Rows() == 1)
		{
			ofs << "SCALARS " << var_name << " float" << endl;
			ofs << "LOOKUP_TABLE default" << endl; // table must always be created
												   // matrix DATA is 1x9
			for (auto i = 0; i<DATA.Cols(); i++) ofs << DATA(0, i) << " ";
			ofs << endl;
		}
		else
		{
			ofs << "VECTORS " << var_name << " float" << endl;
			// variables have always 3 components since view screen is 3D
			// matrix DATA is vec-dim x 10
			for (auto i = 0; i<DATA.Cols(); i++) {
				for ( auto j = 0; j<DATA.Rows(); j++) ofs << DATA(j, i) << "  ";
				ofs << endl;
			}
		}
		ofs << endl;
		ofs.close();
		cout << "\nLinearCuboid::OutputNodeDataToVTK: file '" << outfile << "' written successfully." << endl;

	} // end OutputNodeDataToVTK

	/*
	// This function is implemented in LinearCuboid_Test
	void LinearCuboid::TestElementIntegrals(DenseMatrix<DM_MIN>& tXY)
	{
		XY = tXY;
		cout << "Nodes Position\n";
		XY.Out();
		double dx = XY(5, 0) - XY(3, 0);
		double dy = XY(5, 1) - XY(3, 1);
		double dz = XY(5, 2) - XY(3, 2);
		double vol = dx*dy*dz;

		// IntegralNN over Element
		DenseMatrix<DM_MIN> V;
		V.Resize(8, 8);
		IntegralNN(V);
		cout << " Integral NN \n ";
		V.Out();


		// IntegralNN over Element
		DenseMatrix<DM_MIN> W;
		W.Resize(8, 8);
		IntegraldNdN(W);
		cout << " Integral DNDN \n";
		W.Out();
	}
	*/
}
