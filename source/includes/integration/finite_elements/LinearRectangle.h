// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_RECTANGLE_H
#define LINEAR_RECTANGLE_H

#include "FiniteElement.h"

namespace csmp {

/**
    @class LinearRectangle
    Linear rectangle with 4 nodes, numbered around the element (counter-clockwise in 2D).

    The interpolation functions are bilinear in the coordinates along the edges from node 0 to node 1 and from
    node 0 to node 3, and all element integrals are evaluated in closed form. The rectangle may have any
    orientation, in 2D or in a plane in 3D.

    @attention The four nodes must be the corners of a rectangle. Every method that uses the geometry checks this
    and throws std::invalid_argument for a sheared, tapered, degenerate or (in 2D) clockwise element; use
    IsoparametricLinearQuadrilateral for those.
    @attention The derivatives of the interpolation functions are not constant over the element. dN() gives them
    at the barycentre; element matrices must be taken from IntegraldNdN() or Integral_dNT_K_dN().
*/
class LinearRectangle final : public FiniteElement {
	public:
		explicit LinearRectangle( uint32_t dim);

		void IntegralNN( DenseMatrix<DM_MIN>& MASS_MATRIX ) override final;
		bool GradientIsConstant() const noexcept override final { return false; }
		double Volume() override final;
		void   EdgeLengths(std::vector<double>& ) override final;
		uint32_t CornerNodes() const noexcept override final { return 4U; }
		uint32_t MidSideNodes() const noexcept override final { return 0; }
		void CornerNodes(std::vector<uint32_t>& ids) const noexcept override final;
		void NodesOfSegment( uint32_t segm_id, std::vector<uint32_t>& snids) const noexcept override final;
    std::vector<uint32_t>  NodesOfFace( uint32_t face_id ) const noexcept override final;
    std::vector<uint32_t>  CornerNodesOfFace( uint32_t face_id ) const noexcept override final;
    std::vector<uint32_t>  NodesConnectedTo( uint32_t node_id ) const noexcept override final;
		/// closed-form integral of dN^T K dN for a constant tensor K in global coordinates (dim x dim, may be full);
		/// the rectangle may have any orientation; throws std::invalid_argument if the nodes are not the corners of a rectangle
		void Integral_dNT_K_dN(DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K) const override final;
		/// interpolation functions at a point in global coordinates (dim components)
		void N(std::vector<double>& N, const std::vector<double>& xyz) override final;
		/// derivatives in global coordinates (dim x 4) at the barycentre
		void dN(DenseMatrix<DM_MIN>& DN) override final;
		/// derivatives in global coordinates (dim x 4) at a point in global coordinates; returns the area
		double dN_At(DenseMatrix<DM_MIN>& DN, const std::vector<double>& xyz) override final;
		/// derivatives in global coordinates (dim x 4) at the barycentre; returns the area
		double dN_AtBarycenter(DenseMatrix<DM_MIN>& DN) override final;
		/// derivatives in global coordinates (dim x 4) at a node; returns the area
		double dN_AtNode(DenseMatrix<DM_MIN>& DN, uint32_t node) override final;
		/// closed-form integral of grad N . grad N
		void IntegraldNdN(DenseMatrix<DM_MIN>& DN) const override final;
		void N_AtBaryCenter(std::vector<double>& N) override final;
		std::vector<double> UnitNormal() const override final;
		CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t) const noexcept override final { return LINEAR_BAR; };
		CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t) const noexcept override final { return LINEAR_BAR; };

	private:
		/// local axes of the rectangle: origin at node 0, unit vectors along the edges to nodes 1 and 3, and the edge lengths
		struct Frame {
			double origin[3];
			double axis[2][3];
			double length[2];
		};
		/// computes the local axes from XY; throws std::invalid_argument if the nodes are not the corners of a rectangle
		Frame LocalFrame() const;
		/// derivatives in global coordinates at a point given in local coordinates (0 to 1 along each edge)
		void  GlobalDerivatives( const Frame& f, const double xi[2], DenseMatrix<DM_MIN>& DN ) const;

}; // end class linear rectangle

} // end csmp

#endif // LINEAR_RECTANGLE_H

