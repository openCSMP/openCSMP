// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef LINEAR_RECTANGLE_H
#define LINEAR_RECTANGLE_H

#include "FiniteElement.h"

namespace csmp {

class LinearRectangle final : public FiniteElement {
	public:
		explicit LinearRectangle( uint32_t dim);

		void IntegralNN( DenseMatrix<DM_MIN>& MASS_MATRIX ) override final;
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
		void Integral_dNT_K_dN(DenseMatrix<DM_MIN>& M, const DenseMatrix<DM3>& K) override final;
		void N(std::vector<double>& N, const std::vector<double>& xyz) override final;
		void dN(DenseMatrix<DM_MIN>& DN) override final;
		void N_AtBaryCenter(std::vector<double>& N) override final;
		std::vector<double> UnitNormal() const override final;
		CSMP_FEM_TYPE  ElementTypeOfSegment( uint32_t) const noexcept override final { return LINEAR_BAR; };
		CSMP_FEM_TYPE  ElementTypeOfFace( uint32_t) const noexcept override final { return LINEAR_BAR; };

	private:
		void nrs( std::vector<double>& N, DenseMatrix<DM_MIN>& RS, const std::vector<double>& rs );
		DenseMatrix<DM_MIN> M1_;
		mutable std::vector<double> V_;
    
}; // end class linear rectangle

} // end csmp

#endif // LINEAR_RECTANGLE_H

