// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_MATRIX_OPERATOR_H
#define CSMP_MATRIX_OPERATOR_H

#include "CSMP_definitions.h"
#include "LinearAlgebraicSystem.h"

namespace csmp {

template<uint32_t> class Element;
template<uint32_t> class Face;
template<uint32_t> class InterFace;
template<uint32_t> class Node;

/// What the entries of an operator depend on, i.e. when it has to be assembled again
enum class OPERATOR_DEPENDENCE : std::int8_t {
    MESH,   ///< geometry and material properties: assembled once
    FLOW,   ///< also the volumetric flows through the facets: assembled when these were updated
    STATE   ///< also variables that change from time step to time step: assembled in every step
};

/**
    The matrix that an operator is assembled into. Operators address it with the nodes of their stencil; the
    numbering of the unknowns (DegreesOfFreedom) stays with the transport scheme. Entries are added to the
    existing sparsity pattern, which holds every pair of nodes that share a cell.
*/
template<uint32_t dim>
class OperatorMatrix {
  public:
    OperatorMatrix( SystemMatrix& matrix, const DegreesOfFreedom<dim>& dofs ) : matrix_(matrix), dofs_(dofs) {}

    void Add( const Node<dim>* const row, const Node<dim>* const col, double value ) {
        entryOf( matrix_, static_cast<Eigen::Index>( dofs_(row) ), static_cast<Eigen::Index>( dofs_(col) ) ) += value;
    }

  private:
    SystemMatrix&                 matrix_;
    const DegreesOfFreedom<dim>&  dofs_;
};

/**
\brief     Matrix operator
\details   Part of the Colleoli transport scheme.
\version   0b
\date      6/12/2017
\pre       base class for matrix operators

A matrix operator is one term of the transport equation that multiplies the transport variable, e.g. the pore
volume or the upwinded flows. It is assembled into a matrix of its own, without the time increment or the sign
with which it enters the equation: these belong to its Operation and are applied when the transport scheme
combines the matrices of the operators into the system matrix, A = sum_k factor_k * A_k. The matrix is kept and
assembled again only when what it depends on has changed, see Dependence().

TODO: perhaps perform multiple sequential operations in an element by element fashion
*/
template<uint32_t dim>
class MatrixOperator {
  public:
    MatrixOperator() {}
    virtual ~MatrixOperator() {}

    virtual void AccumulateFiniteVolume( const Node<dim>& fv, OperatorMatrix<dim>& lhs ) const = 0;
    virtual void AccumulateStencil( const Element<dim>& fe, OperatorMatrix<dim>& lhs ) const = 0;
//    virtual void AccumulateStencil( Face<dim>& fe, OperatorMatrix<dim>& lhs ) const = 0;

    /// when the operator has to be assembled again; by default it depends on the mesh and its properties only
    virtual OPERATOR_DEPENDENCE Dependence() const { return OPERATOR_DEPENDENCE::MESH; }

    // virtual void Out() const = 0; TODO: rather use verbose function to print term to be accumulated
};

} // end csmp

#endif /* CSMP_MATRIX_OPERATOR_H */
