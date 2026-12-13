// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VECTOR_OPERATOR_H
#define CSMP_VECTOR_OPERATOR_H

#include "CSMP_definitions.h"
#include "LinearAlgebraicSystem.h"

namespace csmp {

template<uint32_t> class Element;
template<uint32_t> class Face;
template<uint32_t> class InterFace;
template<uint32_t> class Node;

/// The vector that an operator is assembled into; addressed with the nodes of the stencil, see OperatorMatrix.
template<uint32_t dim>
class OperatorVector {
  public:
    OperatorVector( std::vector<double>& vector, const DegreesOfFreedom<dim>& dofs ) : vector_(vector), dofs_(dofs) {}

    void Add( const Node<dim>* const row, double value ) { vector_[ dofs_(row) ] += value; }

  private:
    std::vector<double>&          vector_;
    const DegreesOfFreedom<dim>&  dofs_;
};

/**
\brief     Vector operator
\details   Part of the Colleoli transport scheme.
\author    Stephan Matthai
\version   0b
\date      6/12/2017
\pre       base class for vector operators

A vector operator is a term of the righthand side of the transport equation. It is assembled in every time step,
without the time increment or the sign with which it enters the equation (see MatrixOperator). A term that is a
matrix times the transport variable at the old time level is better added to the equation as a matrix operator
of the righthand side, IntegralEquation::AddToRHS(), which is assembled once.
*/
template<uint32_t dim>
class VectorOperator {
  public:
    VectorOperator() {}
    virtual ~VectorOperator() {}

    virtual void AccumulateFiniteVolume( const Node<dim>&, OperatorVector<dim>& rhs ) const = 0;
    virtual void AccumulateStencil( const Element<dim>&, OperatorVector<dim>& rhs ) const = 0;
//    virtual void AccumulateStencil( Face<dim>&, OperatorVector<dim>& rhs ) const = 0;
//    virtual void AccumulateStencil( InterFace<dim>&, OperatorVector<dim>& rhs ) const = 0;

    // virtual void Out() const = 0; TODO: use verbose function to print term to be accumulated
};

} // end csmp

#endif /* CSMP_VECTOR_OPERATOR_H */
