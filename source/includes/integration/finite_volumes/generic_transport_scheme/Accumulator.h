// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ACCUMULATOR_H
#define CSMP_ACCUMULATOR_H

#include "MatrixOperator.h"
#include "VectorOperator.h"
#include "Operation.h"
#include "LinearAlgebraicSystem.h"

#include <vector>

namespace csmp {

/**
    Accumulator - builds the linear algebraic system A x = b of the transport equation.

    Every matrix operator of the equation is assembled into a matrix of its own, stencil by stencil, over the cells
    of the computational domain and its halo cells. All these matrices have the sparsity pattern of the system
    matrix, so that the system of a time step is obtained by algebra on their coefficients,

      A = sum_k factor_k * A_k ,      b = sum_k factor_k * B_k * x_old + sum_k factor_k * b_k ,

    where the factor of an operator is the sign of its Operation times the time increment, if the Operation asks
    for it. The operator matrices are assembled only when what they depend on has changed
    (MatrixOperator::Dependence()): once, after the volumetric flows were updated, or in every step. The vector
    operators b_k are assembled in every step.

    Operations
    + SetUp()                 numbering of the unknowns, sparsity pattern, operators that depend on the mesh only
    + UpdateFlowOperators()   operators that depend on the volumetric flows, balance of the truncated finite volumes
    + Accumulate( dt )        system matrix and righthand side of a time step

    @attention the finite volumes on the perimeter of the domain are complete where halo cells exist, i.e. off the
               model boundary; at the model boundary they are truncated and balanced, see
               BalanceFlowsThroughTruncatedBoundaryFiniteVolumes().
*/
template<uint32_t dim, template<uint32_t> class USER>
class Accumulator {
  public:
    /// numbers the unknowns, creates the sparsity pattern and assembles all operators
    // TODO: look at cases with multiple solution variables
    void SetUp();

    /// assembles the operators that depend on the volumetric flows through the facets again (after SetUp())
    void UpdateFlowOperators();

    /// combines the operators into the system matrix and the righthand side for a time step
    void Accumulate( double time_increment=1. );

    /// compensate (+) balance at inflow boundaries, (-) balance at outflow boundaries, and any potential divergence of flow at no-flow boundaries
    void BalanceFlowsThroughTruncatedBoundaryFiniteVolumes( SystemMatrix& lhs, double time_increment=1. ) const;

    /// numbering of the unknowns: nodes of the domain, then the external nodes of its halo cells
    const DegreesOfFreedom<dim>& Unknowns() const noexcept { return dofs_; }

    bool IsSetUp() const noexcept { return is_set_up_; }

  private:
    /// an operator of the equation with the matrix it was assembled into
    struct AssembledOperator {
        const Operation*            operation = nullptr;
        const MatrixOperator<dim>*  matrix_operator = nullptr;
        SystemMatrix                matrix;
    };

    /// sign and time increment with which the operator enters the equation; false if the operation is not available
    bool Factor( const Operation&, double time_increment, double& factor ) const;

    /// assembles the operator into its matrix, over the cells of the domain and its halo
    void Assemble( AssembledOperator& ) const;

    /// assembles the operators with this dependence, on either side of the equation
    void Assemble( OPERATOR_DEPENDENCE );

    /// net outflow through the facets of the finite volumes truncated by the model boundary
    void BalanceTruncatedFiniteVolumes();

  private:
    /// shorthand for accessing the class that this is a policy of
    USER<dim>* User() { return static_cast<USER<dim>*>(this); }
    USER<dim> const* User() const { return static_cast<const USER<dim>*>(this); }

    DegreesOfFreedom<dim>           dofs_;
    SystemMatrix                    pattern_;             ///< sparsity pattern shared by all matrices, values zero
    std::vector<AssembledOperator>  lhs_operators_, rhs_operators_;
    std::vector<size_t>             truncated_rows_;      ///< finite volumes truncated by the model boundary
    std::vector<double>             truncated_balance_;   ///< their net outflow through the facets inside the cells
    std::vector<double>             old_values_, work_;   ///< transport variable at the old time level, scratch
    bool                            is_set_up_ = false;
};

} // end csmp

#endif /* CSMP_ACCUMULATOR_H */
