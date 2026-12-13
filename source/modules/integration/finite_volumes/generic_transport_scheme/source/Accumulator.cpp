// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Accumulator.h"
#include "IntegralEquation.h"
#include "ImplicitTransport.h"
#include "Region.h"
#include "ErrorHandler.h"

#include <Eigen/Core>

using namespace std;

namespace csmp {

/**
    Numbers the unknowns (nodes of the domain, then the external nodes of the halo cells), creates the sparsity
    pattern that all matrices share, sizes the linear algebraic system and assembles all operators.

    @attention to be called again when the mesh or the computational domain have changed
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::SetUp()
{
   const vector<Element<dim>*> halo_cells( User()->HaloCellsBegin(), User()->HaloCellsEnd() );
   dofs_.SetUp( User()->ComputationDomain(), halo_cells );
   pattern_ = dofs_.SparsityPattern( User()->ComputationDomain(), halo_cells );

   User()->LinearSystem().Resize( dofs_.Size() );
   User()->LinearSystem().LHS = pattern_;
   old_values_.assign( dofs_.Size(), 0. );
   work_.assign( dofs_.Size(), 0. );

   // the operators of the equation, in the order of their operations
   lhs_operators_.clear();
   rhs_operators_.clear();
   for ( auto et=User()->LHS_OperatorsBegin(); et!=User()->LHS_OperatorsEnd(); ++et )
     lhs_operators_.push_back( AssembledOperator{ &(*et).first, (*et).second.get(), pattern_ } );
   for ( auto et=User()->RHS_MatrixOperatorsBegin(); et!=User()->RHS_MatrixOperatorsEnd(); ++et )
     rhs_operators_.push_back( AssembledOperator{ &(*et).first, (*et).second.get(), pattern_ } );

   is_set_up_ = true;
   Assemble( OPERATOR_DEPENDENCE::MESH );
   UpdateFlowOperators();
}



template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::UpdateFlowOperators()
 {
    if ( !is_set_up_ ) return;
    Assemble( OPERATOR_DEPENDENCE::FLOW );
    BalanceTruncatedFiniteVolumes();
 }



template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::Assemble( OPERATOR_DEPENDENCE dependence )
 {
    for ( AssembledOperator& op : lhs_operators_ ) if ( op.matrix_operator->Dependence() == dependence ) Assemble( op );
    for ( AssembledOperator& op : rhs_operators_ ) if ( op.matrix_operator->Dependence() == dependence ) Assemble( op );
 }



template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::Assemble( AssembledOperator& op ) const
 {
    op.matrix.coeffs().setZero();
    OperatorMatrix<dim> target( op.matrix, dofs_ );
    const auto cells_end( User()->ComputationDomain().CellsEnd() );
    for ( auto it=User()->ComputationDomain().CellsBegin(); it!=cells_end; ++it )
      op.matrix_operator->AccumulateStencil( *(*it), target );
    for ( auto it=User()->HaloCellsBegin(); it!=User()->HaloCellsEnd(); ++it )
      op.matrix_operator->AccumulateStencil( *(*it), target );
 }



template<uint32_t dim, template<uint32_t> class USER>
bool Accumulator<dim,USER>::Factor( const Operation& operation, double time_increment, double& factor ) const
 {
    switch( operation.OperationType() ) {
         case ADD:      factor =  1.;
           break;
         case SUBTRACT: factor = -1.;
           break;
         default:
              operation.Out();
              ErrorHandler::Instance().Note( ERROR, "Accumulator<dim,USER>::Accumulate",
                                             "MULTIPLY and DIVIDE are not implemented; operator skipped" );
           return false;
      }
    if ( operation.MultiplyWithTimeIncrement() ) factor *= time_increment;
    return true;
 }



/**
   Combines the operators into the linear algebraic system A x = b of a time step.

   Default equation (first-order upwind, implicit), with the pore volumes PV, the upwinded flows L and the sources q:

     ( PV + dt L ) c1 = PV c0 + dt q c0

   The operators are not assembled here, except for those that depend on the state: their matrices exist and share
   the sparsity pattern of A, so that A is a weighted sum of their coefficient arrays. The finite volumes truncated
   by the model boundary are balanced thereafter, see BalanceFlowsThroughTruncatedBoundaryFiniteVolumes().
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::Accumulate( double time_increment )
 {
    if ( !is_set_up_ ) SetUp();
    Assemble( OPERATOR_DEPENDENCE::STATE );

    // the transport variable at the old time level, for the nodes of the domain and the external nodes
    const auto& domain( User()->ComputationDomain() );
    size_t row(0U);
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) old_values_[row++] = (*nit)->Read( User()->Notation.key_C0 );
    for ( const Node<dim>* const node : dofs_.ExternalNodes() )       old_values_[row++] = node->Read( User()->Notation.key_C0 );

    SystemMatrix&    lhs( User()->LinearSystem().LHS );
    vector<double>&  rhs( User()->LinearSystem().RHS );
    const Eigen::Map<const Eigen::VectorXd>  c0( old_values_.data(), static_cast<Eigen::Index>( old_values_.size() ) );
    Eigen::Map<Eigen::VectorXd>              b( rhs.data(), static_cast<Eigen::Index>( rhs.size() ) );

    // A = sum of the matrix operators of the lefthand side
    lhs.coeffs().setZero();
    for ( const AssembledOperator& op : lhs_operators_ ) {
         double factor;
         if ( Factor( *op.operation, time_increment, factor ) ) lhs.coeffs() += factor * op.matrix.coeffs();
      }
    BalanceFlowsThroughTruncatedBoundaryFiniteVolumes( lhs, time_increment );

    // b = sum of the matrix operators of the righthand side, applied to the old values ...
    b.setZero();
    for ( const AssembledOperator& op : rhs_operators_ ) {
         double factor;
         if ( Factor( *op.operation, time_increment, factor ) ) b.noalias() += factor * ( op.matrix * c0 );
      }
    // ... plus the vector operators
    for ( auto et=User()->RHS_OperatorsBegin(); et!= User()->RHS_OperatorsEnd(); ++et ) {
         double factor;
         if ( !Factor( (*et).first, time_increment, factor ) ) continue;
         fill( work_.begin(), work_.end(), 0. );
         OperatorVector<dim> target( work_, dofs_ );
         for ( auto it=domain.CellsBegin(); it!=domain.CellsEnd(); ++it ) (*et).second->AccumulateStencil( *(*it), target );
         for ( auto it=User()->HaloCellsBegin(); it!=User()->HaloCellsEnd(); ++it ) (*et).second->AccumulateStencil( *(*it), target );
         b += factor * Eigen::Map<const Eigen::VectorXd>( work_.data(), static_cast<Eigen::Index>( work_.size() ) );
      }
 }



/**
    Net outflow through the facets of the finite volumes that are truncated by the model boundary, from the
    volumetric flows stored on the cells of the domain and its halo ('facet flux').
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::BalanceTruncatedFiniteVolumes()
 {
    const auto& domain( User()->ComputationDomain() );
    vector<double> balance( dofs_.Size(), 0. );
    auto add_cell = [&]( const Element<dim>& cell ) {
        for ( uint32_t i{0U}; i<cell.Facets(); ++i ) {
             const double flow( cell.Read( i, 0U, User()->Notation.key_ff ) );
             balance[ dofs_( cell.N( cell.FV()->InsideNode(i) ) ) ]  += flow;
             balance[ dofs_( cell.N( cell.FV()->OutsideNode(i) ) ) ] -= flow;
          }
      };
    for ( auto it=domain.CellsBegin(); it!=domain.CellsEnd(); ++it ) add_cell( *(*it) );
    for ( auto it=User()->HaloCellsBegin(); it!=User()->HaloCellsEnd(); ++it ) add_cell( *(*it) );

    truncated_rows_.clear();
    truncated_balance_.clear();
    for ( auto nit=domain.PerimeterNodesBegin(); nit!=domain.NodesEnd(); ++nit )
      if ( (*nit)->AtBoundary() != NOT ) {
           truncated_rows_.push_back( (*nit)->Idx() );
           truncated_balance_.push_back( balance[ (*nit)->Idx() ] );
        }
 }



/**
    The finite volumes at the model boundary are truncated: of the flows through their surface, only those through
    the facets inside the cells are in the matrix. Their balance b (net outflow through these facets) is the flow
    that enters (b > 0) or leaves (b < 0) through the boundary. It is taken to carry the concentration of the
    finite volume at the new time level,

      A_ii -= dt b ,

    so that 1. an outflow through the boundary removes the transport variable, 2. an inflow neither dilutes nor
    concentrates (a prescribed inflow concentration is a Dirichlet condition, see
    Integrator::AssignEssentialConditions()), and 3. a divergence of the flow at a no-flow boundary has no effect.
    A constant concentration therefore stays constant.

    Perimeter nodes of the domain off the model boundary are not truncated: the halo cells complete their finite
    volumes, and what they exchange with the external nodes is in the matrix.

    @attention uses the facet flows as they were when the volumetric flows were updated last, UpdateFlowOperators()
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::BalanceFlowsThroughTruncatedBoundaryFiniteVolumes( SystemMatrix& lhs, double time_increment ) const
 {
    for ( size_t i{0U}; i<truncated_rows_.size(); ++i ) {
         const Eigen::Index row( static_cast<Eigen::Index>( truncated_rows_[i] ) );
         lhs.coeffRef( row, row ) -= time_increment * truncated_balance_[i];
      }
 } // end BalanceFlowsThroughTruncatedBoundaryFiniteVolumes

template class Accumulator<3U,ImplicitTransport>;

} // end csmp
