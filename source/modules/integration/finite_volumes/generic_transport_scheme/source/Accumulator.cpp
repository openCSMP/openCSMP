// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Accumulator.h"
#include "IntegralEquation.h"
#include "ImplicitTransport.h"
#include "FluidCompressibilitySourceLHS.h"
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
    EvaluateFlowBalances();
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
   the sparsity pattern of A, so that A is a weighted sum of their coefficient arrays. The flow balances
   of the finite volumes are compensated thereafter, see CompensateFlowBalances().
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
    CompensateFlowBalances( lhs, time_increment );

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
    Net outflow through the facets of the finite volumes ('flow balance') and the sum of the magnitudes of these
    flows, from the volumetric flows stored on the cells of the domain and its halo ('facet flux'). The facet flows
    are all that is used, so that nothing is assumed about the permeability (scalar or full tensor) from which the
    velocity was computed.

    The balance is kept for

    - the finite volumes truncated by the model boundary, where it is the flow through the boundary plus any source,
    - all other finite volumes of the domain (complete in the interior, and completed by the halo cells on the
      perimeter), where it is the divergence of the flow: the rate of a source or sink, or what the discretisation
      of the pressure equation leaves. If the equation has a compressibility operator, the divergence is accounted
      for by that operator and the balance of the complete finite volumes is not kept.
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::EvaluateFlowBalances()
 {
    const auto& domain( User()->ComputationDomain() );
    vector<double> balance( dofs_.Size(), 0. );
    throughput_.assign( dofs_.Size(), 0. );
    auto add_cell = [&]( const Element<dim>& cell ) {
        for ( uint32_t i{0U}; i<cell.Facets(); ++i ) {
             const double flow( cell.Read( i, 0U, User()->Notation.key_ff ) );
             const size_t inside( dofs_( cell.N( cell.FV()->InsideNode(i) ) ) );
             const size_t outside( dofs_( cell.N( cell.FV()->OutsideNode(i) ) ) );
             balance[ inside ]  += flow;
             balance[ outside ] -= flow;
             throughput_[ inside ]  += fabs(flow);
             throughput_[ outside ] += fabs(flow);
          }
      };
    for ( auto it=domain.CellsBegin(); it!=domain.CellsEnd(); ++it ) add_cell( *(*it) );
    for ( auto it=User()->HaloCellsBegin(); it!=User()->HaloCellsEnd(); ++it ) add_cell( *(*it) );

    bool compressible( false );
    for ( const auto& op : lhs_operators_ )
      if ( dynamic_cast<const FluidCompressibilitySourceLHS<dim>*>( op.matrix_operator ) != nullptr ) compressible = true;

    flow_balance_.assign( dofs_.Size(), 0. );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      if ( !compressible || (*nit)->AtBoundary() != NOT )
        flow_balance_[ (*nit)->Idx() ] = balance[ (*nit)->Idx() ];
 }



/**
    Of the flows through the surface of a finite volume, only those through the facets inside the cells are in the
    matrix. Their balance b (net outflow through these facets) is the fluid that the finite volume receives from
    (b > 0) or loses to (b < 0) the outside of the mesh:

    - at the model boundary, where the finite volumes are truncated: flow through the boundary. The boundary is open
      only where the variable from which the velocity was computed (fluid pressure) is prescribed; elsewhere it is
      closed, and b is a source or sink at the node or the mismatch mentioned below.
    - in the interior and on halo-completed perimeters: a source (b > 0) or a sink (b < 0), e.g. a well.

    This fluid is taken to carry the value of the finite volume at the new time level,

      A_ii -= dt b .

    1. Fluid that leaves (outflow boundary, sink) removes the transport variable with it. Without this term the
       value climbs, because the upwind matrix holds only the flows that enter such a finite volume.
    2. Fluid that enters (inflow boundary, source) must have a prescribed value: a Dirichlet condition on the
       transport variable at that node, see Integrator::AssignEssentialConditions(), which replaces the row. Where
       none is set, the entering fluid has the value that the node has, i.e. the node keeps its value while fluid
       enters. InflowNodesWithoutPrescribedValue() lists these nodes.
    3. A balance that the discretisation of the pressure equation leaves at a closed finite volume has no effect; a
       constant value stays constant.

    @attention uses the facet flows as they were when the volumetric flows were updated last, UpdateFlowOperators()
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::CompensateFlowBalances( SystemMatrix& lhs, double time_increment ) const
 {
    for ( size_t i{0U}; i<flow_balance_.size(); ++i )
      if ( flow_balance_[i] != 0. ) {
           const Eigen::Index row( static_cast<Eigen::Index>(i) );
           entryOf( lhs, row, row ) -= time_increment * flow_balance_[i];
        }
 } // end CompensateFlowBalances



/**
    Nodes of the computational domain that receive fluid from outside of the mesh, while the transport variable is
    not prescribed there (no Dirichlet condition). Fluid enters from outside where the balance of the facet flows is
    positive and the node

    - has a prescribed fluid pressure (open model boundary or a well with prescribed pressure), or
    - has a positive 'nodal fluid volume source'.

    @param relative_tolerance  balances smaller than this fraction of the flow through the finite volume are ignored
*/
template<uint32_t dim, template<uint32_t> class USER>
vector<const Node<dim>*> Accumulator<dim,USER>::InflowNodesWithoutPrescribedValue( double relative_tolerance ) const
 {
    vector<const Node<dim>*> found;
    if ( !is_set_up_ ) return found;
    const auto& domain( User()->ComputationDomain() );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
         const size_t row( (*nit)->Idx() );
         if ( !( flow_balance_[row] > relative_tolerance * throughput_[row] ) ) continue;
         if ( (*nit)->Status( User()->key_C0 ) == DIRICH ) continue;
         if ( (*nit)->Status( User()->Notation.key_PF ) == DIRICH || (*nit)->Read( User()->Notation.key_NQV ) > 0. )
           found.push_back( *nit );
      }
    return found;
 }

template class Accumulator<3U,ImplicitTransport>;

} // end csmp
