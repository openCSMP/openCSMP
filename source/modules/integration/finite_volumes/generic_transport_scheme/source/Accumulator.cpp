// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Accumulator.h"
#include "IntegralEquation.h"
#include "ImplicitTransport.h"
#include "Region.h"
#include "ErrorHandler.h"

using namespace std;

namespace csmp {


/**
  Should use information from equation to define computational problem (solution variables etc.)
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::SetUp() 
{
   // sizing the linear algebraic system
   User()->ComputationDomain().UpdateMemberIndexes();
   User()->LinearSystem().Resize( User()->ComputationDomain().Nodes() );
   
   // filling the solution vector with the current value of the transport variable
   size_t node_counter(0U);
   for ( typename vector<Node<dim>*>::const_iterator
         nit=User()->ComputationDomain().NodesBegin(); nit!=User()->ComputationDomain().NodesEnd(); ++nit )
     User()->LinearSystem().X[node_counter++] = (*nit)->Read( User()->Notation.key_C0 );
   
}


/**
   Builds the linear algebraic system A x = b for one time step from the operators of the equation.

   Default equation (first-order upwind, implicit):

     PV c1 + dt ( outflow c1 - inflow c1_upstream ) = PV c0 + dt source c0

     1. pore volume into the diagonal of the matrix
     2. upwinded flows times dt, coupling diagonal with off-diagonal and outgoing flows into the diagonal
     3. pore volume times concentration into the righthand side
     4. sources and sinks times dt into the righthand side

   Matrix and righthand side are emptied first. The operators are accumulated stencil by stencil in the order of
   their Operation (execution level, operation type, name), for the cells of the domain and its halo stencils.
   The finite volumes truncated by the perimeter of the domain are balanced thereafter, see
   BalanceFlowsThroughTruncatedBoundaryFiniteVolumes().
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::Accumulate( double time_increment )
 {
    ErrorHandler& error_handler( ErrorHandler::Instance() );
    SparseMatrix&   lhs( User()->LinearSystem().LHS );
    vector<double>& rhs( User()->LinearSystem().RHS );
    for ( size_t row{0U}; row<lhs.Rows(); ++row ) lhs.ZeroRow( row ); // SparseMatrix::Zero() would remove the rows as well
    fill( rhs.begin(), rhs.end(), 0. );

    // factor that imposes the operation on an operator; multiplication and division are not available
    auto factor_of = [&error_handler,time_increment]( const Operation& operation, bool& skip ) {
        double factor(1.);
        skip = false;
        switch( operation.OperationType() ) {
             case SUBTRACT: factor = -1.;
               break;
             case MULTIPLY:
             case DIVIDE:
                  operation.Out();
                  error_handler.Note( ERROR, "Accumulator<dim,USER>::Accumulate", "MULTIPLY and DIVIDE are not implemented; operator skipped" );
                  skip = true;
               break;
             default: factor = 1.; // = ADD
          }
        if ( operation.MultiplyWithTimeIncrement() ) factor *= time_increment;
        return factor;
      };

    // matrix operators
    for ( typename GoverningEquation<dim>::MatrixOperatorConstIterator
          et=User()->LHS_OperatorsBegin(); et!= User()->LHS_OperatorsEnd(); ++et ) {
         bool skip;
         const double factor( factor_of( (*et).first, skip ) );
         if ( skip ) continue;
         (*et).second->Factor( factor );
         AccumulateByStencil( User()->ComputationDomain().CellsBegin(), User()->ComputationDomain().CellsEnd(),
                              (*et).second.get(), lhs );
         if ( User()->HasHaloStencils() )
           AccumulateByStencil( User()->HaloCellsBegin(), User()->HaloCellsEnd(), (*et).second.get(), lhs );
      }

    // vector operators
    for ( typename GoverningEquation<dim>::VectorOperatorConstIterator
          et=User()->RHS_OperatorsBegin(); et!= User()->RHS_OperatorsEnd(); ++et ) {
         bool skip;
         const double factor( factor_of( (*et).first, skip ) );
         if ( skip ) continue;
         (*et).second->Factor( factor );
         AccumulateByStencil( User()->ComputationDomain().CellsBegin(), User()->ComputationDomain().CellsEnd(),
                              (*et).second.get(), rhs );
         if ( User()->HasHaloStencils() )
           AccumulateByStencil( User()->HaloCellsBegin(), User()->HaloCellsEnd(), (*et).second.get(), rhs );
      }

    // boundary of solution domain
    BalanceFlowsThroughTruncatedBoundaryFiniteVolumes( lhs, rhs, time_increment );
 }



/**
    The finite volumes on the perimeter of the computational domain are truncated: of the flows through their
    surface, only those through the facets inside the cells of the domain are in the matrix. Their balance b (net
    outflow through these facets) is the flow that enters (b > 0) or leaves (b < 0) through the perimeter. It is
    taken to carry the concentration of the finite volume at the new time level,

      A_ii -= dt b ,

    so that 1. an outflow through the perimeter removes the transport variable, 2. an inflow neither dilutes nor
    concentrates (a prescribed inflow concentration is a Dirichlet condition, see
    Integrator::AssignEssentialConditions()), and 3. a divergence of the flow at a no-flow boundary has no effect.
    A constant concentration therefore stays constant.

    Perimeter nodes off the model boundary are left alone if the domain has halo stencils, which complete their
    finite volumes.

    @attention uses the facet fluxes stored on the cells ('facet flux'), see UpdateFluxesAndFluxBalances()
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::BalanceFlowsThroughTruncatedBoundaryFiniteVolumes( SparseMatrix& lhs,
                                                                               vector<double>& rhs,
                                                                               double time_increment )
 {
    const auto& domain( User()->ComputationDomain() );
    const auto  nodes_end( domain.NodesEnd() );
    for ( auto nit=domain.PerimeterNodesBegin(); nit!=nodes_end; ++nit )
      {
         const Node<dim>* const node( *nit );
         if ( node->AtBoundary() == NOT && User()->HasHaloStencils() ) continue;

         double balance(0.);
         for ( auto t=0U; t<node->Parents(); ++t ) {
              const Element<dim>* const parent( node->Parent(t) );
              if ( !domain.Contains( parent ) ) continue; // no flux was computed for cells outside the domain
              const auto sector( node->ParentNodeNumber(t) );
              for ( auto j{0U}; j<parent->FV()->FacetsPerSector(sector); ++j ) {
                   const auto   facet( parent->FV()->FacetSurroundingSector( sector, j ) );
                   const double sign( sector == parent->FV()->InsideNode(facet) ? 1. : -1. );
                   balance += sign * parent->Read( facet, 0U, User()->Notation.key_ff );
                }
           }
         lhs.Add( node->Idx(), node->Idx(), -time_increment * balance );
      }
 } // end BalanceFlowsThroughTruncatedBoundaryFiniteVolumes



/**
    Accumulates lefthand-side = matrix A of the equation A x = b
*/
template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::AccumulateByStencil( typename vector<Element<dim>*>::const_iterator first, 
                                                           typename vector<Element<dim>*>::const_iterator last,
                                                           const MatrixOperator<dim>* const mat_op,
                                                           SparseMatrix& lhs ) const
 {
   const typename vector<Element<dim>*>::const_iterator cells_end(last);
   // accumulation
   while( first != cells_end ) {
        mat_op->AccumulateStencil( *(*first), lhs );
        first++;
     }

 } // end AccumulateByStencil



template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::AccumulateByStencil( typename vector<Element<dim>*>::const_iterator first, 
                                                           typename vector<Element<dim>*>::const_iterator last,
                                                           const VectorOperator<dim>* const vec_op,
                                                           vector<double>& rhs ) const
 {
   const typename vector<Element<dim>*>::const_iterator cells_end(last);
   // accumulation
   while( first != cells_end ) {
        vec_op->AccumulateStencil( *(*first), rhs );
        first++;
     }

 } // end AccumulateByStencil




template<uint32_t dim, template<uint32_t> class USER>
void Accumulator<dim,USER>::AccumulateByFiniteVolume( typename std::vector<Node<dim>*>::const_iterator nit,
                                                                typename std::vector<Node<dim>*>::const_iterator end,
                                                                const MatrixOperator<dim>* const mat_op, ///< modified to contain operation information
                                                                SparseMatrix& lhs ) const
{
   const typename std::vector<Node<dim>*>::const_iterator  nodes_end(end);
   while( nit != nodes_end ) {
        mat_op->AccumulateFiniteVolume( *(*nit), lhs );
        nit++;
     } 
  
} // end AccumulateByFiniteVolume


template<uint32_t dim,template<uint32_t> class USER>
void Accumulator<dim,USER>::AccumulateByFiniteVolume( typename std::vector<Node<dim>*>::const_iterator nit,
                                                                typename std::vector<Node<dim>*>::const_iterator end,
                                                                const VectorOperator<dim>* const vec_op, ///< modified to contain operation information
                                                                std::vector<double>& rhs ) const
{
   const typename std::vector<Node<dim>*>::const_iterator nodes_end(end);
   while( nit != nodes_end ) {
        vec_op->AccumulateFiniteVolume( *(*nit), rhs );
        nit++;
     } 
  
} // end AccumulateByFiniteVolume

  
template class Accumulator<3U,ImplicitTransport>;

} // end csmp

