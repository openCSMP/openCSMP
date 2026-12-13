// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  LinearAlgebraicSystem.cpp
//  CSMP_GitHub_UnitTests
//
//  Created by Stephan Matthai on 6/8/20.
//

#include "LinearAlgebraicSystem.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"

using namespace std;

namespace csmp {

LinearAlgebraicSystem::LinearAlgebraicSystem( size_t m_x_n )
 : RHS( m_x_n ),
   X( m_x_n )
 {
 }



void LinearAlgebraicSystem::Resize( size_t m_x_n )
 {
    RHS.assign( m_x_n, 0. );
    X.assign( m_x_n, 0. );
 }



template<uint32_t dim>
void DegreesOfFreedom<dim>::SetUp( Region<dim>& domain, const vector<Element<dim>*>& halo_cells )
 {
    domain.UpdateMemberIndexes();
    domain_nodes_ = domain.Nodes();
    external_nodes_.clear();
    external_rows_.clear();
    for ( const Element<dim>* const cell : halo_cells )
      for ( uint32_t i{0U}; i<cell->Nodes(); ++i ) {
           const Node<dim>* const node( cell->N(i) );
           if ( domain.Contains( node ) ) continue;
           if ( external_rows_.emplace( node, domain_nodes_ + external_nodes_.size() ).second )
             external_nodes_.push_back( node );
        }
 }



/// Node::Idx() of a node outside the domain refers to another region, so that the external nodes are looked up first
template<uint32_t dim>
size_t DegreesOfFreedom<dim>::operator()( const Node<dim>* const node ) const
 {
    if ( external_rows_.empty() ) return node->Idx();
    const auto found( external_rows_.find( node ) );
    return found != external_rows_.end() ? found->second : node->Idx();
 }



template<uint32_t dim>
SystemMatrix DegreesOfFreedom<dim>::SparsityPattern( const Region<dim>& domain, const vector<Element<dim>*>& halo_cells ) const
 {
    vector<Eigen::Triplet<double,int32_t> > entries;
    vector<int32_t>                         rows;
    auto add_cell = [&]( const Element<dim>& cell ) {
        rows.resize( cell.Nodes() );
        for ( uint32_t i{0U}; i<cell.Nodes(); ++i ) rows[i] = static_cast<int32_t>( (*this)( cell.N(i) ) );
        for ( const int32_t row : rows )
          for ( const int32_t col : rows ) entries.emplace_back( row, col, 1. );
      };
    for ( auto it=domain.CellsBegin(); it!=domain.CellsEnd(); ++it ) add_cell( *(*it) );
    for ( const Element<dim>* const cell : halo_cells ) add_cell( *cell );
    // nodes without a cell (none are expected) still need their diagonal
    for ( size_t row{0U}; row<Size(); ++row ) entries.emplace_back( static_cast<int32_t>(row), static_cast<int32_t>(row), 1. );

    SystemMatrix pattern( static_cast<Eigen::Index>( Size() ), static_cast<Eigen::Index>( Size() ) );
    // the entries are given a non-zero value, so that no version of Eigen can drop them, and set to zero thereafter
    pattern.setFromTriplets( entries.begin(), entries.end() );
    pattern.makeCompressed();
    pattern.coeffs().setZero();
    return pattern;
 }

template class DegreesOfFreedom<1U>; // the operators are instantiated for one dimension as well
template class DegreesOfFreedom<2U>;
template class DegreesOfFreedom<3U>;

} // end csmp
