// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_LINEAR_ALGEBRAIC_SYSTEM_H
#define CSMP_LINEAR_ALGEBRAIC_SYSTEM_H

#include "CSMP_definitions.h"

#include <Eigen/SparseCore>

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace csmp {

template<uint32_t> class Node;
template<uint32_t> class Element;
template<uint32_t> class Region;

/// Compressed row storage with sorted columns: the layout of the linear solvers and of CSMP's CompressedRowMatrix.
/// All matrices of a transport scheme share one sparsity pattern, see DegreesOfFreedom::SparsityPattern().
using SystemMatrix = Eigen::SparseMatrix<double,Eigen::RowMajor,int32_t>;

/**
    Entry (row,col) of a matrix in its compressed sparsity pattern. Unlike SystemMatrix::coeffRef(), this never
    inserts an entry: all matrices of a transport scheme must keep the pattern they share, because they are
    combined coefficient array by coefficient array.

    @throws std::out_of_range if the pattern has no such entry
*/
inline double& entryOf( SystemMatrix& matrix, Eigen::Index row, Eigen::Index col )
 {
    const int32_t* const  first( matrix.innerIndexPtr() + matrix.outerIndexPtr()[row] );
    const int32_t* const  last( matrix.innerIndexPtr() + matrix.outerIndexPtr()[row+1] );
    const int32_t* const  found( std::lower_bound( first, last, static_cast<int32_t>(col) ) );
    if ( found == last || *found != static_cast<int32_t>(col) )
      throw std::out_of_range( "csmp::entryOf: the sparsity pattern of the system matrix has no entry for this pair of unknowns" );
    return matrix.valuePtr()[ found - matrix.innerIndexPtr() ];
 }

/**
    Numbering of the unknowns of a transport scheme on a computational domain.

    The nodes (finite volumes) of the domain are numbered with their member index, Node::Idx(), as assigned by
    ModelSubDomain::UpdateMemberIndexes(). If the domain is part of a model, the finite volumes on its perimeter
    extend into cells outside of it. These halo cells have nodes that do not belong to the domain: the external
    nodes. They follow the nodes of the domain in the numbering. Their value is not solved for; their row of the
    linear system is an identity, so that the neighbouring finite volumes of the domain exchange the transport
    variable with them at the value they have in the model.
*/
template<uint32_t dim>
class DegreesOfFreedom {
  public:
    /// numbers the nodes of the domain (its member indexes are updated) and the external nodes of the halo cells
    void SetUp( Region<dim>& domain, const std::vector<Element<dim>*>& halo_cells );

    /// row (= column) of the node in the linear system
    size_t operator()( const Node<dim>* const node ) const;

    size_t Size() const noexcept { return domain_nodes_ + external_nodes_.size(); }
    size_t DomainNodes() const noexcept { return domain_nodes_; }
    /// nodes of the halo cells outside the domain, in the order of their rows (the first has row DomainNodes())
    const std::vector<const Node<dim>*>& ExternalNodes() const noexcept { return external_nodes_; }

    /// matrix with an entry (of value zero) for every pair of nodes that share a cell of the domain or its halo
    SystemMatrix SparsityPattern( const Region<dim>& domain, const std::vector<Element<dim>*>& halo_cells ) const;

  private:
    size_t                                        domain_nodes_ = 0U;
    std::vector<const Node<dim>*>                 external_nodes_;
    std::unordered_map<const Node<dim>*,size_t>   external_rows_;
};

/**
   linear system LHS X = RHS
*/
struct LinearAlgebraicSystem {
    explicit LinearAlgebraicSystem( size_t m_x_n );
    /// sizes the vectors; the matrix gets its size with its sparsity pattern
    void     Resize( size_t m_x_n );

    SystemMatrix         LHS;
    std::vector<double>  RHS;
    std::vector<double>  X;
};

} // end csmp

#endif /* CSMP_LINEAR_ALGEBRAIC_SYSTEM_H */
