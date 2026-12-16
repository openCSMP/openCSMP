// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_NODE_MANIFOLD_H
#define CSMP_NODE_MANIFOLD_H

#include "CSMP_definitions.h"
#include "CSMP_global_enumerations.h"
#include "plf_colony.h"

namespace csmp {

struct Index;

template<uint32_t> class NodeManifold;

template<uint32_t> class Node;

  
/**
    @brief: a class that contains pointers to topologically (and most often also physically) collocated nodes.
    SplitBoundaries (node-matching standalone mesh patches connected by interface elements typically consist of NodeManifold objects.
    
    @attention the nodes on the perimeter of a SplitBoundary that terminates in a volume are not duplicated! - therefore they are not manifolds.

    @note A NodeManifold only knows its nodes. As the nodes (which only track their parent Elements), it does not track the
    InterFace objects that contain them; where this information is needed, it is collected from the interfaces (see
    MeshManager::ReplaceElementsByInterFaces()).
*/
template<uint32_t dim>
class NodeManifold {
    public:
      NodeManifold() = default;

      using manifold              = std::vector<Node<dim>*>;
      using manifoldIterator      = typename std::vector<Node<dim>*>::iterator;
      using manifoldConstIterator = typename std::vector<Node<dim>*>::const_iterator;
      
      // CONSTRUCTION AND CONFIGURATION

      /// constructs manifold from Nodes selected by number from within the plf::colony in the MeshManager; node numbers are supplied by manifold_nodes
      NodeManifold( plf::colony<Node<dim> >& nodes, const std::vector<size_t>& manifold_nodes );
      
      /// constructs new Manifold from two nodes on the inside and outside of it; @attention nodes must be assigned to this manifold once it has been constructed
      NodeManifold( Node<dim>& node1, Node<dim>& node2 );

      /// constructs manifold from vector pointer and qualifier pairs
      explicit NodeManifold( const manifold& );

      /// adds node to manifold and connects it to it; if it is already a manifold node, an error is raised
      bool Add( Node<dim>* const );

      /// removes node from the current manifold and sets its manifold pointer to zero because a Node can only belong to a single manifold
      bool Remove( Node<dim>* const ) noexcept;
      
      /// since this cannot be done during construction this separate function is provided to connect the manifold pointers in the nodes to this NodeManifold
      void AssignManifoldToMemberNodes() noexcept;

      /// asscending sort (scalar on Node or Element only) - default is sorted by pointer in sequence entered
      void SortByVariableValue( const Index& scalar_node_variable );

      
      // DIAGNOSTICS

      /// reports geometric role of the manifold inferred from the TOPOTYPEs of the nodes that care contained in the
      ManifoldType Classify() const noexcept;
      
      /// checks whether all nodes in the  manifold have the same location using operator< of point
      bool AreNodesCollocated() const noexcept;
      
      /// checks whether any of the Nodes in the Manifold are connected to each-other and returs these clusters
      std::pair<std::vector<std::vector<Node<dim>*>>,bool> InterConnectedMemberNodes() const noexcept;
      
      
      // MANIFOLD USAGE

      /// number of entries
      uint32_t Branches() const noexcept;

      /// access to node
      Node<dim>* const N( size_t branch ) const noexcept;

      /// outputs manifold state to data structure used to initialise VData
      std::pair<std::vector<size_t>,ManifoldType> Data() const noexcept;

      /// prints out state of the manifold
      void Out() const;

    private:
      manifold branches_;  ///< vector of Node pointers
};


/// check whether through modification of the manifold, the original topology identifier is no longer valid
template<uint32_t dim>
ManifoldType consistencyCheck( const NodeManifold<dim>&, bool verbose );
  
} // end csmp

#endif

