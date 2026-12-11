// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_NODE_H
#define CSMP_NODE_H

#include "Box.h"
#include "Point.h"
#include "CSMP_global_enumerations.h"
#include "LocalVariableStorage.h"
#include "NodeParentElementVector.h"

namespace csmp {

template<uint32_t> class Visitor;
template<uint32_t> class Element;
template<uint32_t> class NodeManifold;
class FiniteElement_TestData;

/**
 
@brief Node = lowest class of the model hierarchy.

@author S.K. Matthaei
@author Stephen G. Roberts
@date 1999

@section Node_h_motivation Motivation

Node class in the finite element mesh hierarchy
stores the coordinate of the node point and the variables
associated with the node.
 
@section Node_h_design Design Intent

Mesh vertex with coordinates and associated flags.  
 
 
@section Node_h_participants Participants

Uses Point<> template to represent the coordinate.  
 
 
@section Node_h_collaborations Collaborations

Elements are registered as parents, Faces and InterFaces are not.
 
*/
template<uint32_t dim>
class Node : public LocalVariableStorage<dim,Node> {
  public:

    Node();

    /// custom constructor used when model is reconstructed from binary file
    Node( size_t idx, const Point<dim>&, const LocalVariables&, BOX_BOUNDARY = NOT, TOPOTYPE = MESH_VERTEX );
    
    Node( const Node<dim>& );
    Node<dim>& operator=( const Node<dim>& );

    /// move constructor with semantics for colony
    Node( Node<dim>&& ) noexcept;
    
    Node<dim>& operator=( Node<dim>&& ) noexcept;
    
    ~Node() = default;

    /// compares memory location, idx_, BREP classifier and boundary flag
    bool operator==( const Node<dim>& ) const noexcept;

    /// Local variable storage interface
    PLACEMENT Placement() const noexcept { return NODE; }
    
    /// for node forming part of line elements (2D) or surface elements (3D), method returns a unit normal that represents the average of the normals of the connected elements
    bool UnitNormal( Point<dim>& unrml ) const noexcept;
 
    /// normal to surface mesh at the Node as based on its connectivity with the surrounding nodes on the surface  (cf., computer graphics) TODO: fails for quadrilateral meshes
    Point<dim> VertexNormal( typename std::vector<Node<dim>*>::const_iterator first,
                             typename std::vector<Node<dim>*>::const_iterator last ) const noexcept;

    /// which geometric part of the discretisation of the initial boundary representation (BREP) of the model geometry the node belongs to
    TOPOTYPE Attribute() const noexcept;
    
    /// assign topologic role of the Node in the mesh, i.e., point that prescribes the geometry of a point line, surface etc.
    void Attribute( TOPOTYPE geom_feature ) noexcept;


    // node to parent element connectivity (sorted vector that is searchable)
    
    /// if it is known how many parent elements will have to be assigned this can be done more efficiently with the optional help of this
    void ReserveParentStorage( size_t capacity ) { parents_.Reserve( capacity ); }
    /// assign new parent element where there is a  NOT_INITIALISED  slot in the parent element storage, else adds new one
    void Assign( uint32_t parent_elmt_node_number, Element<dim>* const parent_elmt );
    /// if found, sets matching parent element pointer to nullptr and the corresponding node number to NOT_INITIALIZED
    void Unassign( const Element<dim>* const parent_elmt );
    /// remove all current parent elements
    void EraseParents();

    /// returns how many elements share this node
    uint32_t Parents() const  noexcept;
    /// access to the (0..n-1) parent element
    Element<dim>* Parent( uint32_t ) noexcept;
    const Element<dim>* const Parent( uint32_t ) const noexcept;
    /// the local number of this node within the node-numbering scheme of parent element (and equal to sector number)
    uint32_t ParentNodeNumber( uint32_t parent_element ) const noexcept;
    /// checks whether Element is a parent of the node; call SortParents() first !!!
    bool IsParent( const Element<dim>* const ) const noexcept;
  
    typename std::vector<std::pair<Element<dim>*,short>>::const_iterator ParentElementsBegin() const noexcept
      { return parents_.ParentsBegin(); }
    typename std::vector<std::pair<Element<dim>*,short>>::const_iterator ParentElementsEnd() const noexcept
      { return parents_.ParentsEnd(); }

    // node neighbors (sort vector to make it searchable by binary_search and other stl algorithms)
    
    /// initialises the corner-node to neighbor corner node pointer vector
    void Assign( std::set<Node<dim>*>& neighbor_nodes );

    /// expects a sorted vector without duplicates
    void Assign( std::vector<Node<dim>*>& neighbor_nodes, bool sort_neighbors=false );
    
    /// copies property values from the argument node to the current node
    void CopyPropertyValuesFrom( Node<dim>& ) noexcept;

    /// builds the neighbor connectivity working through higher-dimensional parent element edges that the node is part of; returns new number of neighbors
    uint32_t AssignNodeNeighbors();

    /// removes null pointers and potential duplicates returning the resulting number of neighbors
    uint32_t UpdateNeighbors();
    
    bool IsNeighbor( const Node<dim>* const ) const noexcept;
    void AddNeighbor( Node<dim>* neighbor_node );
    void RemoveNeighbor( const Node<dim>* const neighbor_node );
    /// releases all the memory used
    void EraseNeighbors();
    
    /// the number of corner nodes that this node is directly connected with via segments
    uint32_t Neighbors() const noexcept;
    
    /// access to any of the neighbor nodes
    Node<dim>* Neighbor( uint32_t ) const noexcept;
    
    typename std::vector<Node<dim>*>::const_iterator NeighborsBegin() const noexcept { return neighbor_node_pointers_.begin(); }
    typename std::vector<Node<dim>*>::const_iterator NeighborsEnd() const noexcept { return neighbor_node_pointers_.end(); }
 
     /// check whether a node is neighbor  of this node via linear search algorithm
    bool LinearSearch( Node<dim>* const nptr ) const noexcept
     { return std::find( neighbor_node_pointers_.begin(),
                         neighbor_node_pointers_.end(), nptr ) != neighbor_node_pointers_.end(); }

    /// checks whether a node is neighbor of this node ( since a sorted vector is required call SortNeighbors() first)
    bool BinarySearch( Node<dim>* const nptr ) const noexcept
      { return std::binary_search( neighbor_node_pointers_.begin(), neighbor_node_pointers_.end(), nptr ); }

    ///  to prepare neighbor vector for binary search
    void SortNeighbors() noexcept { sort( neighbor_node_pointers_.begin(), neighbor_node_pointers_.end() ); };
    

    // node manifolds (where nodes have been multiplicated at material interfaces)
    
    /// connects the node to other topologically collocated nodes if any
    void Assign( NodeManifold<dim>& ) noexcept;
    
    /// unassigns any potential manifold
    void Disconnect() noexcept;
    
    /// access to manifold if any; returns nullptr if the node is not a manifold
    bool IsManifold() const noexcept;

    /// access to other topologically collocarted Node objects through manifold if any; returns nullptr if the node is not a manifold
    NodeManifold<dim>* const Manifold() const noexcept;


    // basic functionality of the Node
    
    /// support of the vistor design pattern
    void Accept( csmp::Visitor<dim>& );

    /// on-the-fly 0..n-1 numbering stored in a mutable local variable (therefore const)
    void Idx( size_t id_0_to_n_minus_1 ) const noexcept; // since idx is mutable
    size_t Idx() const noexcept;
    void Coordinate( const Point<dim>& ) noexcept;
    Point<dim> Coordinate() const noexcept;
    /// flagging for box-shaped models: NOT, LEFT, BOTTOM, RIGHT, TOP, BACK, FRONT etc.
    void AtBoundary( BOX_BOUNDARY ) noexcept;
    BOX_BOUNDARY AtBoundary() const noexcept;

    /// accessors/mutators for specific node coordinates x=0, y=1, z=2 (z exists only in 3D)
    double  operator[]( uint32_t i ) const;
    double& operator[]( uint32_t i );
    double& operator()( uint32_t i );
    
    void x( double ) noexcept;
    void y( double ) noexcept;
    void z( double ) noexcept;
    
    double x() const noexcept;
    double y() const noexcept;
    double z() const noexcept;

    /// output current state of class Node
    void Out() const;

  private:
    /// private because these operators are owned by the MeshManager
    template<uint32_t> friend class MeshManager;
    void* operator new( size_t size );
    void  operator delete( void* );
  
  private:
    Point<dim>                     xyz_;                      ///< coordinate array
    mutable size_t                 idx_;                      ///< 0..n-1
    NodeParentElementVector<dim>   parents_;                  ///< parent element pointers and corresponding local node numbers
    std::vector<Node<dim>*>        neighbor_node_pointers_;   ///< corner node to corner node on opposite end of the segment pointer
    NodeManifold<dim>*             manifold_ = nullptr;       ///< node manifold pointer
    BOX_BOUNDARY                   at_boundary_ = NOT;         ///< which model boundary the Node is on
    TOPOTYPE                       BREP_entity_ = MESH_VERTEX; ///< the topologic feature of the boundary representation that the node belongs to
    
    friend class FiniteElement_TestData; // for testing
    friend std::istream& operator >> ( std::istream&, FiniteElement_TestData& );
};


// FUNCTIONS INVOLVING NODES

/// checks whether  Node is contained in the rectangular (or cubic) bounding box defined by the corner points provided
template<uint32_t dim>
bool isWithinBoundingBox( const Point<dim>& pmin, const Point<dim>& pmax, const Node<dim>* const nptr );

/// Erases cells from the vector that have a different dimension than the supplied cell
template<uint32_t dim, template<uint32_t> class CELL>
size_t eraseDifferentDimensionalOrInvalidCells( const CELL<dim>* const cptr, std::vector<CELL<dim>*>& );
                                                     
/// Eliminates surface and line elements from cell range in 3D, and line elements from cell range in 2D.
template<uint32_t dim, template<uint32_t> class CELL>
size_t eraseLowerDimensionalOrInvalidCells( std::vector<CELL<dim>*>& );
                                                     
/// Finds the number of the cell face which consists of the supplied range of nodes.
template<uint32_t dim, template<uint32_t> class CELL>
uint32_t faceWithCornerNodes( const CELL<dim>* const cell_ptr,
                              typename std::vector<Node<dim>*>::const_iterator first,
                              typename std::vector<Node<dim>*>::const_iterator last );

/// Find all parent elements that contain the supplied range of nodes
template<uint32_t dim>
std::vector<Element<dim>*> parentElementsContaining( typename std::vector<Node<dim>*>::const_iterator first,
                                                     typename std::vector<Node<dim>*>::const_iterator last );

/// Finds the 2 higher-dim parent elements that share face identified by its nodes, inner element is reported first; outer next; face-nodes of dim-1 element must be in correct order
template<uint32_t dim> // input corner nodes only
std::pair<std::pair<Element<dim>*,uint32_t>,std::pair<Element<dim>*,uint32_t>>  parentElements( typename std::vector<Node<dim>*>::const_iterator first,
                                                                                                typename std::vector<Node<dim>*>::const_iterator last );

/// Finds the 1 higher-dim parent element of element face on model outside, throws if  face is within the model // USED
template<uint32_t dim> // input corner nodes only
std::pair<Element<dim>*,uint32_t>  parentElement( typename std::vector<Node<dim>*>::const_iterator first,
                                                  typename std::vector<Node<dim>*>::const_iterator last );

/// prints Idx of node and boundary flag values of the nodes that this node is connected with
template<uint32_t dim>
void printNeighbors( const Node<dim>* const );

/// prints current parent information and checks for duplicate parents
template<uint32_t dim>
void printParents( const Node<dim>* const );

/// estimates size of the Node class including dynamically allocated parts
template<uint32_t dim>
size_t sizeOf( const Node<dim>* const );

} // csmp

#endif






