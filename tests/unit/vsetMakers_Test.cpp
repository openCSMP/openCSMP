// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only
//
//  vsetMakers_Test.cpp
//  CSMP++
//
//  Created by A. Paluszny, revised by Stephan Matthai on 29/5/2024 and later.
//

#include "vsetMakers_Test.h"
#include "vsetMakers.h"
#include "CSMP_definitions.h"
#include "CSMP_ElementSpecifications.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "Model.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"

#include <cmath>
#include <functional>
#include <string>

using namespace std;

namespace csmp {

// auxiliary functions
template<uint32_t dim>
vector<vector<uint32_t>> vsetMakers_Test::NodesOfElementFaces( const VSet<dim>& vset, size_t elmt )
 {
    assert( elmt < vset.Elements() );

    const auto n_nbors = distance( vset.PfvertsBegin(elmt), vset.PfvertsEnd(elmt) );
    const auto e_type  = vset.ElementType( elmt );

    vector<vector<uint32_t>> elmt_face_nodes( static_cast<size_t>(n_nbors) );
    cout <<"\nprintNeighboursOfElement: element "<< elmt << endl;
    cout <<"\t"<<"faces and their nodes:"<< endl;
    for ( uint32_t face{0u}; face<n_nbors; ++face ) {
          const uint32_t nodes_per_face = CSMP_ElementSpecifications::NodesPerFaceForElementOfType( e_type, face );
          vector<uint32_t> fnids( nodes_per_face );
          for ( uint32_t n{0U}; n<nodes_per_face; ++n )
            fnids[n] = CSMP_ElementSpecifications::FaceNodeForElementOfType( e_type, face, n );
          // printing the relevant information
          cout <<"\t\t"<< face <<": ";
          for ( const auto& i : fnids ) cout <<" "<< vset.Plist( elmt, i );
          cout << endl;
          elmt_face_nodes[face] = fnids;
      }
    
   return elmt_face_nodes;
    
 } // end NodesOfElementFaces
 
template vector<vector<uint32_t>> vsetMakers_Test::NodesOfElementFaces( const VSet<3>&, size_t );
template vector<vector<uint32_t>> vsetMakers_Test::NodesOfElementFaces( const VSet<2>&, size_t );





/**
    The mesh makers for blocks of 3 x 3 x 3 unit cells, regular and skewed (nodes displaced at random):
    create_Hexahedra_VSet, create_Prism_VSet, create_Pyramid_VSet, create_Pyramid_Hexa_VSet, create_Prism_Hexa_VSet.

    1. No element has a volume <= 0, i.e. the node order of all elements follows the numbering convention.
    2. Every node carries the BOX_BOUNDARY flag of its position in the 4 x 4 x 4 node grid: the eight corners
       CNR1..CNR8, the twelve edges EDGE1..EDGE12, the six sides, and NOT in the interior. With x = i, y = j, z = k:
       LEFT/RIGHT are the sides i = 0 / 3, BOTTOM/TOP j = 0 / 3, BACK/FRONT k = 0 / 3.
    3. Every element face without a neighbour carries the flag of the side that it lies on.
*/
void vsetMakers_Test::Test_BoxMeshes3D()
 {
    // expected flag of the node at the grid position ( i, j, k )
    const auto expected_node_flag = []( long i, long j, long k ) -> int {
        const long last{ 3 };
        const bool x0{ i == 0 }, x1{ i == last }, y0{ j == 0 }, y1{ j == last }, z0{ k == 0 }, z1{ k == last };
        const int  sides{ x0 + x1 + y0 + y1 + z0 + z1 };
        if ( sides == 0 ) return NOT;
        if ( sides == 3 ) {
             if ( z0 ) return y0 ? ( x0 ? CNR1 : CNR2 ) : ( x0 ? CNR4 : CNR3 );
             return y0 ? ( x0 ? CNR5 : CNR6 ) : ( x0 ? CNR8 : CNR7 );
          }
        if ( sides == 2 ) {
             if ( z0 ) { if ( y0 ) return EDGE1;  if ( y1 ) return EDGE3;   return x0 ? EDGE4  : EDGE2;  }
             if ( z1 ) { if ( y0 ) return EDGE9;  if ( y1 ) return EDGE11;  return x0 ? EDGE12 : EDGE10; }
             if ( y0 ) return x0 ? EDGE5 : EDGE6;
             return x0 ? EDGE8 : EDGE7;
          }
        if ( z0 ) return BACK_OUTSIDE;
        if ( z1 ) return FRONT_OUTSIDE;
        if ( y0 ) return BOTTOM_OUTSIDE;
        if ( y1 ) return TOP_OUTSIDE;
        return x0 ? LEFT_OUTSIDE : RIGHT_OUTSIDE;
      };
    // grid index of a coordinate, or -1 if the node is not a grid node (centre nodes of the pyramid meshes);
    // nodes are displaced by less than a quarter of the cell size, in the positive direction
    const auto grid_index = []( double coordinate ) -> long {
        const long index{ std::lround( std::floor( coordinate + 0.25 ) ) };
        return std::fabs( coordinate - static_cast<double>(index) ) < 0.26 ? index : -1;
      };

    struct Maker { std::string name; std::function<void(VSet<3U>&,bool)> make; };
    const std::vector<Maker> makers{
        { "create_Hexahedra_VSet",    []( VSet<3U>& v, bool skewed ) { create_Hexahedra_VSet( v, skewed ); } },
        { "create_Prism_VSet",        []( VSet<3U>& v, bool skewed ) { create_Prism_VSet( v, skewed ); } },
        { "create_Pyramid_VSet",      []( VSet<3U>& v, bool skewed ) { create_Pyramid_VSet( v, skewed ); } },
        { "create_Pyramid_Hexa_VSet", []( VSet<3U>& v, bool skewed ) { create_Pyramid_Hexa_VSet( v, skewed ); } },
        { "create_Prism_Hexa_VSet",   []( VSet<3U>& v, bool skewed ) { create_Prism_Hexa_VSet( v, skewed ); } } };

    for ( const auto& maker : makers )
      for ( const bool skewed : { false, true } )
        {
           VSet<3U> vset;
           maker.make( vset, skewed );
           // variables that some makers attach are not needed here
           auto pit = vset.PropertyValuesBegin();
           while ( pit != vset.PropertyValuesEnd() ) pit = vset.RemoveData( (*pit).first.c_str() );
           Model<3U> model( vset, "CSMP-variables.txt" );
           const Region<3U>& domain( model.Region("Model") );

           size_t inverted_elements{0}, boundary_nodes{0}, wrong_node_flags{0}, outer_faces{0}, wrong_face_flags{0};

           for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
                const Point<3U> xyz( (*nit)->Coordinate() );
                const long i{ grid_index( xyz[0] ) }, j{ grid_index( xyz[1] ) }, k{ grid_index( xyz[2] ) };
                const int  expected{ ( i < 0 || j < 0 || k < 0 ) ? static_cast<int>(NOT) : expected_node_flag( i, j, k ) };
                if ( expected != NOT ) ++boundary_nodes;
                if ( static_cast<int>( (*nit)->AtBoundary() ) != expected ) ++wrong_node_flags;
             }

           for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
                if ( (*eit)->Volume() <= 0. ) ++inverted_elements;
                for ( uint32_t face{0U}; face<(*eit)->FE()->Faces(); ++face ) {
                     if ( (*eit)->Neighbor( face ) != nullptr ) continue;
                     ++outer_faces;
                     // the side on which all nodes of the face lie
                     int expected{ NOT };
                     const auto face_nodes( (*eit)->FE()->NodesOfFace( face ) );
                     for ( uint32_t axis{0U}; axis<3U && expected == NOT; ++axis )
                       for ( const long plane : { 0L, 3L } ) {
                            bool on_plane{ true };
                            for ( const auto n : face_nodes )
                              if ( grid_index( (*eit)->N(n)->Coordinate()[axis] ) != plane ) on_plane = false;
                            if ( !on_plane ) continue;
                            expected = ( axis == 0U ? ( plane == 0 ? LEFT_OUTSIDE   : RIGHT_OUTSIDE )
                                       : axis == 1U ? ( plane == 0 ? BOTTOM_OUTSIDE : TOP_OUTSIDE )
                                                    : ( plane == 0 ? BACK_OUTSIDE   : FRONT_OUTSIDE ) );
                            break;
                         }
                     if ( static_cast<int>( (*eit)->AtBoundary( face ) ) != expected ) ++wrong_face_flags;
                  }
             }

           if ( verbose_ || inverted_elements + wrong_node_flags + wrong_face_flags > 0 )
             cout <<"\nvsetMakers_Test::Test_BoxMeshes3D: "<< maker.name << ( skewed ? ", skewed" : ", regular" )
                  <<": elements with volume <= 0: "<< inverted_elements
                  <<", wrong node flags: "<< wrong_node_flags <<" (of "<< boundary_nodes <<" boundary nodes)"
                  <<", wrong face flags: "<< wrong_face_flags <<" (of "<< outer_faces <<" outer faces)"<< endl;

           _test( inverted_elements == 0 );
           _test( boundary_nodes == 56 );     // 4^3 grid nodes less the 8 in the interior
           _test( wrong_node_flags == 0 );
           _test( outer_faces >= 54 );        // 6 sides of 9 cell faces each; more where cell faces are split
           _test( wrong_face_flags == 0 );
        }
 }



void vsetMakers_Test::run()
 {
    Test_BoxMeshes3D();

    // element neighbor connectivity
    {
       const bool bSkewed{false};
       VSet<3U> vset;
       
       create_Tetra_VSet( vset );
       TestConnectedElementNeighborNumbering( vset );

       create_Prism_VSet( vset, bSkewed ); 
       TestConnectedElementNeighborNumbering( vset );

       create_Pyramid_VSet( vset, bSkewed );
       TestConnectedElementNeighborNumbering( vset );
       
       create_Hexahedra_VSet( vset );
       TestConnectedElementNeighborNumbering( vset );

       create_Pyramid_Hexa_VSet( vset, bSkewed );
       TestConnectedElementNeighborNumbering( vset );

       create_Prism_Hexa_VSet( vset, bSkewed );
       TestConnectedElementNeighborNumbering( vset );

       
       // removing properties that were added to the VSet before
       auto pit = vset.PropertyValuesBegin();
       while ( pit!=vset.PropertyValuesEnd() ) pit = vset.RemoveData( (*pit).first.c_str() );
       ModelTopology topo = create_FracBox( vset );
       TestConnectedElementNeighborNumbering( vset );
    }

    // 2D tests
    {
      VSet<2U> vset;
      // 2D test cases for all element types except simplicies
      ///  Rectangle-shaped MODEL_TINY, consisting of 1 line element two triangles, 1 quadrilateral and 6 face object marking the box boundary.
      const double length_of_sides{5.};
      const bool bSkewed{false};
      create_1Square_VSet( vset, length_of_sides, bSkewed );
      _test( TestConsistencyWithCSMP_Conventions( vset ) );

      /// Rectangle shaped mixed model with 2 intersecting line element regions (USED IN UNIT TESTS)
      ModelTopology topo = create_MeshPatchWithLineElements_VSet( vset );
      _test( TestConsistencyWithCSMP_Conventions( vset ) );
       TestConnectedElementNeighborNumbering( vset );
       auto pit = vset.PropertyValuesBegin();
       while ( pit!=vset.PropertyValuesEnd() ) pit = vset.RemoveData( (*pit).first.c_str() );

      /// model SPLIT22_BASIC with box boundaries (Faces) and one through-going and one internal crossing split boundary (USED IN UNIT TESTS)
       topo = create_BoundarySplitBoundaryPatch( vset );
      _test( TestConsistencyWithCSMP_Conventions( vset ) );
       TestConnectedElementNeighborNumbering( vset );
    }
    
    // 3D test cases
    {
      VSet<3U> vset;
      const bool bSkewed{false};
      create_1Hexahedron_VSet( vset );
      _test( TestConsistencyWithCSMP_Conventions( vset ) );
       auto pit = vset.PropertyValuesBegin();
       while ( pit!=vset.PropertyValuesEnd() ) pit = vset.RemoveData( (*pit).first.c_str() );

      create_1Prism_VSet( vset, bSkewed );
      _test( TestConsistencyWithCSMP_Conventions( vset ) );
    }

 } // end run
 
 


/**
     For single element meshes only.
*/
template<uint32_t dim>
bool vsetMakers_Test::TestConsistencyWithCSMP_Conventions( const VSet<dim>& vset )
 {
    size_t inconsistencies_found{0ul};
    
    // do the neighbor types of the element match
    for (size_t eidx = 0; eidx < vset.Elements(); ++eidx) {
        for (uint32_t j = 0; j < vset.PfvertsSize(eidx); ++j) {
            auto neighbor_idx = vset.Pfvert(eidx, j);
            // If the face has a neighbor
            if (neighbor_idx >= 0 ) {  // numbers below zero indicate no neighbor
                // Check the neighbors of this neighbor
              for ( uint32_t k{0u}; k < vset.PfvertsSize(static_cast<size_t>(neighbor_idx)); ++k) {
                    auto neighbor_of_neighbor_idx = vset.Pfvert(static_cast<size_t>(neighbor_idx), k);

                    // If neighbor_of_neighbor is valid and connected to the current element
                    if ( neighbor_of_neighbor_idx >= 0 && neighbor_of_neighbor_idx == static_cast<int64_t>(eidx) ) {
                        auto etype      = ( vset.HybridElementTypeMesh() == true ) ? vset.ElementType(static_cast<size_t>(neighbor_idx)) : vset.ElementType(0);
                        auto nbor_etype = ( vset.HybridElementTypeMesh() == true ) ? vset.ElementType(static_cast<size_t>(neighbor_of_neighbor_idx)) : vset.ElementType(0);
                        if ( verbose_ )
                             cout << "\nNeighbor " << neighbor_idx << ": "
                                  << parseAbbreviated_FE_Type(etype)
                                  << " is connected to "
                                  << neighbor_of_neighbor_idx << ": "
                                  << parseAbbreviated_FE_Type(nbor_etype);
                                  
                        _test( parseFiniteElementDimension(static_cast<CSMP_FEM_TYPE>(etype)) ==
                               parseFiniteElementDimension(static_cast<CSMP_FEM_TYPE>(nbor_etype)) );
                        if ( parseFiniteElementDimension(static_cast<CSMP_FEM_TYPE>(etype)) !=
                             parseFiniteElementDimension(static_cast<CSMP_FEM_TYPE>(nbor_etype)) )
                          inconsistencies_found++;
                    }
                }
            }
        }
    }
      
    return (inconsistencies_found == 0);

} // end TestConsistencyWithCSMP_Conventions

template bool vsetMakers_Test::TestConsistencyWithCSMP_Conventions( const VSet<3>& );
template bool vsetMakers_Test::TestConsistencyWithCSMP_Conventions( const VSet<2>& );





/// for the supplied vset, method checks whether the assigned neighbor Element objects are contained in the overall element range
template<uint32_t dim>
void vsetMakers_Test::TestConnectedElementNeighborNumbering(  const VSet<dim>& vset )
 {
    const size_t n_elements = vset.Elements();
    for ( size_t eidx{0ul}; eidx<n_elements; ++eidx )
      for ( uint32_t i{0u}; i<vset.PfvertsSize(eidx); ++i ) {
           auto neighbor = vset.Pfvert( eidx, i );
           // testing consistency of element type
           // testing consistency of neighbors
           if ( neighbor >= 0 ) {
                _test( neighbor < static_cast<int64_t>(n_elements) );
                if ( vset.HybridElementTypeMesh() ) {
                  _test( vset.PfvertsSize(static_cast<uint32_t>(neighbor)) == CSMP_ElementSpecifications::NeighborsPerElementOfType( vset.ElementType(static_cast<uint32_t>(neighbor)) ) );
                  _test( vset.PlistSize(static_cast<uint32_t>(neighbor)) == CSMP_ElementSpecifications::NodesPerElementOfType( vset.ElementType(static_cast<uint32_t>(neighbor)) ) );
                  }
             }
        }
 
 } // end TestConnectedElementNeighbors

template void vsetMakers_Test::TestConnectedElementNeighborNumbering(  const VSet<2>& );
template void vsetMakers_Test::TestConnectedElementNeighborNumbering(  const VSet<3>& );


} // end csmp
