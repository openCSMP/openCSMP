// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "IntrepidInterface_Test.h"
#include "IntrepidInterface.h"
#include "ModelTopology.h"
#include "VSet.h"
#include "Model.h"
#include "Boundary.h"
#include "Node.h"
#include "Element.h"
#include "Box.h"
#include "Exception.h"

#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <set>
#include <vector>

using namespace std;

namespace csmp {

namespace {

/// number of elements of a region in the topology; 0 if there is no such region
size_t cellsOfDomain( const ModelTopology& topology, const char* name )
 {
    try {
        return static_cast<size_t>( distance( topology.CellsOfDomainBegin( name ), topology.CellsOfDomainEnd( name ) ) );
      }
    catch ( const csmp::Exception& ) {
        return 0;
      }
 }

/// 6 x volume of the tetrahedral element of the vset
double sixfoldVolume( const VSet<3U>& vset, size_t elmt )
 {
    double edge[3][3];
    const size_t first{ vset.Plist( elmt, 0 ) };
    for ( uint32_t k{1U}; k<4U; ++k ) {
         const size_t node{ vset.Plist( elmt, k ) };
         edge[k-1][0] = vset.Px( node ) - vset.Px( first );
         edge[k-1][1] = vset.Py( node ) - vset.Py( first );
         edge[k-1][2] = vset.Pz( node ) - vset.Pz( first );
      }
    return   ( edge[0][1]*edge[1][2] - edge[0][2]*edge[1][1] ) * edge[2][0]
           + ( edge[0][2]*edge[1][0] - edge[0][0]*edge[1][2] ) * edge[2][1]
           + ( edge[0][0]*edge[1][1] - edge[0][1]*edge[1][0] ) * edge[2][2];
 }

} // anonymous namespace




void IntrepidInterface_Test::run()
 {
    Test_RepairAndBoxBoundaries();
    Test_NoRepairNoBoxBoundaries();
    Test_MeshWithoutDefects();
 }




/**
    Writes a mesh in the coordinates of GeoModeller (x = easting, y = northing, z = elevation): n x n x n unit cubes (n = 3) with six tetrahedra each (Kuhn subdivision, conforming), in region
    'Tetrahedra 1' below and 'Tetrahedra 2' above the plane z = 1. The top nodes are moved up by different amounts, so
    that the top surface is uneven. Triangles:
    - on the outside, in the regions 11 (x min), 12 (x max), 13 (y min), 14 (y max), 15 (z min) and 16 / 17 (top, two regions);
    - on the plane z = 1 inside of the block, in region 20.

    With defects, the file also contains
    - a tetrahedron without volume (four nodes of the bottom), which lies on the outside of the mesh,
    - a tetrahedron with inverted node order,
    - a triangle without area (three nodes on a line),
    - a triangle that is not a face of a tetrahedron,
    - an outside face without a triangle (one triangle of the top is left out),
    - a node that is not part of an element.
*/
uint32_t IntrepidInterface_Test::WriteMesh( const string& file_name, bool with_defects ) const
 {
    const uint32_t n{3U};
    auto node = [n]( uint32_t i, uint32_t j, uint32_t k ) { return static_cast<size_t>( i + (n+1U)*( j + (n+1U)*k ) ); };

    vector<array<double,3>> points;
    for ( uint32_t k{0U}; k<=n; ++k )
      for ( uint32_t j{0U}; j<=n; ++j )
        for ( uint32_t i{0U}; i<=n; ++i ) {
             double z{ static_cast<double>(k) };
             if ( k == n ) z += 0.1 * static_cast<double>( 1U + (i + 2U*j) % 3U ); // uneven top
             points.push_back( { static_cast<double>(i), static_cast<double>(j), z } );
          }

    // tetrahedra: the six paths from the corner (0,0,0) to the corner (1,1,1) of each cube along its edges
    vector<pair<array<size_t,4>,int>> tetrahedra;
    const uint32_t permutations[6][3] = { {0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0} };
    for ( uint32_t k{0U}; k<n; ++k )
      for ( uint32_t j{0U}; j<n; ++j )
        for ( uint32_t i{0U}; i<n; ++i )
          for ( const auto& permutation : permutations ) {
               uint32_t ijk[3] = { i, j, k };
               array<size_t,4> tet;
               tet[0] = node( ijk[0], ijk[1], ijk[2] );
               for ( uint32_t step{0U}; step<3U; ++step ) {
                    ijk[ permutation[step] ]++;
                    tet[step+1] = node( ijk[0], ijk[1], ijk[2] );
                 }
               // positive volume
               const auto& a = points[tet[0]]; const auto& b = points[tet[1]]; const auto& c = points[tet[2]]; const auto& d = points[tet[3]];
               const double u[3] = { b[0]-a[0], b[1]-a[1], b[2]-a[2] }, v[3] = { c[0]-a[0], c[1]-a[1], c[2]-a[2] }, w[3] = { d[0]-a[0], d[1]-a[1], d[2]-a[2] };
               const double volume6 = ( u[1]*v[2]-u[2]*v[1] )*w[0] + ( u[2]*v[0]-u[0]*v[2] )*w[1] + ( u[0]*v[1]-u[1]*v[0] )*w[2];
               if ( volume6 < 0. ) swap( tet[1], tet[2] );
               tetrahedra.emplace_back( tet, k == 0U ? 1 : 2 );
            }

    // triangles: faces that belong to one tetrahedron (outside), and faces in the plane z = 1
    map<array<size_t,3>,uint32_t> tetrahedra_of_face;
    for ( const auto& tet : tetrahedra )
      for ( uint32_t f{0U}; f<4U; ++f ) {
           array<size_t,3> face{ tet.first[(f+1U)%4U], tet.first[(f+2U)%4U], tet.first[(f+3U)%4U] };
           sort( face.begin(), face.end() );
           tetrahedra_of_face[ face ]++;
        }
    auto ijk_of = [n]( size_t number, uint32_t axis ) {
         const uint32_t i = static_cast<uint32_t>( number % (n+1U) ), j = static_cast<uint32_t>( ( number / (n+1U) ) % (n+1U) ),
                        k = static_cast<uint32_t>( number / ( (n+1U)*(n+1U) ) );
         return axis == 0U ? i : ( axis == 1U ? j : k );
      };
    auto all_at = [&ijk_of]( const array<size_t,3>& face, uint32_t axis, uint32_t value ) {
         return ijk_of( face[0], axis ) == value && ijk_of( face[1], axis ) == value && ijk_of( face[2], axis ) == value;
      };
    vector<pair<array<size_t,3>,int>> triangles;
    bool left_out_one_of_the_top{ false };
    for ( const auto& face : tetrahedra_of_face ) {
         int region{0};
         if ( face.second == 1U ) {
              if      ( all_at( face.first, 0U, 0U ) ) region = 11;
              else if ( all_at( face.first, 0U, n  ) ) region = 12;
              else if ( all_at( face.first, 1U, 0U ) ) region = 13;
              else if ( all_at( face.first, 1U, n  ) ) region = 14;
              else if ( all_at( face.first, 2U, 0U ) ) region = 15;
              else region = ( ijk_of( face.first[0], 0U ) < 2U ) ? 16 : 17; // top
              if ( with_defects && region == 17 && !left_out_one_of_the_top ) { left_out_one_of_the_top = true; continue; }
           }
         else if ( all_at( face.first, 2U, 1U ) ) region = 20;
         if ( region > 0 ) triangles.emplace_back( face.first, region );
      }

    if ( with_defects ) {
         // tetrahedron without volume: the four bottom nodes of the first cube
         tetrahedra.emplace_back( array<size_t,4>{ node(0,0,0), node(1,0,0), node(1,1,0), node(0,1,0) }, 1 );
         // inverted tetrahedron
         swap( tetrahedra[5].first[0], tetrahedra[5].first[1] );
         // triangle without area: three nodes on a line
         triangles.emplace_back( array<size_t,3>{ node(0,0,0), node(1,0,0), node(2,0,0) }, 13 );
         // triangle that is not a face of a tetrahedron
         triangles.emplace_back( array<size_t,3>{ node(0,0,0), node(2,1,1), node(1,3,2) }, 16 );
         // node without elements, inside of the block
         points.push_back( { 0.5, 0.25, 0.3 } );
      }

    ofstream file( file_name );
    file <<"MeshVersionFormatted 1\nDimension 3\nVertices\n"<< points.size() <<"\n";
    for ( const auto& point : points ) file << point[0] <<" "<< point[1] <<" "<< point[2] <<" 0\n";
    file <<"Triangles\n"<< triangles.size() <<"\n";
    for ( const auto& triangle : triangles )
      file << triangle.first[0]+1 <<" "<< triangle.first[1]+1 <<" "<< triangle.first[2]+1 <<" "<< triangle.second <<"\n";
    file <<"Tetrahedra\n"<< tetrahedra.size() <<"\n";
    for ( const auto& tet : tetrahedra )
      file << tet.first[0]+1 <<" "<< tet.first[1]+1 <<" "<< tet.first[2]+1 <<" "<< tet.first[3]+1 <<" "<< tet.second <<"\n";
    file <<"End\n";
    return n;
 }




/**
    Reads the mesh with defects, repairing it without asking.
    Asserted:
    - the defective elements and the node without elements are gone, the missing triangle of the top is back: the VSet
      holds the elements and nodes of the block,
    - all tetrahedra have a positive volume,
    - the coordinates are converted to the CSMP convention: x = easting, y = elevation (z in the file), z = -northing
      (-y in the file),
    - the triangles on the outside are in the regions LEFT (min x), RIGHT (max x), BOTTOM (min y), TOP (max y, uneven),
      BACK (min z) and FRONT (max z) as defined in Box.h, each with 2 n^2 triangles; the regions 11 to 17 of the file
      are gone, the surface inside (region 20) is still there,
    - the BOX_BOUNDARY flags of the nodes: 8 corners, 12 (n-1) nodes on edges, 6 (n-1)^2 on sides, (n-1)^3 flagged NOT,
    - the model built from this has the six boundaries with 12 n^2 faces in total.
*/
void IntrepidInterface_Test::Test_RepairAndBoxBoundaries()
 {
    const string file_name( "IntrepidInterface_Test_defects.mesh" );
    const uint32_t n{ WriteMesh( file_name, true ) };
    const size_t tets{ 6U*n*n*n }, side{ 2U*n*n }, nodes{ (n+1U)*(n+1U)*(n+1U) };

    IntrepidInterface  interface;
    VSet<3U>           vset;
    ModelTopology      topology( true );
    interface.Read( file_name.c_str(), vset, topology, IntrepidInterface::REPAIR );

    _test( vset.Vertices() == nodes );
    _test( vset.Elements() == tets + 7U*side );

    size_t tetrahedra{0}, not_positive{0};
    for ( size_t e{0}; e<vset.Elements(); ++e )
      if ( vset.ElementType(e) == ISOPARAMETRIC_LINEAR_TETRAHEDRON ) {
           tetrahedra++;
           if ( sixfoldVolume( vset, e ) <= 0. ) not_positive++;
        }
    _test( tetrahedra == tets );
    _test( not_positive == 0 );

    // regions
    _test( topology.BoxShapedModel() );
    for ( const char* name : { "LEFT", "RIGHT", "FRONT", "BACK", "BOTTOM", "TOP" } )
      _test( cellsOfDomain( topology, name ) == side );
    for ( const char* name : { "Region Triangles 11", "Region Triangles 12", "Region Triangles 13", "Region Triangles 14",
                               "Region Triangles 15", "Region Triangles 16", "Region Triangles 17", "Region Triangles added by repair" } )
      _test( cellsOfDomain( topology, name ) == 0 );
    _test( cellsOfDomain( topology, "Region Triangles 20" ) == side );
    _test( cellsOfDomain( topology, "Region Tetrahedra 1" ) == 6U*n*n );
    _test( cellsOfDomain( topology, "Region Tetrahedra 2" ) == 6U*n*n*(n-1U) );

    // the coordinates are those of CSMP: x from 0 to n, y (elevation) from 0 to above n, z (pointing south) from -n to 0
    _test( vset.X_Range().first == 0. && vset.X_Range().second == static_cast<double>(n) );
    _test( vset.Y_Range().first == 0. && vset.Y_Range().second > static_cast<double>(n) );
    _test( vset.Z_Range().first == -static_cast<double>(n) && vset.Z_Range().second == 0. );

    // the sides are where Box.h puts them
    auto misplaced = [&]( const char* name, uint32_t axis, double value ) {
         size_t wrong{0};
         for ( auto it=topology.CellsOfDomainBegin( name ); it!=topology.CellsOfDomainEnd( name ); ++it )
           for ( auto nit=vset.PlistBegin(*it); nit!=vset.PlistEnd(*it); ++nit ) {
                const double coordinate{ axis == 0U ? vset.Px(*nit) : ( axis == 1U ? vset.Py(*nit) : vset.Pz(*nit) ) };
                if ( coordinate != value ) wrong++;
             }
         return wrong;
      };
    _test( misplaced( "LEFT",   0U, 0. ) == 0 );
    _test( misplaced( "RIGHT",  0U, static_cast<double>(n) ) == 0 );
    _test( misplaced( "BOTTOM", 1U, 0. ) == 0 );
    _test( misplaced( "BACK",   2U, -static_cast<double>(n) ) == 0 ); // min z: the northern side
    _test( misplaced( "FRONT",  2U, 0. ) == 0 );                      // max z: the southern side
    size_t below_top{0};
    for ( auto it=topology.CellsOfDomainBegin( "TOP" ); it!=topology.CellsOfDomainEnd( "TOP" ); ++it )
      for ( auto nit=vset.PlistBegin(*it); nit!=vset.PlistEnd(*it); ++nit )
        if ( vset.Py(*nit) < static_cast<double>(n) ) below_top++;
    _test( below_top == 0 );

    // BOX_BOUNDARY flags of the nodes
    size_t corners{0}, on_edges{0}, on_sides{0}, not_flagged{0}, others{0};
    for ( size_t i{0}; i<vset.Vertices(); ++i ) {
         const BOX_BOUNDARY flag{ static_cast<BOX_BOUNDARY>( vset.BFlag(i) ) };
         if      ( isCorner( flag ) ) corners++;
         else if ( isEdge( flag ) )   on_edges++;
         else if ( isSide( flag ) )   on_sides++;
         else if ( flag == NOT )      not_flagged++;
         else others++;
      }
    _test( corners == 8 );
    _test( on_edges == 12U*(n-1U) );
    _test( on_sides == 6U*(n-1U)*(n-1U) );
    _test( not_flagged == (n-1U)*(n-1U)*(n-1U) );
    _test( others == 0 );

    // model with boundaries
    Model<3U> model( topology, vset, "CSMP-variables.txt", true );
    _test( model.Boundaries() == 6 );
    size_t faces{0};
    for ( const char* name : { "LEFT", "RIGHT", "FRONT", "BACK", "BOTTOM", "TOP" } ) {
         _test( model.ContainsBoundary( name ) );
         if ( model.ContainsBoundary( name ) ) {
              _test( model.Boundary( name ).Cells() == side );
              faces += model.Boundary( name ).Cells();
           }
      }
    _test( faces == 6U*side );
    _test( model.Mesh().Faces() == 6U*side );
    _test( model.Mesh().Elements() == tets + side );
    _test( model.Mesh().Nodes() == nodes );
 }




/**
    Reads the mesh with defects without repair and without identification of the sides.
    Asserted: the VSet holds all elements and nodes of the file, including the defective ones; the regions have their
    names from the file; no node has a side, edge or corner flag (the outside is flagged IRREGULAR).

    Then reads the repaired mesh as if its coordinates followed the CSMP convention already (CSMP_COORDINATES).
    Asserted: the coordinates are not changed. The uneven side is then at max z (FRONT) and not at the top, so that the
    model is not box-shaped and the regions keep their names from the file.
*/
void IntrepidInterface_Test::Test_NoRepairNoBoxBoundaries()
 {
    const string file_name( "IntrepidInterface_Test_defects.mesh" );
    const uint32_t n{ WriteMesh( file_name, true ) };
    const size_t tets{ 6U*n*n*n }, side{ 2U*n*n }, nodes{ (n+1U)*(n+1U)*(n+1U) };

    IntrepidInterface  interface;
    VSet<3U>           vset;
    ModelTopology      topology( true );
    interface.Read( file_name.c_str(), vset, topology, IntrepidInterface::DO_NOT_REPAIR, false );

    _test( vset.Vertices() == nodes + 1U );                 // with the node without elements
    _test( vset.Elements() == tets + 1U + 7U*side - 1U + 2U ); // one more tetrahedron, one triangle left out, two added

    _test( !topology.BoxShapedModel() );
    _test( cellsOfDomain( topology, "LEFT" ) == 0 );
    _test( cellsOfDomain( topology, "TOP" ) == 0 );
    _test( cellsOfDomain( topology, "Region Triangles 11" ) == side );
    _test( cellsOfDomain( topology, "Region Triangles 13" ) == side + 1U ); // with the triangle without area
    _test( cellsOfDomain( topology, "Region Triangles 20" ) == side );

    size_t irregular{0}, specific{0};
    for ( size_t i{0}; i<vset.Vertices(); ++i ) {
         const BOX_BOUNDARY flag{ static_cast<BOX_BOUNDARY>( vset.BFlag(i) ) };
         if ( flag == IRREGULAR ) irregular++;
         if ( isCorner( flag ) || isEdge( flag ) || isSide( flag ) ) specific++;
      }
    _test( irregular >= nodes - (n-1U)*(n-1U)*(n-1U) );
    _test( specific == 0 );

    // coordinates taken as they are
    VSet<3U>       vset_csmp;
    ModelTopology  topology_csmp( true );
    interface.Read( file_name.c_str(), vset_csmp, topology_csmp, IntrepidInterface::REPAIR, true, IntrepidInterface::CSMP_COORDINATES );
    _test( vset_csmp.Vertices() == nodes );
    _test( vset_csmp.Y_Range().first == 0. && vset_csmp.Y_Range().second == static_cast<double>(n) );
    _test( vset_csmp.Z_Range().first == 0. && vset_csmp.Z_Range().second > static_cast<double>(n) );
    _test( !topology_csmp.BoxShapedModel() );
    _test( cellsOfDomain( topology_csmp, "TOP" ) == 0 );
    _test( cellsOfDomain( topology_csmp, "Region Triangles 11" ) == side );
    _test( cellsOfDomain( topology_csmp, "Region Triangles 16" ) + cellsOfDomain( topology_csmp, "Region Triangles 17" )
           + cellsOfDomain( topology_csmp, "Region Triangles added by repair" ) == side );
 }




/**
    Reads the mesh without defects with the default arguments. Since there are no defects, no question is asked.
    Asserted: nothing is removed or added, and the sides of the box are identified.
*/
void IntrepidInterface_Test::Test_MeshWithoutDefects()
 {
    const string file_name( "IntrepidInterface_Test.mesh" );
    const uint32_t n{ WriteMesh( file_name, false ) };
    const size_t tets{ 6U*n*n*n }, side{ 2U*n*n }, nodes{ (n+1U)*(n+1U)*(n+1U) };

    IntrepidInterface  interface;
    VSet<3U>           vset;
    ModelTopology      topology( true );
    interface.Read( file_name.c_str(), vset, topology );

    _test( vset.Vertices() == nodes );
    _test( vset.Elements() == tets + 7U*side );
    _test( topology.BoxShapedModel() );
    for ( const char* name : { "LEFT", "RIGHT", "FRONT", "BACK", "BOTTOM", "TOP" } )
      _test( cellsOfDomain( topology, name ) == side );
    _test( cellsOfDomain( topology, "Region Triangles 20" ) == side );
    _test( vset.Y_Range().second > static_cast<double>(n) ); // elevation is y
 }

} // csmp
