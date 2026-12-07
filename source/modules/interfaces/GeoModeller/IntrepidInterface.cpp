// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "IntrepidInterface.h"
#include "ModelTopology.h"
#include "VSet.h"
#include "Box.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

/**
    Reads a tetrahedron / triangle mesh written by the GeoModeller - CGAL interface (INRIA Medit '.mesh' format) into a
    VSet and a ModelTopology, from which a Model can be constructed.

    @section intrepid_format File format

    @verbatim
    MeshVersionFormatted 1
    Dimension 3
    Vertices
    8
    0 0 0 0          x y z reference (the reference is not used)
    ...
    Triangles
    2
    1 2 3 1          node numbers (starting from 1) and the number of the region
    6 7 8 1
    Tetrahedra
    1
    1 2 3 4 2        node numbers (starting from 1) and the number of the region
    End
    @endverbatim

    The elements become regions named after the element type and the region number in the file, 'Region Tetrahedra 2' or
    'Region Triangles 1'. The region number is also stored as the material number of the element.

    @section intrepid_diagnostics Diagnostics and repair

    The mesh is checked before it is handed on, and the result is always reported. Four kinds of defects are looked for:
    - tetrahedra without volume and triangles without area. These arise where four nodes lie in a plane (three on a line),
      typically because the coordinates were written to the file with too few digits: with six significant digits, a UTM
      northing such as 5.897e+006 is rounded to 10 m. Such elements cannot be integrated (zero Jacobian determinant) and
      lead to NaN in the solution;
    - tetrahedra with inverted node order (negative volume);
    - triangles that are not a face of any tetrahedron, so that they are not connected with the volume mesh;
    - outside faces of the tetrahedral mesh that are not covered by a triangle, i.e. holes in the surfaces that are to
      become the boundaries of the model;
    - nodes that are not part of any element.

    What happens if defects are found is controlled with the argument \p repair:
    - ASK_BEFORE_REPAIR (default): the user is asked on the console whether the mesh shall be repaired (1 = yes, 0 = no).
      If no answer can be read (e.g. non-interactive run), the mesh is repaired and this is reported;
    - REPAIR: the mesh is repaired without asking (for non-interactive use);
    - DO_NOT_REPAIR: the mesh is handed on as it is in the file, with a warning.

    The repair removes the elements without volume or area, exchanges two nodes of the inverted tetrahedra, removes the
    triangles that are not faces of tetrahedra, adds triangles on the outside faces that have none, and removes the nodes
    that are not part of any element afterwards (the remaining nodes are renumbered in this case).
    @note Removing a tetrahedron without volume does not change integrals, and its nodes remain shared by its neighbors.
    However, these neighbors lose their face-neighbor there. The clean solution is to export the mesh with more digits.

    @section intrepid_coordinates Coordinate system

    In 3D CSMP models, x points to the east, y is the elevation and z points to the south (right-handed, see the CSMP
    User Guide). GeoModeller writes x = easting, y = northing and z = elevation. With \p coordinates = EAST_NORTH_UP
    (default), the coordinates are therefore converted when the file is read:
    @verbatim
    x (CSMP) =  x (file)     easting
    y (CSMP) =  z (file)     elevation
    z (CSMP) = -y (file)     pointing south; note that the values are negative for positive northings
    @endverbatim
    This is a rotation, so that distances and the orientation of the elements are preserved. With \p coordinates =
    CSMP_COORDINATES, the file is taken to follow the CSMP conventions already and the coordinates are not changed.

    @section intrepid_boundaries Box boundaries

    The file does not name the boundaries, but they can be found from the geometry (\p identify_box_boundaries, default
    true): the triangles on the outside of the tetrahedral mesh are sorted by the side of the bounding box in which they
    lie, following the definitions in Box.h:
    @verbatim
    LEFT   = min x (west)      RIGHT = max x (east)
    BOTTOM = min y             TOP   = max y (elevation)
    BACK   = min z (north)     FRONT = max z (south)
    @endverbatim
    If all six sides of the bounding box are covered by planar sets of triangles, or if this holds for five of them and
    the remaining triangles on the outside form the upper side (max y), which is uneven then (topography), the model is
    box-shaped in the sense of CSMP: the triangles on the outside are moved from their regions in the file into regions
    with the reserved names LEFT, RIGHT, BOTTOM, TOP, BACK and FRONT, and the BOX_BOUNDARY flags of the nodes are assigned
    accordingly, including edges and corners (ModelTopology::AssignBoxShapedModelFlags()). TOP is the upper surface, also
    if it is not planar.
    Triangle regions on the inside of the model (formation boundaries, faults) keep their names from the file.

    If the boundaries cannot be identified, the regions keep their names from the file and the nodes on the outside of
    the mesh are flagged IRREGULAR (ModelTopology::FlagNodesOfIrregularModel()).

    @section intrepid_model Constructing the model

    Read() also establishes the neighbor connectivity of the elements and the TOPO_TYPE flags of the nodes, so that the
    VSet is complete. The model is then built with
    @code
    IntrepidInterface  geomodel;
    VSet<3U>           vset;
    ModelTopology      model_topology( true );
    geomodel.Read( "model.mesh", vset, model_topology ); // asks before a repair; converts the coordinates
    Model<3U>  model( model_topology, vset, "model-variables.txt", true );
    @endcode
    With 'true' as the last argument, the regions LEFT, RIGHT, ... become Boundary objects (their triangles are replaced by
    Face objects), to which boundary conditions can be applied by name, e.g. in the configuration file read by the
    InputDataManager. This also evaluates a regions file '<file name>-regions.txt', if there is one. With 'false', all
    triangles remain surface elements in regions.

    @param filename name of the mesh file including its extension; becomes the name of the model
    @param vset receives nodes, elements, material numbers, neighbor connectivity, BOX_BOUNDARY and TOPO_TYPE flags
    @param model_topology receives the name of the model and its regions
    @param repair what to do if the mesh has defects, see above
    @param identify_box_boundaries find the sides of a box-shaped model from the geometry, see above
    @param coordinates coordinate system of the file, see above
    @throw std::invalid_argument, std::out_of_range, std::logic_error if the file cannot be read
*/
void IntrepidInterface::Read( const char* filename, VSet<3U>& vset, ModelTopology& model_topology,
                              MESH_REPAIR repair, bool identify_box_boundaries, FILE_COORDINATES coordinates ) const
{
  const string str("IntrepidInterface::Read: ");

  // -----------------------------------------------------------------------------------------------------------------
  // 1. reading the file
  // -----------------------------------------------------------------------------------------------------------------
  struct Cell {
      vector<size_t> nodes;
      size_t         region;       // number of the region in the file
      bool           tetrahedron;  // else: triangle
      bool           keep;
      string         domain;       // name of the region that it is placed into
  };
  vector<array<double,3>>  xyz;
  vector<Cell>             cells;
  {
    ifstream file(filename);
    if (!file.is_open()) throw invalid_argument(str + filename + " file not found");

    string s;
    int dimension;
    getline(file, s);
    file >> s >> dimension;
    if (dimension != 3) throw out_of_range(str + "dimension <> 3");

    size_t n_vertices = 0;
    file >> s;
    if (s != "Vertices") throw invalid_argument(str + "bad file format");
    file >> n_vertices;
    if (n_vertices <= 0) throw logic_error(str + "value not expected");

    xyz.resize( n_vertices );
    int reference;
    for ( size_t i = 0; i<n_vertices; i++ ) {
        file >> xyz[i][0] >> xyz[i][1] >> xyz[i][2] >> reference;
        // CSMP: x to the east, y is the elevation, z to the south (a rotation of easting, northing, elevation)
        if ( coordinates == EAST_NORTH_UP ) {
            const double northing{ xyz[i][1] };
            xyz[i][1] = xyz[i][2];
            xyz[i][2] = -northing;
          }
      }

    string stype;
    while ( file >> stype )
      {
        if (stype == "End") break;
        uint32_t npe = 0; // nodes per element
        if (stype == "Triangles")  npe = 3;
        if (stype == "Tetrahedra") npe = 4;
        if (npe == 0) throw out_of_range(str + "number of nodes");

        size_t n_elem = 0;
        file >> n_elem;
        if (n_elem <= 0) throw out_of_range(str + "value not expected");

        cells.reserve( cells.size() + n_elem );
        for ( size_t i = 0; i<n_elem; i++ )
          {
            Cell cell;
            cell.nodes.resize( npe );
            for ( uint32_t j = 0; j<npe; j++ ) {
                size_t inode;
                file >> inode;
                if ( inode < 1 || inode > n_vertices ) throw out_of_range(str + "node number of an element is out of range");
                cell.nodes[j] = inode - 1; // the node numbers in the file start from 1
              }
            file >> cell.region;
            cell.tetrahedron = ( npe == 4 );
            cell.keep = true;
            cell.domain = "Region " + stype + " " + to_string( cell.region );
            cells.push_back( cell );
          }
      }
    if ( !file ) throw invalid_argument(str + "bad file format; the file ends before 'End'");
  }
  cout <<"\nIntrepidInterface::Read: '"<< filename <<"' read successfully.\n";
  if ( coordinates == EAST_NORTH_UP )
    cout <<"\tThe coordinates (easting, northing, elevation) were converted to the CSMP convention:"
         <<" x = easting, y = elevation, z = -northing (pointing south).\n";

  // -----------------------------------------------------------------------------------------------------------------
  // 2. diagnostics
  // -----------------------------------------------------------------------------------------------------------------
  // 6 x volume of a tetrahedron (signed) or 2 x area of a triangle, and the longest edge from the first node
  auto measure = [&xyz]( const vector<size_t>& nodes, double& longest ) {
      double edge[3][3];
      longest = 0.;
      for ( size_t k = 1; k<nodes.size(); k++ ) {
          for ( int c = 0; c<3; c++ ) edge[k-1][c] = xyz[ nodes[k] ][c] - xyz[ nodes[0] ][c];
          longest = max( longest, sqrt( edge[k-1][0]*edge[k-1][0] + edge[k-1][1]*edge[k-1][1] + edge[k-1][2]*edge[k-1][2] ) );
        }
      const double normal[3] = { edge[0][1]*edge[1][2] - edge[0][2]*edge[1][1],
                                 edge[0][2]*edge[1][0] - edge[0][0]*edge[1][2],
                                 edge[0][0]*edge[1][1] - edge[0][1]*edge[1][0] };
      if ( nodes.size() == 3 ) return sqrt( normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2] );
      return normal[0]*edge[2][0] + normal[1]*edge[2][1] + normal[2]*edge[2][2];
    };
  // no volume (area) relative to the size of the element
  const double relative_tolerance{ 1.0e-12 };
  auto is_degenerate = [&measure,relative_tolerance]( const Cell& cell ) {
      double longest;
      const double m = fabs( measure( cell.nodes, longest ) );
      return cell.tetrahedron ? ( m <= relative_tolerance * longest * longest * longest )
                              : ( m <= relative_tolerance * longest * longest );
    };
  auto face_key = []( size_t a, size_t b, size_t c ) {
      array<size_t,3> key{ a, b, c };
      sort( key.begin(), key.end() );
      return key;
    };
  // the face of a tetrahedron opposite to its node f
  auto face_of_tetrahedron = [&face_key]( const Cell& cell, uint32_t f ) {
      return face_key( cell.nodes[ (f+1)%4 ], cell.nodes[ (f+2)%4 ], cell.nodes[ (f+3)%4 ] );
    };

  vector<bool>  degenerate( cells.size(), false ), inverted( cells.size(), false ), unconnected( cells.size(), false );
  size_t  tetrahedra{0}, triangles{0}, degenerate_tetrahedra{0}, degenerate_triangles{0}, inverted_tetrahedra{0},
          unconnected_triangles{0};
  map<string,size_t>  defects_per_region;
  for ( size_t i = 0; i<cells.size(); i++ ) {
      if ( cells[i].tetrahedron ) tetrahedra++; else triangles++;
      if ( is_degenerate( cells[i] ) ) {
          degenerate[i] = true;
          if ( cells[i].tetrahedron ) degenerate_tetrahedra++; else degenerate_triangles++;
          defects_per_region[ cells[i].domain ]++;
        }
      else if ( cells[i].tetrahedron ) {
          double longest;
          if ( measure( cells[i].nodes, longest ) < 0. ) {
              inverted[i] = true;
              inverted_tetrahedra++;
              defects_per_region[ cells[i].domain ]++;
            }
        }
    }
  // the tetrahedra at each face (all tetrahedra in the file)
  map<array<size_t,3>,vector<size_t>>  tetrahedra_of_face;
  for ( size_t i = 0; i<cells.size(); i++ )
    if ( cells[i].tetrahedron )
      for ( uint32_t f = 0; f<4; f++ ) tetrahedra_of_face[ face_of_tetrahedron( cells[i], f ) ].push_back( i );
  // triangles that are not faces of tetrahedra
  set<array<size_t,3>>  faces_with_triangle;
  for ( size_t i = 0; i<cells.size(); i++ )
    if ( !cells[i].tetrahedron && !degenerate[i] ) {
        const auto key = face_key( cells[i].nodes[0], cells[i].nodes[1], cells[i].nodes[2] );
        if ( tetrahedra > 0 && tetrahedra_of_face.count( key ) == 0 ) {
            unconnected[i] = true;
            unconnected_triangles++;
            defects_per_region[ cells[i].domain ]++;
          }
        else faces_with_triangle.insert( key );
      }
  // The outside faces of the tetrahedral mesh, with the tetrahedron that they belong to:
  // - as it is in the file: faces that belong to a single tetrahedron;
  // - without the tetrahedra that have no volume: faces that belong to a single tetrahedron with volume. Where such a
  //   face is shared with a tetrahedron without volume, it is on the outside only if that one is on the outside itself;
  //   otherwise it is located on the inside of the model.
  auto outside_faces = [&]( bool without_degenerate_tetrahedra ) {
      map<array<size_t,3>,size_t> outside;
      for ( const auto& face : tetrahedra_of_face ) {
          if ( !without_degenerate_tetrahedra ) {
              if ( face.second.size() == 1 ) outside.emplace( face.first, face.second[0] );
              continue;
            }
          size_t with_volume{0}, owner{0};
          bool   flat_neighbor_on_outside{ false };
          for ( const size_t t : face.second ) {
              if ( !degenerate[t] ) { with_volume++; owner = t; }
              else
                for ( uint32_t f = 0; f<4; f++ )
                  if ( tetrahedra_of_face.at( face_of_tetrahedron( cells[t], f ) ).size() == 1 ) flat_neighbor_on_outside = true;
            }
          if ( with_volume == 1 && ( face.second.size() == 1 || flat_neighbor_on_outside ) ) outside.emplace( face.first, owner );
        }
      return outside;
    };
  size_t uncovered_outside_faces{0};
  for ( const auto& face : outside_faces( true ) )
    if ( faces_with_triangle.count( face.first ) == 0 ) uncovered_outside_faces++;
  if ( triangles == 0 ) uncovered_outside_faces = 0; // a mesh without surfaces

  // nodes that no element uses
  size_t unused_nodes{0};
  {
    vector<bool> used( xyz.size(), false );
    for ( const Cell& cell : cells ) for ( const size_t node : cell.nodes ) used[node] = true;
    unused_nodes = static_cast<size_t>( count( used.begin(), used.end(), false ) );
  }

  const size_t defects{ degenerate_tetrahedra + degenerate_triangles + inverted_tetrahedra + unconnected_triangles
                        + uncovered_outside_faces + unused_nodes };
  cout <<"\nIntrepidInterface::Read: diagnostics of the mesh ("<< xyz.size() <<" vertices, "<< tetrahedra <<" tetrahedra, "<< triangles <<" triangles):"
       <<"\n\ttetrahedra without volume:                              "<< degenerate_tetrahedra
       <<"\n\ttriangles without area:                                 "<< degenerate_triangles
       <<"\n\ttetrahedra with inverted node order (negative volume):  "<< inverted_tetrahedra
       <<"\n\ttriangles that are not a face of any tetrahedron:       "<< unconnected_triangles
       <<"\n\toutside faces of the tetrahedra without a triangle:     "<< uncovered_outside_faces
       <<"\n\tnodes that are not part of any element:                 "<< unused_nodes <<"\n";
  if ( !defects_per_region.empty() ) {
      cout <<"\tdefective elements per region:";
      for ( const auto& region : defects_per_region ) cout <<"\n\t\t'"<< region.first <<"': "<< region.second;
      cout <<"\n";
    }
  if ( degenerate_tetrahedra + degenerate_triangles > 0 )
    cout <<"\tElements without volume or area arise where nodes lie in one plane or on one line, typically because the\n"
         <<"\tcoordinates were written to the file with too few digits. They cannot be integrated.\n";

  // -----------------------------------------------------------------------------------------------------------------
  // 3. repair
  // -----------------------------------------------------------------------------------------------------------------
  bool repaired{ false };
  map<array<size_t,3>,size_t>  outside_of_repaired_mesh; // outside faces of the tetrahedra after the repair
  if ( defects == 0 )
    cout <<"\tThe mesh has no defects.\n";
  else {
      bool do_repair{ repair == REPAIR };
      if ( repair == ASK_BEFORE_REPAIR ) {
          cout <<"\nIntrepidInterface::Read: The mesh has defects. A repair removes the elements without volume or area and the\n"
               <<"\ttriangles that are not faces of tetrahedra, renumbers the inverted tetrahedra, adds the missing\n"
               <<"\ttriangles on the outside and removes nodes without elements. Repair the mesh (1 = yes, 0 = no)? "<< flush;
          int answer{1};
          if ( !( cin >> answer ) ) {
              cin.clear();
              answer = 1;
              cout <<"\n\tNo answer could be read; the mesh is repaired.\n";
            }
          do_repair = ( answer != 0 );
        }
      if ( do_repair ) {
          for ( size_t i = 0; i<cells.size(); i++ ) {
              if ( degenerate[i] || unconnected[i] ) cells[i].keep = false;
              else if ( inverted[i] ) swap( cells[i].nodes[1], cells[i].nodes[2] );
            }
          // triangles on the outside faces that have none, with their normal pointing away from the tetrahedron
          size_t added{0};
          if ( triangles > 0 )
            for ( const auto& face : outside_faces( true ) )
              if ( faces_with_triangle.count( face.first ) == 0 ) {
                  Cell triangle;
                  triangle.nodes.assign( face.first.begin(), face.first.end() );
                  triangle.region = 0;
                  triangle.tetrahedron = false;
                  triangle.keep = true;
                  triangle.domain = "Region Triangles added by repair";
                  if ( is_degenerate( triangle ) ) continue;
                  size_t opposite_node{0};
                  for ( const size_t node : cells[ face.second ].nodes )
                    if ( node != face.first[0] && node != face.first[1] && node != face.first[2] ) opposite_node = node;
                  double longest;
                  if ( measure( { triangle.nodes[0], triangle.nodes[1], triangle.nodes[2], opposite_node }, longest ) > 0. )
                    swap( triangle.nodes[1], triangle.nodes[2] );
                  cells.push_back( triangle );
                  faces_with_triangle.insert( face.first );
                  added++;
                }
          outside_of_repaired_mesh = outside_faces( true );

          // nodes that are not part of any of the remaining elements are removed; a node without elements would
          // lead to an empty row in the matrix of a finite-element computation
          size_t removed_nodes{0};
          {
            vector<bool> used( xyz.size(), false );
            for ( const Cell& cell : cells )
              if ( cell.keep ) for ( const size_t node : cell.nodes ) used[node] = true;
            vector<size_t> new_number( xyz.size(), 0 );
            size_t next{0};
            for ( size_t i = 0; i<xyz.size(); i++ )
              if ( used[i] ) { new_number[i] = next; xyz[next] = xyz[i]; next++; }
            removed_nodes = xyz.size() - next;
            if ( removed_nodes > 0 ) {
                xyz.resize( next );
                for ( Cell& cell : cells )
                  if ( cell.keep ) for ( size_t& node : cell.nodes ) node = new_number[node];
                // the faces are identified by their nodes
                map<array<size_t,3>,size_t> renumbered_faces;
                for ( const auto& face : outside_of_repaired_mesh )
                  renumbered_faces.emplace( face_key( new_number[ face.first[0] ], new_number[ face.first[1] ], new_number[ face.first[2] ] ), face.second );
                outside_of_repaired_mesh.swap( renumbered_faces );
              }
          }
          repaired = true;
          cout <<"\nIntrepidInterface::Read: the mesh was repaired: removed "<< degenerate_tetrahedra <<" tetrahedra, "
               << degenerate_triangles + unconnected_triangles <<" triangles and "<< removed_nodes <<" nodes without elements, renumbered "
               << inverted_tetrahedra <<" tetrahedra, added "<< added <<" triangles.\n";
        }
      else
        cout <<"\nIntrepidInterface::Read: Warning: the mesh was NOT repaired. Computations with this model are likely to fail.\n";
    }

  // -----------------------------------------------------------------------------------------------------------------
  // 4. sides of a box-shaped model
  // -----------------------------------------------------------------------------------------------------------------
  bool box_shaped{ false };
  if ( identify_box_boundaries && tetrahedra > 0 && triangles > 0 )
    {
      // bounding box
      double lower[3], upper[3], extent{0.};
      for ( int c = 0; c<3; c++ ) { lower[c] = upper[c] = xyz[0][c]; }
      for ( const auto& point : xyz )
        for ( int c = 0; c<3; c++ ) { lower[c] = min( lower[c], point[c] ); upper[c] = max( upper[c], point[c] ); }
      for ( int c = 0; c<3; c++ ) extent = max( extent, upper[c] - lower[c] );
      const double tolerance{ 1.0e-9 * extent };

      // side of the bounding box in which a triangle lies: 2*axis for the lower and 2*axis+1 for the upper side, -1: none
      auto side_of = [&]( const Cell& triangle ) {
          for ( int c = 0; c<3; c++ ) {
              bool at_lower{ true }, at_upper{ true };
              for ( const size_t node : triangle.nodes ) {
                  if ( fabs( xyz[node][c] - lower[c] ) > tolerance ) at_lower = false;
                  if ( fabs( xyz[node][c] - upper[c] ) > tolerance ) at_upper = false;
                }
              if ( at_lower ) return 2*c;
              if ( at_upper ) return 2*c+1;
            }
          return -1;
        };
      // the triangles on the outside and their sides
      const auto outside = repaired ? outside_of_repaired_mesh : outside_faces( false );
      vector<pair<size_t,int>>  outside_triangles; // cell, side
      size_t in_side[6] = {0,0,0,0,0,0}, in_no_side{0};
      for ( size_t i = 0; i<cells.size(); i++ )
        if ( !cells[i].tetrahedron && cells[i].keep
             && outside.count( face_key( cells[i].nodes[0], cells[i].nodes[1], cells[i].nodes[2] ) ) ) {
            const int side = side_of( cells[i] );
            outside_triangles.emplace_back( i, side );
            if ( side < 0 ) in_no_side++; else in_side[side]++;
          }
      // Box.h: LEFT = min x, RIGHT = max x, BOTTOM = min y, TOP = max y, BACK = min z, FRONT = max z.
      // All six sides must be there; only the top (side 3, max y) may be uneven, in which case it consists of the
      // triangles on the outside that do not lie in a side of the bounding box.
      const char* names[6] = { "LEFT", "RIGHT", "BOTTOM", "TOP", "BACK", "FRONT" };
      const int top_side{3};
      vector<int> empty_sides;
      for ( int side = 0; side<6; side++ ) if ( in_side[side] == 0 ) empty_sides.push_back( side );
      string reason;
      if ( empty_sides.empty() ) {
          if ( in_no_side > 0 ) reason = "there are triangles on the outside that do not lie in one of the six planar sides";
        }
      else if ( !( empty_sides.size() == 1 && empty_sides[0] == top_side && in_no_side > 0 ) ) {
          reason = "the triangles on the outside do not form five planar sides and an uneven upper side (max y); no triangles in:";
          for ( const int side : empty_sides ) reason += string(" ") + names[side];
        }

      if ( !reason.empty() )
        cout <<"\nIntrepidInterface::Read: the sides of a box-shaped model could not be identified: "<< reason
             <<".\n\tThe regions keep their names from the file.\n";
      else {
          map<string,set<string>>  regions_in_side;
          map<string,size_t>       triangles_in_side;
          for ( const auto& triangle : outside_triangles ) {
              const string name{ names[ triangle.second < 0 ? top_side : triangle.second ] };
              regions_in_side[ name ].insert( cells[ triangle.first ].domain );
              triangles_in_side[ name ]++;
              cells[ triangle.first ].domain = name;
            }
          box_shaped = true;
          cout <<"\nIntrepidInterface::Read: the model is box-shaped. The triangles on its outside were placed into the regions";
          for ( const auto& side : triangles_in_side ) {
              cout <<"\n\t"<< side.first <<": "<< side.second <<" triangles, from";
              for ( const auto& region : regions_in_side[ side.first ] ) cout <<" '"<< region <<"'";
            }
          cout <<"\n\t(TOP is the upper surface"<< ( in_no_side > 0 ? ", which is not planar" : "" ) <<")\n";
        }
    }

  // -----------------------------------------------------------------------------------------------------------------
  // 5. VSet and model topology
  // -----------------------------------------------------------------------------------------------------------------
  vset.ResizeNodes( xyz.size() );
  for ( size_t i = 0; i<xyz.size(); i++ ) {
      vset.Px( i, xyz[i][0] );
      vset.Py( i, xyz[i][1] );
      vset.Pz( i, xyz[i][2] );
    }

  deque<vector<size_t>>             elements;            // nodes of the elements
  vector<int8_t>                    element_types;       // CSMP_FEM_TYPE of the elements
  vector<int32_t>                   element_materials;   // material number: the number of the region in the file
  deque<uint32_t>                   nodes_per_element, faces_per_element;
  map<string,vector<size_t>>        regions;             // name of the region, its elements
  map<string,std::set<std::string>> fem_types;
  for ( const Cell& cell : cells ) {
      if ( !cell.keep ) continue;
      regions[ cell.domain ].push_back( elements.size() );
      fem_types[ cell.domain ].insert( cell.tetrahedron ? "ISOPARAMETRIC_LINEAR_TETRAHEDRON" : "ISOPARAMETRIC_LINEAR_TRIANGLE" );
      elements.push_back( cell.nodes );
      element_types.push_back( cell.tetrahedron ? ISOPARAMETRIC_LINEAR_TETRAHEDRON : ISOPARAMETRIC_LINEAR_TRIANGLE );
      element_materials.push_back( static_cast<int32_t>( cell.region ) );
      nodes_per_element.push_back( cell.tetrahedron ? 4U : 3U );
      faces_per_element.push_back( cell.tetrahedron ? 4U : 3U );
    }

  vset.ResizePlist( nodes_per_element );
  vset.AddPlist( elements.begin(), elements.end() );
  vset.AddElementTypes( element_types.begin(), element_types.end() );
  vset.AddPmtrl( element_materials.begin(), element_materials.end() );

  // neighbors of the elements and boundary flags of the nodes: preliminary values, both are established below
  vset.ResizePfverts( faces_per_element );
  std::deque<std::vector<int64_t>> pfverts;
  for ( const uint32_t faces : faces_per_element ) pfverts.push_back( vector<int64_t>( faces, -1 ) );
  vset.AddPfverts( pfverts.begin(), pfverts.end() );
  const vector<std::int8_t> pbflags( xyz.size(), static_cast<int8_t>(NOT) );
  vset.AddBFlags( pbflags.begin(), pbflags.end() );

  model_topology.ModelName( filename );
  for ( const auto& region : regions )
    model_topology.AddDomain( region.first.c_str(), fem_types.at( region.first ), region.second );

  // BOX_BOUNDARY flags of the nodes
  // - box-shaped model: sides, edges and corners from the regions LEFT, RIGHT, ...
  // - otherwise: the outside (hull) of the mesh is flagged IRREGULAR, all other nodes NOT
  if ( !box_shaped || !model_topology.AssignBoxShapedModelFlags( vset ) ) {
      if ( box_shaped )
        cout <<"\nIntrepidInterface::Read: Warning: the BOX_BOUNDARY flags of the box-shaped model could not be assigned;"
             <<" the outside of the mesh is flagged IRREGULAR instead.\n";
      model_topology.FlagNodesOfIrregularModel( vset );
    }

  // neighbor connectivity of the elements ('pfverts') and TOPO_TYPE flags of the nodes; Model needs both
  vset.RemovePfverts();
  vset.EstablishElementConnectivity3D();
  vset.InitialiseNodeTopologyIdentifiers(); // relies on 'pfverts' and on the BOX_BOUNDARY flags
}






/*

Model<3U>* IntrepidInterface::Read(const char* filename, const char* element_var) const
{
	string s;
	int dimension;

	map< string, std::set<std::string> > fem_types;
	map< string, vector<uint32_t> > regions; // key: name of the region, value: list of vertices
	vector<int> element_types;
	deque< vector< size_t> > elements;
	vector<int32_t> element_type;
	deque<uint32_t> mixed_ele_plist;      // number of nodes per element
	deque<uint32_t> mixed_ele_pfverts;    // number of neighbours per element
	std::deque<std::vector<int64_t> > pfverts; // neighbour elements

	VSet<3U> vset;

	size_t n_vertices = 0;
	size_t n_elements = 0;

	ifstream file(filename);
  string str("IntrepidInterface: ");
	if (!file.is_open()) throw invalid_argument(str + filename + " file not found");

	getline(file, s);

	file >> s >> dimension;
	if (dimension != 3) throw out_of_range(str + "dimension <> 3");

	file >> s;
	if (s != "Vertices") throw invalid_argument("bad file format");
	file >> n_vertices;
	if (n_vertices <= 0) throw logic_error("value not expected");

	vset.ResizeNodes(n_vertices);

	double px, py, pz;
	int unknown;
	for (int i = 0; i<n_vertices; i++)
	{
		file >> px >> py >> pz >> unknown;
		vset.Px(i, px);
		vset.Py(i, py);
		vset.Pz(i, pz);
	}

	size_t region, npe, fpe, n_elem, inode;
	string stype;
	int etype;
	int elem_idx = 0;
	while (true)
	{
		string fem_string;
		file >> stype;
		if (stype == "End") break;
		npe = 0; // nodes per element
		fpe = 0; // faces per element
		if (stype == "Triangles")  { npe = 3; fpe = 3; etype = ISOPARAMETRIC_LINEAR_TRIANGLE;  fem_string = "TRI_3"; }   
		if (stype == "Tetrahedra") { npe = 4; fpe = 4; etype = ISOPARAMETRIC_LINEAR_TETRAHEDRON; fem_string = "TETRA_4"; } 
		if (npe == 0) throw out_of_range(str + "number of nodes");
		element_types.push_back(etype);

		file >> n_elem;
		if (n_elem <= 0) throw out_of_range(str+"value not expected");
		n_elements += n_elem;

		vector<uint32_t> elem(npe);

		for (int i = 0; i<n_elem; i++)
		{
			for (int j = 0; j<npe; j++)
			{
				file >> inode;
				elem[j] = inode - 1; // intrepid files node index starts from 1 (apparently)
			}
			file >> region;

			std::stringstream region_name;
			region_name << "Region " << stype << " " << region;
			regions[region_name.str()].push_back(elem_idx);
			fem_types[region_name.str()].insert(fem_string);

			elements.push_back(elem);
			element_type.push_back(etype);
			mixed_ele_plist.push_back(npe);
			mixed_ele_pfverts.push_back(fpe);

			elem_idx++;
		}

	}
	file.close();

	// mixed_ele_plist: size=n_elements, each item contains the number of nodes of the corresponding element
	vset.ResizePlist(mixed_ele_plist);
	// plist: deque of vector<uint32_t>, one per element, vector contains idx of nodes of the elem
	vset.AddPlist(elements.begin(), elements.end());

	// element_types: deque of size_t, one per element, contains the type of the element (CSMP_FEM_TYPE)
	vset.AddElementTypes(element_type.begin(), element_type.end());


	// mixed_ele_pfverts: size=n_elements, each item contains the number of face of the corresponding element
	vset.ResizePfverts(mixed_ele_pfverts);

	vector<int64_t> neighbours;
	for (int i = 0; i<n_elements; i++)
	{
		size_t fpe = mixed_ele_pfverts[i];
		neighbours.resize(fpe, -1);
		pfverts.push_back(neighbours);
	}

	// pfvert: neighbor elements adjacent to the faces of each element
	// for each element contains for each face the neighbour element
	vset.AddPfverts(pfverts.begin(), pfverts.end());

	vector<std::int8_t> pbflags; // boundary type
  pbflags.reserve(n_vertices);
	vset.AddBFlags(pbflags.begin(), pbflags.end());
	
	// vset.OutASCII("c:\\test\\test");


	bool isoparametric = true;
	bool varbinaryfile = false;

	ModelTopology model_topology("Model", isoparametric);
	for (const auto &pair : regions)
	{
		//cout << "topology created  " << fem_types[pair.first] << endl;
		model_topology.AddDomain(pair.first.c_str(), fem_types[pair.first], pair.second);
	}

	// model_topology.Out("c:\\test\\model_topology.txt");

	cout << "creating model... " << endl;
	return new Model<3U>(model_topology, vset, "compressible_flow-variables.txt", varbinaryfile); 
}
*/











} // csmp
