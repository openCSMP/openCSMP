// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/**
    @file EclipseCellConverter.cpp

    CornerPointCellConverter (EclipseImport.h): corner-point cells → finite elements. Stage 2 of the redesign: this is the
    conversion of CornerPointGrid::ConstructPillarsAndColumns(), ConstructFiniteElementsFromColumns(), the 16
    ConstructEclipseCellXXXX() functions, CellGenerator, SplitTwistedHexahedra() and AssignBoundaryFlags(), moved here.
    It gives the same nodes and elements in the same order (EclipseImport_Test::TestSameMeshAsOldPath). The 16 cell
    constructors are now tables of pieces (hexahedron, pyramid, tetrahedron, prism) emitted by one function.

    Terms:
    - pillar (i,j), 0 ≤ i ≤ nx, 0 ≤ j ≤ ny: the straight line through the COORD points; its nodes are the distinct depths
      (exact double comparison) of the corners of the active cells around it, in increasing depth.
    - vertex 0..7 of a cell: 0 NW, 1 NE, 2 SE, 3 SW on top, 4..7 the same at the bottom (pillars (i,j), (i+1,j), (i+1,j+1),
      (i,j+1)). Note the order differs from the Eclipse corner order (NW, NE, SW, SE) used by CornerPointGeometry.
    - classification: bit 3 - v is set if the pillar edge of vertex v is collapsed (top and bottom node coincide).
*/

#include "EclipseImport.h"

#include "Box.h"
#include "ErrorHandler.h"
#include "FiniteElement.h"
#include "IsoparametricLinearHexahedron.h"
#include "IsoparametricLinearPrism.h"
#include "IsoparametricLinearPyramid.h"
#include "IsoparametricLinearTetrahedron.h"

#include <algorithm>
#include <array>
#include <bitset>
#include <cmath>
#include <deque>
#include <iostream>
#include <map>
#include <set>

namespace csmp::eclipse {

namespace {

const char* const where_converter{ "eclipse::CornerPointCellConverter" };

/// shape of the top or bottom face of a cell as its neighbour in the column sees it
enum class FaceShape : std::int8_t { FullQuad, Split02, Split13 };   // split along the diagonal 0-2 (4-6) or 1-3 (5-7)

/// one element of a cell: local vertices, and for pyramids and tetrahedra the apex (the centroid or a vertex)
struct Piece {
    CSMP_FEM_TYPE        type;
    std::vector<uint8_t> vertices;        ///< base vertices; all vertices for hexahedra, prisms and unchecked pieces
    int                  apex{ -1 };      ///< vertex of the apex, kCentroid for the cell centroid, -1 for none
    bool                 checked{ true }; ///< det J is checked (some degenerate pieces of the old code were not checked)
};
constexpr int kCentroid{ 100 };

Piece hex()                                                   { return { ISOPARAMETRIC_LINEAR_HEXAHEDRON, { 0, 1, 2, 3, 4, 5, 6, 7 } }; }
Piece pyr( uint8_t a, uint8_t b, uint8_t c, uint8_t d, int apex = kCentroid ) { return { ISOPARAMETRIC_LINEAR_PYRAMID, { a, b, c, d }, apex }; }
Piece tet( uint8_t a, uint8_t b, uint8_t c, int apex = kCentroid )            { return { ISOPARAMETRIC_LINEAR_TETRAHEDRON, { a, b, c }, apex }; }
Piece pri( uint8_t a, uint8_t b, uint8_t c, uint8_t d, uint8_t e, uint8_t f ) { return { ISOPARAMETRIC_LINEAR_PRISM, { a, b, c, d, e, f } }; }
Piece unchecked( CSMP_FEM_TYPE type, std::vector<uint8_t> v ) { return { type, std::move( v ), -1, false }; }

/// the 4 pyramids on the side faces of a hexahedron around its centroid
std::vector<Piece> sidePyramids() { return { pyr( 0, 4, 5, 1 ), pyr( 3, 2, 6, 7 ), pyr( 0, 3, 7, 4 ), pyr( 1, 5, 6, 2 ) }; }

std::vector<Piece> operator+( std::vector<Piece> a, const std::vector<Piece>& b ) { a.insert( a.end(), b.begin(), b.end() ); return a; }

/// the elements of a regular cell (hexahedron) whose neighbour faces above and below have the given shapes; the faces that
/// are split stay conforming. The centroid is needed (and, as in the old code, created) unless both faces are full quads.
std::vector<Piece> hexahedronPieces( FaceShape top, FaceShape bottom )
{
    using F = FaceShape;
    const std::vector<Piece> top_quad{ pyr( 0, 1, 2, 3 ) }, bottom_quad{ pyr( 7, 6, 5, 4 ) };
    const std::vector<Piece> top02{ tet( 0, 1, 2 ), tet( 0, 2, 3 ) }, top13{ tet( 1, 2, 3 ), tet( 1, 3, 0 ) };
    const std::vector<Piece> bottom02{ tet( 6, 5, 4 ), tet( 6, 4, 7 ) }, bottom13{ tet( 7, 6, 5 ), tet( 7, 5, 4 ) };
    if ( top == F::FullQuad && bottom == F::FullQuad ) return { hex() };
    if ( top == F::FullQuad ) return top_quad + sidePyramids() + ( bottom == F::Split02 ? bottom02 : bottom13 );
    if ( bottom == F::FullQuad ) return sidePyramids() + bottom_quad + ( top == F::Split02 ? top02 : top13 );
    if ( top == F::Split02 && bottom == F::Split02 ) return { pri( 6, 5, 4, 2, 1, 0 ), pri( 0, 2, 3, 4, 6, 7 ) };
    if ( top == F::Split13 && bottom == F::Split13 ) return { pri( 5, 4, 7, 1, 0, 3 ), pri( 7, 6, 5, 3, 2, 1 ) };
    if ( top == F::Split02 ) return sidePyramids() + top02 + bottom13;
    return sidePyramids() + top13 + bottom02;
}

/// the 2 prisms of a twisted regular cell split along diagonal 1 (0-2 / 4-6) or 2 (1-3 / 5-7)
std::vector<Piece> twistPrisms( std::int8_t diagonal )
{
    return diagonal == 1 ? hexahedronPieces( FaceShape::Split02, FaceShape::Split02 ) : hexahedronPieces( FaceShape::Split13, FaceShape::Split13 );
}

/// the elements of a cell with collapsed pillar edges, by classification 1 ... 14
std::vector<Piece> degeneratePieces( uint8_t classification )
{
    switch ( classification ) {
      case 0b0001: return { pyr( 4, 5, 1, 0, 3 ), pyr( 1, 5, 6, 2, 3 ) };
      case 0b0010: return { pyr( 4, 5, 1, 0, 2 ), pyr( 3, 7, 4, 0, 2 ) };
      case 0b0011: return { unchecked( ISOPARAMETRIC_LINEAR_PRISM, { 0, 3, 4, 1, 2, 5 } ) };
      case 0b0100: return { pyr( 3, 7, 4, 0, 1 ), pyr( 2, 6, 7, 3, 1 ) };
      case 0b0101: return { unchecked( ISOPARAMETRIC_LINEAR_TETRAHEDRON, { 1, 3, 0, 4 } ), unchecked( ISOPARAMETRIC_LINEAR_TETRAHEDRON, { 1, 3, 2, 6 } ) };
      case 0b0110: return { pri( 0, 4, 1, 3, 7, 2 ) };
      case 0b0111: return { tet( 7, 5, 4, 0 ) };
      case 0b1000: return { pyr( 5, 6, 2, 1, 0 ), pyr( 7, 3, 2, 6, 0 ) };
      case 0b1001: return { unchecked( ISOPARAMETRIC_LINEAR_PRISM, { 0, 5, 1, 3, 6, 2 } ) };
      case 0b1010: return { unchecked( ISOPARAMETRIC_LINEAR_TETRAHEDRON, { 0, 1, 2, 5 } ), unchecked( ISOPARAMETRIC_LINEAR_TETRAHEDRON, { 0, 2, 3, 7 } ) };
      case 0b1011: return { tet( 6, 5, 4, 1 ) };
      case 0b1100: return { pri( 0, 3, 7, 1, 2, 6 ) };
      case 0b1101: return { tet( 7, 6, 5, 2 ) };
      case 0b1110: return { tet( 7, 6, 4, 3 ) };
      default: throw csmp::Exception( ERROR, where_converter, "unexpected cell classification " + std::to_string( classification ) );
    }
}

/// shape of the top face of a cell, as the cell above sees it (CellGenerator::getShapeOfTopFace)
FaceShape topFace( uint8_t classification, std::int8_t twist, const size_t z[4][2] )
{
    using F = FaceShape;
    if ( classification == 0 && twist ) return twist == 1 ? F::Split02 : F::Split13;
    switch ( classification ) {
      case 0b1000: case 0b0010: case 0b1010: return F::Split02;
      case 0b0100: case 0b0001: case 0b0101: return F::Split13;
      case 0b0111: return z[0][0] < z[0][1] ? F::Split13 : F::FullQuad;
      case 0b1011: return z[1][0] < z[1][1] ? F::Split02 : F::FullQuad;
      case 0b1101: return z[2][0] < z[2][1] ? F::Split13 : F::FullQuad;
      case 0b1110: return z[3][0] < z[3][1] ? F::Split02 : F::FullQuad;
      default: return F::FullQuad;
    }
}

/// shape of the bottom face of a cell, as the cell below sees it (CellGenerator::getShapeOfBottomFace)
FaceShape bottomFace( uint8_t classification, std::int8_t twist, const size_t z[4][2] )
{
    using F = FaceShape;
    if ( classification == 0 && twist ) return twist == 1 ? F::Split02 : F::Split13;
    switch ( classification ) {
      case 0b1000: case 0b0010: case 0b1010: return F::Split02;
      case 0b0100: case 0b0001: case 0b0101: return F::Split13;
      case 0b0111: return z[0][0] < z[0][1] ? F::FullQuad : F::Split02;
      case 0b1011: return z[1][0] < z[1][1] ? F::FullQuad : F::Split13;
      case 0b1101: return z[2][0] < z[2][1] ? F::FullQuad : F::Split02;
      case 0b1110: return z[3][0] < z[3][1] ? F::FullQuad : F::Split13;
      default: return F::FullQuad;
    }
}


/// the state of one conversion
class Conversion {
  public:
    Conversion( const CornerPointData& data, const std::vector<uint8_t>& activity, const ImportSettings& settings, MeshResult& result )
      : d_( data.dims ), data_( data ), activity_( activity ), settings_( settings ), result_( result ) {}

    void Run()
    {
        BuildPillarsAndColumns();
        Classify();
        result_.fault_throw_faces = CountFaultThrowFaces();
        std::cout << "\n" << where_converter << ": faces with fault throw between active cells: " << result_.fault_throw_faces << std::endl;
        if ( result_.fault_throw_faces > 0 && settings_.reject_fault_throws )
          throw csmp::Exception( ERROR, where_converter, std::to_string( result_.fault_throw_faces ) + " lateral faces between active cells "
                                 "do not match (fault throw); rejected as requested by the settings" );
        SplitTwistedCells();
        EmitElements();
        WriteVSet();
    }

  private:
    struct Pillar {
        const double*       p{ nullptr };   ///< COORD: top x y z, bottom x y z
        std::vector<double> z;              ///< depths of its nodes, increasing
        size_t              first{ 0 };     ///< number of its first node
    };
    struct Cell {
        uint32_t    k{ 0 };                 ///< layer
        size_t      z[4][2]{};              ///< node of vertex v (top 0 / bottom 1) on its pillar
        uint8_t     classification{ 0 };
        std::int8_t twist{ 0 };             ///< twisted regular cell split into 2 prisms along diagonal 1 or 2
    };
    using Column = std::vector<Cell>;

    const GridDimensions&       d_;
    const CornerPointData&      data_;
    const std::vector<uint8_t>& activity_;
    const ImportSettings&       settings_;
    MeshResult&                 result_;

    std::vector<Pillar>                                 pillars_;
    std::map<std::pair<uint32_t, uint32_t>, Column>     columns_;
    std::vector<Point<3U>>                              extra_nodes_;   ///< centroids, in reservoir coordinates
    size_t                                              ordinary_nodes_{ 0 };
    std::deque<std::vector<size_t>>                     plist_;
    std::vector<int8_t>                                 types_;
    size_t bad_hexahedra_{ 0 }, bad_pyramids_{ 0 }, bad_tetrahedra_{ 0 }, bad_prisms_{ 0 }, cells_without_centroid_{ 0 };

    IsoparametricLinearHexahedron  hexa_;
    IsoparametricLinearPyramid     pyra_;
    IsoparametricLinearTetrahedron tetra_;
    IsoparametricLinearPrism       prism_;

    // ---- geometry -----------------------------------------------------------------------------------------------------

    bool Active( uint32_t i, uint32_t j, uint32_t k ) const { return activity_[d_.Linear( { i, j, k } )] != 0; }

    /// depth of corner n (Eclipse order: a + 2b + 4c, a east, b south, c bottom) of cell (i,j,k)
    double Depth( uint32_t i, uint32_t j, uint32_t k, uint32_t n ) const
    {
        const uint32_t a{ n & 1U }, b{ ( n >> 1 ) & 1U }, c{ ( n >> 2 ) & 1U };
        return data_.zcorn[( 2 * i + a ) + 2 * size_t( d_.nx ) * ( ( 2 * j + b ) + 2 * size_t( d_.ny ) * ( 2 * k + c ) )];
    }

    Pillar& P( uint32_t i, uint32_t j ) { return pillars_[i + size_t( d_.nx + 1 ) * j]; }

    /// point at depth z on the pillar, in reservoir coordinates (as Pillar::GetPoint)
    static Point<3U> PointOn( const Pillar& pillar, double z )
    {
        const double* p = pillar.p;
        const double t = ( z - p[2] ) / ( p[5] - p[2] );
        return Point<3U>( p[0] * ( 1.0 - t ) + p[3] * t, p[1] * ( 1.0 - t ) + p[4] * t, z );
    }

    /// reservoir (x, y, depth) → CSMP (x, −depth, y)
    static Point<3U> ToCSMP( const Point<3U>& p ) { return Point<3U>( p[0], -p[2], p[1] ); }

    /// pillar of vertex v of the cells in column (i,j)
    Pillar& PillarOf( uint32_t i, uint32_t j, uint32_t v )
    {
        static const uint32_t di[4] = { 0, 1, 1, 0 }, dj[4] = { 0, 0, 1, 1 };
        return P( i + di[v % 4], j + dj[v % 4] );
    }

    size_t NodeOf( uint32_t i, uint32_t j, const Cell& c, uint32_t v ) { return PillarOf( i, j, v ).first + c.z[v % 4][v / 4]; }

    Point<3U> NodePoint( size_t node ) const
    {
        if ( node >= ordinary_nodes_ ) return extra_nodes_[node - ordinary_nodes_];
        // ordinary node: find its pillar (pillars are numbered in the order of their nodes)
        const auto it = std::upper_bound( node_order_.begin(), node_order_.end(), node,
                                          []( size_t n, const Pillar* p ) { return n < p->first; } );
        const Pillar& pillar = **( it - 1 );
        return PointOn( pillar, pillar.z[node - pillar.first] );
    }
    std::vector<const Pillar*> node_order_;   ///< pillars in the order of their node numbers

    // ---- 1. pillars and columns (CornerPointGrid::ConstructPillarsAndColumns) ------------------------------------------

    void BuildPillarsAndColumns()
    {
        pillars_.assign( size_t( d_.nx + 1 ) * ( d_.ny + 1 ), Pillar() );
        for ( uint32_t j{ 0 }; j <= d_.ny; ++j )
          for ( uint32_t i{ 0 }; i <= d_.nx; ++i ) P( i, j ).p = &data_.coord[6 * ( i + size_t( d_.nx + 1 ) * j )];

        // nodes of a pillar: the depths of the corners of the active cells around it; numbered with i outer, j inner
        size_t count{ 0 };
        for ( uint32_t i{ 0 }; i <= d_.nx; ++i )
          for ( uint32_t j{ 0 }; j <= d_.ny; ++j ) {
               std::vector<double> z;
               for ( uint32_t k{ 0 }; k < d_.nz; ++k ) {
                    if ( i < d_.nx && j < d_.ny && Active( i, j, k ) )         { z.push_back( Depth( i, j, k, 0 ) ); z.push_back( Depth( i, j, k, 4 ) ); }
                    if ( i > 0 && j < d_.ny && Active( i - 1, j, k ) )         { z.push_back( Depth( i - 1, j, k, 1 ) ); z.push_back( Depth( i - 1, j, k, 5 ) ); }
                    if ( i < d_.nx && j > 0 && Active( i, j - 1, k ) )         { z.push_back( Depth( i, j - 1, k, 2 ) ); z.push_back( Depth( i, j - 1, k, 6 ) ); }
                    if ( i > 0 && j > 0 && Active( i - 1, j - 1, k ) )         { z.push_back( Depth( i - 1, j - 1, k, 3 ) ); z.push_back( Depth( i - 1, j - 1, k, 7 ) ); }
                 }
               std::sort( z.begin(), z.end() );
               z.erase( std::unique( z.begin(), z.end() ), z.end() );
               Pillar& pillar = P( i, j );
               pillar.z = std::move( z );
               pillar.first = count;
               count += pillar.z.size();
               node_order_.push_back( &pillar );
            }
        ordinary_nodes_ = count;

        // columns: the active cells that are not fully collapsed
        auto find = []( const Pillar& pillar, double z ) {
            const auto it = std::lower_bound( pillar.z.begin(), pillar.z.end(), z );
            return size_t( it - pillar.z.begin() );   // always found: the depth was put on the pillar above
          };
        size_t fully_degenerate{ 0 };
        for ( uint32_t i{ 0 }; i < d_.nx; ++i )
          for ( uint32_t j{ 0 }; j < d_.ny; ++j ) {
               Column column;
               for ( uint32_t k{ 0 }; k < d_.nz; ++k ) {
                    if ( !Active( i, j, k ) ) continue;
                    Cell c;
                    c.k = k;
                    static const uint32_t top_corner[4] = { 0, 1, 3, 2 };   // vertex v → Eclipse corner: NW, NE, SE, SW
                    for ( uint32_t v{ 0 }; v < 4; ++v ) {
                         c.z[v][0] = find( PillarOf( i, j, v ), Depth( i, j, k, top_corner[v] ) );
                         c.z[v][1] = find( PillarOf( i, j, v ), Depth( i, j, k, top_corner[v] + 4 ) );
                      }
                    if ( c.z[0][0] == c.z[0][1] && c.z[1][0] == c.z[1][1] && c.z[2][0] == c.z[2][1] && c.z[3][0] == c.z[3][1] ) {
                         ++fully_degenerate;
                         continue;
                      }
                    column.push_back( c );
                 }
               columns_.emplace( std::make_pair( i, j ), std::move( column ) );
            }
        if ( fully_degenerate > 0 ) std::cout << "\n" << where_converter << ": " << fully_degenerate << " fully collapsed cells have no elements" << std::endl;
    }

    void Classify()
    {
        for ( auto& [index, column] : columns_ )
          for ( Cell& c : column ) {
               c.classification = 0;
               for ( uint32_t v{ 0 }; v < 4; ++v ) if ( c.z[v][0] == c.z[v][1] ) c.classification |= uint8_t( 1U << ( 3 - v ) );
            }
    }

    Cell* FindCell( uint32_t i, uint32_t j, uint32_t k )
    {
        const auto it = columns_.find( { i, j } );
        if ( it == columns_.end() ) return nullptr;
        for ( Cell& c : it->second ) if ( c.k == k ) return &c;
        return nullptr;
    }

    /// lateral faces between active cells of the same layer whose corners differ (CornerPointGrid::CountFaultThrowFaces)
    size_t CountFaultThrowFaces()
    {
        size_t count{ 0 };
        for ( auto& [index, column] : columns_ ) {
             const uint32_t i{ index.first }, j{ index.second };
             for ( Cell& c : column ) {
                  if ( Cell* n = i + 1 < d_.nx ? FindCell( i + 1, j, c.k ) : nullptr )   // I+ face: pillars NE, SE
                    if ( c.z[1][0] != n->z[0][0] || c.z[1][1] != n->z[0][1] || c.z[2][0] != n->z[3][0] || c.z[2][1] != n->z[3][1] ) ++count;
                  if ( Cell* n = j + 1 < d_.ny ? FindCell( i, j + 1, c.k ) : nullptr )   // J+ face: pillars SW, SE
                    if ( c.z[3][0] != n->z[0][0] || c.z[3][1] != n->z[0][1] || c.z[2][0] != n->z[1][0] || c.z[2][1] != n->z[1][1] ) ++count;
               }
          }
        return count;
    }

    // ---- 2. elements ------------------------------------------------------------------------------------------------

    /// nodes of a piece of cell c in column (i,j)
    std::vector<size_t> PieceNodes( uint32_t i, uint32_t j, const Cell& c, const Piece& piece, size_t centroid )
    {
        std::vector<size_t> nodes;
        for ( uint8_t v : piece.vertices ) nodes.push_back( NodeOf( i, j, c, v ) );
        if ( piece.apex == kCentroid ) nodes.push_back( centroid );
        else if ( piece.apex >= 0 ) nodes.push_back( NodeOf( i, j, c, uint32_t( piece.apex ) ) );
        return nodes;
    }

    /// det J > 0 at all integration points (CellGenerator::Construct*)
    bool Valid( CSMP_FEM_TYPE type, const std::vector<size_t>& nodes )
    {
        auto check = [&]( auto& fe ) {
            for ( uint32_t n{ 0 }; n < nodes.size(); ++n ) {
                 const Point<3U> p = ToCSMP( NodePoint( nodes[n] ) );
                 for ( uint32_t s{ 0 }; s < 3; ++s ) fe.XYZ( n, s, p[s] );
              }
            for ( uint32_t ip{ 0 }; ip < fe.IntegrationPoints(); ++ip ) {
                 fe.JacobianAtIntegrationPoint( ip );
                 if ( fe.JacobianDeterminant() <= 0 ) return false;
              }
            return true;
          };
        switch ( type ) {
          case ISOPARAMETRIC_LINEAR_HEXAHEDRON:   return check( hexa_ );
          case ISOPARAMETRIC_LINEAR_PYRAMID:      return check( pyra_ );
          case ISOPARAMETRIC_LINEAR_TETRAHEDRON:  return check( tetra_ );
          case ISOPARAMETRIC_LINEAR_PRISM:        return check( prism_ );
          default: throw csmp::Exception( ERROR, where_converter, "no det J check for this element type" );
        }
    }

    size_t& BadCount( CSMP_FEM_TYPE type )
    {
        switch ( type ) {
          case ISOPARAMETRIC_LINEAR_HEXAHEDRON: return bad_hexahedra_;
          case ISOPARAMETRIC_LINEAR_PYRAMID:    return bad_pyramids_;
          case ISOPARAMETRIC_LINEAR_PRISM:      return bad_prisms_;
          default:                              return bad_tetrahedra_;
        }
    }

    void Emit( uint32_t i, uint32_t j, const Cell& c, CSMP_FEM_TYPE type, std::vector<size_t> nodes )
    {
        result_.cells.Add( plist_.size(), { i, j, c.k } );
        plist_.push_back( std::move( nodes ) );
        types_.push_back( type );
    }

    /// a centroid inside the cell (CellGenerator::generateCellCentroid): the centre of the top and bottom centres, or else
    /// the midpoint of one of the 4 space diagonals; SIZE_MAX if none is inside
    size_t Centroid( uint32_t i, uint32_t j, const Cell& c )
    {
        Point<3U> pts[8], tcp( 0., 0., 0. ), bcp( 0., 0., 0. );
        for ( uint32_t v{ 0 }; v < 8; ++v ) pts[v] = NodePoint( NodeOf( i, j, c, v ) );
        for ( uint32_t v{ 0 }; v < 4; ++v ) { tcp += pts[v]; bcp += pts[v + 4]; }
        tcp = tcp * 0.25;
        bcp = bcp * 0.25;
        const Point<3U> candidates[5] = { ( tcp + bcp ) * 0.5, ( pts[0] + pts[6] ) * 0.5, ( pts[2] + pts[4] ) * 0.5,
                                          ( pts[1] + pts[7] ) * 0.5, ( pts[3] + pts[5] ) * 0.5 };
        // inside: on the inner side of all 6 faces (normal from the first 3 corners of each face, as listed)
        static const uint32_t faces[6][3] = { { 7, 6, 2 }, { 4, 0, 1 }, { 7, 3, 0 }, { 6, 5, 1 }, { 3, 2, 1 }, { 7, 4, 5 } };
        auto inside = [&]( const Point<3U>& cp ) {
            for ( const auto& f : faces ) {
                 const double a[3] = { pts[f[1]][0] - pts[f[0]][0], pts[f[1]][1] - pts[f[0]][1], pts[f[1]][2] - pts[f[0]][2] };
                 const double b[3] = { pts[f[2]][0] - pts[f[0]][0], pts[f[2]][1] - pts[f[0]][1], pts[f[2]][2] - pts[f[0]][2] };
                 double n[3] = { a[1] * b[2] - b[1] * a[2], a[2] * b[0] - b[2] * a[0], a[0] * b[1] - b[0] * a[1] };
                 const double nn = std::sqrt( n[0] * n[0] + n[1] * n[1] + n[2] * n[2] );
                 for ( double& x : n ) x /= nn;
                 const double q[3] = { pts[f[0]][0] - cp[0], pts[f[0]][1] - cp[1], pts[f[0]][2] - cp[2] };
                 double dist = q[0] * n[0] + q[1] * n[1] + q[2] * n[2];
                 dist /= std::sqrt( q[0] * q[0] + q[1] * q[1] + q[2] * q[2] );
                 if ( dist < -1e-15 ) return false;
              }
            return true;
          };
        for ( const Point<3U>& cp : candidates )
          if ( inside( cp ) ) {
               extra_nodes_.push_back( cp );
               return ordinary_nodes_ + extra_nodes_.size() - 1;
            }
        return SIZE_MAX;
    }

    /// twisted regular cells (det J <= 0) → 2 prisms along the diagonal that matches the faces above and (if it is not
    /// regular) below and gives 2 valid prisms (CornerPointGrid::SplitTwistedHexahedra)
    void SplitTwistedCells()
    {
        for ( auto& [index, column] : columns_ ) {
             const uint32_t i{ index.first }, j{ index.second };
             for ( size_t n{ 0 }; n < column.size(); ++n ) {
                  Cell& c = column[n];
                  if ( c.classification != 0 ) continue;
                  if ( Valid( ISOPARAMETRIC_LINEAR_HEXAHEDRON, PieceNodes( i, j, c, hex(), 0 ) ) ) continue;
                  ++result_.twisted_cells;
                  std::int8_t required{ 0 };
                  auto require = [&]( FaceShape shape ) {
                      const std::int8_t d = shape == FaceShape::Split02 ? 1 : shape == FaceShape::Split13 ? 2 : 0;
                      if ( d == 0 ) return true;
                      if ( required && required != d ) return false;
                      required = d;
                      return true;
                    };
                  bool possible{ true };
                  if ( n > 0 ) possible = require( bottomFace( column[n - 1].classification, column[n - 1].twist, column[n - 1].z ) );
                  if ( possible && n + 1 < column.size() && column[n + 1].classification != 0 )
                    possible = require( topFace( column[n + 1].classification, column[n + 1].twist, column[n + 1].z ) );
                  if ( possible )
                    for ( std::int8_t d : { std::int8_t( 1 ), std::int8_t( 2 ) } ) {
                         if ( required && d != required ) continue;
                         bool valid{ true };
                         for ( const Piece& p : twistPrisms( d ) ) valid = valid && Valid( p.type, PieceNodes( i, j, c, p, 0 ) );
                         if ( valid ) { c.twist = d; break; }
                      }
                  if ( c.twist ) ++result_.split_twisted_cells;
                  else std::cerr << "\n twisted cell (" << i << ',' << j << ',' << c.k << ") cannot be split into 2 valid prisms; it is left out";
               }
          }
    }

    void EmitElements()
    {
        for ( auto& [index, column] : columns_ ) {
             const uint32_t i{ index.first }, j{ index.second };
             for ( size_t n{ 0 }; n < column.size(); ++n ) {
                  const Cell& c = column[n];
                  // corner nodes in Eclipse order (NW, NE, SW, SE, top then bottom), for wells and fault surfaces
                  static const uint32_t vertex_of_corner[8] = { 0, 1, 3, 2, 4, 5, 7, 6 };
                  std::array<size_t, 8> corners;
                  for ( uint32_t e{ 0 }; e < 8; ++e ) corners[e] = NodeOf( i, j, c, vertex_of_corner[e] );
                  result_.corner_nodes[{ i, j, c.k }] = corners;

                  if ( c.classification == 0 && c.twist ) {   // both prisms or none
                       const std::vector<Piece> prisms = twistPrisms( c.twist );
                       bool valid{ true };
                       for ( const Piece& p : prisms ) valid = valid && Valid( p.type, PieceNodes( i, j, c, p, 0 ) );
                       if ( valid ) for ( const Piece& p : prisms ) Emit( i, j, c, p.type, PieceNodes( i, j, c, p, 0 ) );
                       else bad_prisms_ += 2;
                       continue;
                    }
                  std::vector<Piece> pieces;
                  if ( c.classification == 0 ) {
                       const Cell* above = n > 0 ? &column[n - 1] : nullptr;
                       const Cell* below = n + 1 < column.size() ? &column[n + 1] : nullptr;
                       pieces = hexahedronPieces( above ? bottomFace( above->classification, above->twist, above->z ) : FaceShape::FullQuad,
                                                  below ? topFace( below->classification, below->twist, below->z ) : FaceShape::FullQuad );
                    }
                  else pieces = degeneratePieces( c.classification );

                  size_t centroid{ 0 };
                  if ( c.classification == 0 && pieces.size() > 1 ) {   // not a single hexahedron: created even if unused (prisms)
                       centroid = Centroid( i, j, c );
                       if ( centroid == SIZE_MAX ) { ++cells_without_centroid_; continue; }
                    }
                  for ( const Piece& p : pieces ) {
                       std::vector<size_t> nodes = PieceNodes( i, j, c, p, centroid );
                       if ( !p.checked || Valid( p.type, nodes ) ) Emit( i, j, c, p.type, std::move( nodes ) );
                       else ++BadCount( p.type );
                    }
               }
          }
        result_.removed_elements = bad_hexahedra_ + bad_pyramids_ + bad_tetrahedra_ + bad_prisms_;
        std::cout << "\n" << where_converter << ": " << plist_.size() << " elements; left out (det J <= 0): " << bad_hexahedra_
                  << " hexahedra, " << bad_pyramids_ << " pyramids, " << bad_tetrahedra_ << " tetrahedra, " << bad_prisms_
                  << " prisms; twisted cells " << result_.twisted_cells << " (split into 2 prisms: " << result_.split_twisted_cells << ")" << std::endl;
        if ( cells_without_centroid_ > 0 )
          ErrorHandler::Instance().Note( WARNING, where_converter, std::to_string( cells_without_centroid_ ) + " cells have no elements: "
                                         "no centroid inside the cell for their split into pyramids" );
    }

    // ---- 3. VSet: nodes, elements, flags ------------------------------------------------------------------------------

    void WriteVSet()
    {
        VSet<3U>& vset = result_.vset;
        vset.HybridElementTypeMesh( true );
        std::deque<double> x, y, z;
        for ( const Pillar* pillar : node_order_ )
          for ( double depth : pillar->z ) {
               const Point<3U> p = ToCSMP( PointOn( *pillar, depth ) );
               x.push_back( p[0] ); y.push_back( p[1] ); z.push_back( p[2] );
            }
        for ( const Point<3U>& e : extra_nodes_ ) {
             const Point<3U> p = ToCSMP( e );
             x.push_back( p[0] ); y.push_back( p[1] ); z.push_back( p[2] );
          }
        vset.AddXYZ( x, y, z );
        vset.RemovePfverts();
        vset.ResizePlist( plist_.size() );
        vset.AddPlist( plist_.begin(), plist_.end() );
        vset.AddElementTypes( types_.begin(), types_.end() );
        AssignBoundaryFlags( vset );
        const std::vector<int32_t> pmtrl( types_.size(), UNSPECIFIED );
        vset.AddPmtrl( pmtrl.begin(), pmtrl.end() );
    }

    /**
    Box and TOPOTYPE flags of the nodes from the topology (CornerPointGrid::AssignBoundaryFlags): the top of the uppermost
    and the bottom of the lowest cell of a column are TOP / BOTTOM unless the neighbouring cell shares all 4 corners
    (IRREGULAR inside the column); a side face is outside unless a cell of the neighbouring column overlaps it on a shared
    pillar edge; on the first or last row of active columns it gets the box side facing that grid direction, else IRREGULAR.
    TOPOTYPE from the number of face orientations at a node.
    */
    void AssignBoundaryFlags( VSet<3U>& vset )
    {
        uint32_t imin{ UINT32_MAX }, imax{ 0U }, jmin{ UINT32_MAX }, jmax{ 0U };
        for ( auto& [index, column] : columns_ )
          if ( !column.empty() ) {
               imin = std::min( imin, index.first );  imax = std::max( imax, index.first );
               jmin = std::min( jmin, index.second ); jmax = std::max( jmax, index.second );
            }

        // box side faced by the I-, I+, J-, J+ faces: the lateral side whose outward normal is closest to the grid direction
        BOX_BOUNDARY side_of[4] = { LEFT, RIGHT, FRONT, BACK };
        {
          auto top = [&]( uint32_t i, uint32_t j ) { const double* p = P( i, j ).p; return ToCSMP( Point<3U>( p[0], p[1], p[2] ) ); };
          const Point<3U> o( top( 0, 0 ) ), pi( top( d_.nx, 0 ) ), pj( top( 0, d_.ny ) );
          const double di[2] = { pi[0] - o[0], pi[2] - o[2] }, dj[2] = { pj[0] - o[0], pj[2] - o[2] };
          const double outward[4][2] = { { -di[0], -di[1] }, { di[0], di[1] }, { -dj[0], -dj[1] }, { dj[0], dj[1] } };
          Box box;
          for ( size_t f{ 0 }; f < 4; ++f ) {
               double best{ -2. };
               for ( BOX_BOUNDARY side : { LEFT, RIGHT, FRONT, BACK } ) {
                    std::vector<double> nrm;
                    box.UnitNormalTo( side, 3U, nrm );
                    const double len = std::hypot( outward[f][0], outward[f][1] );
                    const double dot = len > 0. ? ( nrm[0] * outward[f][0] + nrm[2] * outward[f][1] ) / len : 0.;
                    if ( dot > best ) { best = dot; side_of[f] = side; }
                 }
            }
        }

        const BOX_BOUNDARY labels[7] = { TOP, BOTTOM, LEFT, RIGHT, FRONT, BACK, IRREGULAR };
        auto bitOf = [&]( BOX_BOUNDARY b ) { for ( uint8_t n{ 0 }; n < 7; ++n ) if ( labels[n] == b ) return uint8_t( 1U << n ); return uint8_t( 0 ); };
        std::vector<uint8_t> node_labels( vset.Vertices(), 0 ), node_orientations( vset.Vertices(), 0 );

        // vertices of the faces top, bottom, I-, I+, J-, J+; side faces: own pillars and the neighbour's matching pillars
        static const uint32_t face_vertices[6][4] = { { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, { 0, 3, 7, 4 }, { 1, 2, 6, 5 }, { 0, 1, 5, 4 }, { 3, 2, 6, 7 } };
        static const size_t own_pillars[4][2]   = { { 0, 3 }, { 1, 2 }, { 0, 1 }, { 3, 2 } };
        static const size_t other_pillars[4][2] = { { 1, 2 }, { 0, 3 }, { 3, 2 }, { 0, 1 } };
        const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 };

        for ( auto& [index, column] : columns_ ) {
             const uint32_t i{ index.first }, j{ index.second };
             auto mark = [&]( const Cell& c, size_t face, BOX_BOUNDARY label ) {
                 for ( uint32_t v : face_vertices[face] ) {
                      const size_t node = NodeOf( i, j, c, v );
                      node_labels[node] |= bitOf( label );
                      node_orientations[node] |= uint8_t( 1U << face );
                   }
               };
             for ( size_t n{ 0 }; n < column.size(); ++n ) {
                  const Cell& c = column[n];
                  bool top_shared{ n > 0 }, bottom_shared{ n + 1 < column.size() };
                  for ( size_t v{ 0 }; v < 4; ++v ) {
                       if ( n > 0 && column[n - 1].z[v][1] != c.z[v][0] ) top_shared = false;
                       if ( n + 1 < column.size() && column[n + 1].z[v][0] != c.z[v][1] ) bottom_shared = false;
                    }
                  if ( !top_shared )    mark( c, 0, n == 0 ? TOP : IRREGULAR );
                  if ( !bottom_shared ) mark( c, 1, n + 1 == column.size() ? BOTTOM : IRREGULAR );
                  for ( size_t f{ 0 }; f < 4; ++f ) {
                       const size_t a{ own_pillars[f][0] }, b{ own_pillars[f][1] };
                       if ( c.z[a][0] == c.z[a][1] && c.z[b][0] == c.z[b][1] ) continue;   // collapsed face
                       bool touched{ false };
                       const long ni{ long( i ) + di[f] }, nj{ long( j ) + dj[f] };
                       if ( ni >= 0 && nj >= 0 && ni < long( d_.nx ) && nj < long( d_.ny ) ) {
                            const auto it = columns_.find( { uint32_t( ni ), uint32_t( nj ) } );
                            if ( it != columns_.end() )
                              for ( const Cell& other : it->second ) {
                                   for ( size_t p{ 0 }; p < 2 && !touched; ++p ) {
                                        const size_t own{ own_pillars[f][p] }, oth{ other_pillars[f][p] };
                                        touched = std::max( c.z[own][0], other.z[oth][0] ) < std::min( c.z[own][1], other.z[oth][1] );
                                     }
                                   if ( touched ) break;
                                }
                         }
                       if ( touched ) continue;
                       const bool outer = ( f == 0 && i == imin ) || ( f == 1 && i == imax ) || ( f == 2 && j == jmin ) || ( f == 3 && j == jmax );
                       mark( c, 2 + f, outer ? side_of[f] : IRREGULAR );
                    }
               }
          }

        std::vector<int8_t> bflags( vset.Vertices(), NOT ), brep( vset.Vertices(), MESH_VERTEX );
        for ( size_t n{ 0 }; n < vset.Vertices(); ++n ) {
             if ( !node_labels[n] ) continue;
             std::set<BOX_BOUNDARY> flags;
             for ( uint8_t b{ 0 }; b < 7; ++b ) if ( node_labels[n] & ( 1U << b ) ) flags.insert( labels[b] );
             bflags[n] = mostSpecificBoundaryFlag( flags, 3U );
             const size_t orientations = std::bitset<8>( node_orientations[n] ).count();
             brep[n] = orientations == 1 ? EXTERIOR_SURFACE : orientations == 2 ? EXTERIOR_LINE : EXTERIOR_POINT;
          }
        vset.AddBFlags( bflags.begin(), bflags.end() );
        vset.AddBREP_Flags( brep.begin(), brep.end() );
    }
};

/// InactiveCells::Include and ::Crop applied to the cell activity (ACTNUM as read)
void applyInactiveCells( ImportSettings::InactiveCells mode, const GridDimensions& d, std::vector<uint8_t>& activity )
{
    if ( mode == ImportSettings::InactiveCells::Exclude ) return;
    if ( mode == ImportSettings::InactiveCells::Include ) { std::fill( activity.begin(), activity.end(), uint8_t( 1 ) ); return; }
    const size_t nx( d.nx ), ny( d.ny ), nz( d.nz );
    auto columnActive = [&]( size_t i, size_t j ) {
        for ( size_t k{ 0 }; k < nz; ++k ) if ( !activity[i + nx * ( j + ny * k )] ) return false;
        return true;
      };
    std::vector<size_t> height( nx, 0 );
    size_t best{ 0 }, i0{ 0 }, i1{ 0 }, j0{ 0 }, j1{ 0 };
    for ( size_t j{ 0 }; j < ny; ++j ) {
         for ( size_t i{ 0 }; i < nx; ++i ) height[i] = columnActive( i, j ) ? height[i] + 1 : 0;
         std::vector<size_t> stack;   // largest rectangle in the histogram of row j
         for ( size_t i{ 0 }; i <= nx; ++i ) {
              const size_t h( i < nx ? height[i] : 0 );
              while ( !stack.empty() && height[stack.back()] >= h ) {
                   const size_t top( stack.back() ); stack.pop_back();
                   const size_t left( stack.empty() ? 0 : stack.back() + 1 );
                   if ( height[top] * ( i - left ) > best ) {
                        best = height[top] * ( i - left ); i0 = left; i1 = i - 1; j1 = j; j0 = j + 1 - height[top];
                     }
                }
              stack.push_back( i );
           }
      }
    if ( best == 0 ) throw csmp::Exception( ERROR, where_converter, "Crop: no column has only active cells" );
    for ( size_t k{ 0 }; k < nz; ++k )
      for ( size_t j{ 0 }; j < ny; ++j )
        for ( size_t i{ 0 }; i < nx; ++i )
          if ( i < i0 || i > i1 || j < j0 || j > j1 ) activity[i + nx * ( j + ny * k )] = 0;
    std::cout << "\n" << where_converter << ": cropped to I = " << i0 + 1 << ".." << i1 + 1 << ", J = " << j0 + 1 << ".." << j1 + 1
              << " (" << best << " columns)" << std::endl;
}

} // anonymous namespace


void CornerPointCellConverter::Convert( const CornerPointGeometry& geometry, const ImportSettings& settings, MeshResult& result ) const
{
    const CornerPointData& data = geometry.Data();
    data.Validate();
    const GridDimensions& d = data.dims;

    std::vector<uint8_t> activity( d.Cells(), 1 );
    for ( size_t c{ 0 }; c < data.actnum.size(); ++c ) activity[c] = data.actnum[c] != 0;
    if ( !data.actnum.empty() ) applyInactiveCells( settings.inactive_cells, d, activity );

    Conversion( data, activity, settings, result ).Run();
    result.cells.SetGrid( d, activity );

    if ( result.removed_elements > 0 && !settings.remove_degenerate_elements )
      throw csmp::Exception( ERROR, where_converter, std::to_string( result.removed_elements )
                             + " elements with det J <= 0 would have to be left out (ImportSettings::remove_degenerate_elements is false)" );

    std::vector<size_t> all( result.vset.Elements() );
    std::set<std::string> types;
    for ( size_t e{ 0 }; e < all.size(); ++e ) {
         all[e] = e;
         types.insert( parseFiniteElementType( result.vset.ElementType( e ) ) );
      }
    result.topology.AddDomain( "ALL_CELLS", types, all );   // as the old path
}

} // namespace csmp::eclipse
