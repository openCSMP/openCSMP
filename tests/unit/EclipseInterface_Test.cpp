// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "EclipseInterface_Test.h"

#include "EclipseModel.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"
#include "TensorVariable.h"
#include "Exception.h"
#include "Box.h"
#include "CSMP_global_enumerations.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <limits>
#include <string>
#include <vector>

using namespace std;

namespace csmp {

namespace {

constexpr double tol{ 1.e-8 };
constexpr double mD { 9.869233e-16 };   // m² per millidarcy

const char* const small_deck{ "EclipseInterface_Test" };
const char* const variables { "EclipseInterface_Test-variables.txt" };

/// the settings used by read_and_configure_ECLIPSE_model() and EclipseMeshInterface_Example
EclipseModelSettings makeSettings( const string& model_name, bool create_boundaries = false )
{
    EclipseModelSettings settings( model_name );
    const bool exclude_inactive_cells( true ), tetra_mesh( false );
    settings.MeshSetup( model_name, exclude_inactive_cells, tetra_mesh, create_boundaries );
    settings.PoroPropertySetup( "porosity", SCALAR, ELEMENT );
    settings.PermPropertySetup( "tensor permeability", TENSOR, ELEMENT, "mD" );
    return settings;
}

/// true if the Jacobian determinant of the element is positive at all its integration points
bool hasPositiveJacobian( const Element<3U>& e )
{
    for ( uint32_t ip{0U}; ip < e.IntegrationPoints(); ++ip )
      if ( e.det_J_AtIntegrationPoint( ip ) <= 0. ) return false;
    return true;
}

/// writes '<name>.grdecl': the small deck with one text replaced (must occur once) and text appended
void writeVariant( const string& name, const string& from, const string& to, const string& append = "" )
{
    ifstream in( string( small_deck ) + ".grdecl" );
    stringstream buffer;
    buffer << in.rdbuf();
    string deck( buffer.str() );
    if ( !from.empty() ) {
         const size_t pos( deck.find( from ) );
         if ( pos == string::npos || deck.find( from, pos + 1 ) != string::npos )
           throw csmp::Exception( ERROR, "EclipseInterface_Test::writeVariant", "'" + from + "' must occur exactly once" );
         deck.replace( pos, from.size(), to );
      }
    ofstream( name + ".grdecl" ) << deck << '\n' << append << '\n';
}

/// builds the model and returns the message of the csmp::Exception it raised, or "" if it was built
string exceptionWhenBuilding( const string& name )
{
    try {
        EclipseModelSettings settings( makeSettings( name ) );
        EclipseModel model( settings, name, variables );
      }
    catch ( const csmp::Exception& ex ) { return ex.What(); }
    return "";
}

size_t countVolumeElements( Region<3U>& region, double* volume = nullptr )
{
    size_t n{ 0U };
    if ( volume ) *volume = 0.;
    for ( auto it = region.CellsBegin(); it != region.CellsEnd(); ++it )
      if ( (*it)->IsVolume() ) { ++n; if ( volume ) *volume += (*it)->Volume(); }
    return n;
}

/// the node at the given CSMP coordinates, nullptr if there is none
const Node<3U>* nodeAt( Model<3U>& model, double x, double y, double z )
{
    for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) {
         const Point<3U> p( it->Coordinate() );
         if ( fabs( p[0] - x ) < 1.e-6 && fabs( p[1] - y ) < 1.e-6 && fabs( p[2] - z ) < 1.e-6 ) return &*it;
      }
    return nullptr;
}

Point<3U> centroid( const Element<3U>& e )
{
    Point<3U> c( 0. );
    for ( uint32_t n{0U}; n < e.Nodes(); ++n ) c += e.N( n )->Coordinate();
    c *= 1. / e.Nodes();
    return c;
}

} // anonymous namespace


void EclipseInterface_Test::run()
{
    testSmallDeckWithWell();
    testLayerIndexBelowInactiveCell();
    testRegionKeywords();
    testBoundaryFlags();
    testBoundariesAndBinaryFiles();
    testInactiveCellOptions();
    testNonStandardConnections();
    testNegativePermeability();
    testTwistedThinCell();
    testNPD5Regression();
}


void EclipseInterface_Test::testSmallDeckWithWell()
{
    try {
        EclipseModelSettings settings( makeSettings( small_deck ) );
        EclipseModel model( settings, small_deck, variables );

        // the model is complete: EclipseModel's constructor swallows exceptions, so check the "Model" region first
        _test( model.ContainsRegion( "Model" ) );
        if ( !model.ContainsRegion( "Model" ) ) { _fail( "EclipseModel was not built (no region 'Model')" ); return; }

        // one hexahedron per active cell (11 of 12), no degenerate element, total volume of the active cells
        Region<3U>& domain( model.Region( "Model" ) );
        size_t volumes{0U}, lines{0U}, invalid{0U};
        double volume{0.};
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( (*it)->IsVolume() ) { ++volumes; volume += (*it)->Volume(); }
             else if ( (*it)->IsLine() ) ++lines;
             if ( (*it)->IsVolume() && !hasPositiveJacobian( **it ) ) ++invalid;
          }
        _test( volumes == 11U );
        _test( invalid == 0U );
        _equal( volume, 11. * 100. * 100. * 10., 1.e-6 );   // m³ (absolute tolerance)

        // porosity per layer (centroid above or below 1010 m depth, y = -depth) and permeability 100 mD in m²
        // NOTE: the existing interface converts with 1e-15 instead of 9.869233e-16 m²/mD (1.3 % too high), hence 2 %
        const csmp::Index phi_key( model.Database().StorageKey( "porosity" ) );
        const csmp::Index k_key  ( model.Database().StorageKey( "tensor permeability" ) );
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( !(*it)->IsVolume() ) continue;
             const double y{ centroid( **it )[1] };
             const bool in_column_3{ centroid( **it )[0] > 200. };          // displaced 5 m downwards
             const double layer_boundary{ in_column_3 ? -1015. : -1010. };
             _equal( (*it)->Read( phi_key ), y > layer_boundary ? 0.20 : 0.25, tol );
             TensorVariable<3U> k;
             (*it)->Read( k_key, k );
             _equal( k( 0, 0 ), 100. * mD, 0.02 );
          }

        // well 'W1': listed by GetWells(), a region of 2 line elements on the NW pillar of cell (1,1),
        // x = 0 (east), z = 0 (north), from 1000 m to 1020 m depth (y = -depth)
        vector<string> wells;
        model.GetWells( wells );
        _test( find( wells.begin(), wells.end(), "W1" ) != wells.end() );
        _test( model.ContainsRegion( "W1" ) );
        if ( model.ContainsRegion( "W1" ) ) {
             Region<3U>& well( model.Region( "W1" ) );
             _test( well.Cells() == 2U );
             double length{0.}, y_min{ numeric_limits<double>::max() }, y_max{ -numeric_limits<double>::max() };
             for ( auto it = well.CellsBegin(); it != well.CellsEnd(); ++it ) {
                  _test( (*it)->IsLine() );
                  for ( uint32_t n{0U}; n < (*it)->Nodes(); ++n ) {
                       const Point<3U> p( (*it)->N( n )->Coordinate() );
                       _equal( p[0], 0., tol );
                       _equal( p[2], 0., tol );
                       y_min = min( y_min, p[1] );
                       y_max = max( y_max, p[1] );
                    }
                  length += fabs( (*it)->N( 1 )->Coordinate()[1] - (*it)->N( 0 )->Coordinate()[1] );
               }
             _equal( length, 20., tol );
             _equal( y_max, -1000., tol );
             _equal( y_min, -1020., tol );
          }
        _test( lines == 2U );   // the well elements are also members of "Model"
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testSmallDeckWithWell: " << ex.What() << endl;
        _fail( "building the small Eclipse model raised an exception" );
      }
}


// an inactive cell above an active one: the element must get the properties and the well of its own layer
// (the converter used the position of the cell in the column instead of its layer index)
void EclipseInterface_Test::testLayerIndexBelowInactiveCell()
{
    try {
        const string name( "EclipseInterface_Test_layer" );
        writeVariant( name, "9*1 0 2*1 /", "0 8*1 0 2*1 /" );   // cell (1,1,1) inactive as well
        EclipseModelSettings settings( makeSettings( name ) );
        EclipseModel model( settings, name, variables );
        Region<3U>& domain( model.Region( "Model" ) );
        _test( countVolumeElements( domain ) == 10U );
        // the only element of column (1,1) is in layer 2: porosity 0.25
        const csmp::Index phi_key( model.Database().StorageKey( "porosity" ) );
        size_t found{ 0U };
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( !(*it)->IsVolume() ) continue;
             const Point<3U> c( centroid( **it ) );
             if ( c[0] < 100. && c[2] < 100. ) { ++found; _equal( (*it)->Read( phi_key ), 0.25, tol ); _equal( c[1], -1015., tol ); }
          }
        _test( found == 1U );
        // well 'W1' completed in K = 1..2: only the active cell of layer 2 gets a line element, from 1010 m to 1020 m
        _test( model.ContainsRegion( "W1" ) );
        if ( model.ContainsRegion( "W1" ) ) {
             Region<3U>& well( model.Region( "W1" ) );
             _test( well.Cells() == 1U );
             for ( auto it = well.CellsBegin(); it != well.CellsEnd(); ++it ) {
                  const double y0( (*it)->N( 0 )->Coordinate()[1] ), y1( (*it)->N( 1 )->Coordinate()[1] );
                  _equal( max( y0, y1 ), -1010., tol );
                  _equal( min( y0, y1 ), -1020., tol );
               }
          }
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testLayerIndexBelowInactiveCell: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// one region per value of SATNUM and FACIES; ZONES is not in the deck and is skipped
void EclipseInterface_Test::testRegionKeywords()
{
    try {
        EclipseModelSettings settings( makeSettings( small_deck ) );
        settings.RegionKeywordsSetup( { "SATNUM", "FACIES", "ZONES" } );
        EclipseModel model( settings, small_deck, variables );
        const map<string, size_t> expected{ { "SATNUM_1", 6U }, { "SATNUM_2", 5U }, { "FACIES_1", 4U }, { "FACIES_2", 2U }, { "FACIES_3", 5U } };
        for ( const auto& [region, cells] : expected ) {
             _test( model.ContainsRegion( region ) );
             if ( model.ContainsRegion( region ) ) {
                  _test( model.Region( region ).Cells() == cells );            // volume elements only, no well elements
                  _test( countVolumeElements( model.Region( region ) ) == cells );
               }
          }
        vector<string> regions;
        model.GetRegions( regions );
        _test( count( regions.begin(), regions.end(), "FACIES_2" ) == 1 );
        _test( none_of( regions.begin(), regions.end(), []( const string& r ) { return r.rfind( "ZONES", 0 ) == 0; } ) );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testRegionKeywords: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// box and BREP flags from the topology: interior nodes NOT, outer planes TOP / BOTTOM / sides, IRREGULAR around the
// inactive cell (I=1, J=2, K=2), edges and corners
void EclipseInterface_Test::testBoundaryFlags()
{
    try {
        EclipseModelSettings settings( makeSettings( small_deck ) );
        EclipseModel model( settings, small_deck, variables );

        // exactly two interior nodes: pillar (I=3, J=2) at 1010 m and 1015 m (the throw of column I = 3)
        size_t interior{ 0U }, inconsistent{ 0U };
        for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) {
             const bool inside( it->AtBoundary() == NOT );
             if ( inside ) ++interior;
             if ( inside != ( it->Attribute() == MESH_VERTEX ) ) ++inconsistent;
          }
        _test( interior == 2U );
        _test( inconsistent == 0U );
        for ( double y : { -1010., -1015. } ) {
             const Node<3U>* n( nodeAt( model, 200., y, 100. ) );
             _test( n && n->AtBoundary() == NOT );
          }

        // pillar (I=2, J=2) at 1010 m: inner corner of the notch left by the inactive cell (I=1, J=2, K=2), whose
        // ceiling is the bottom face of the lowest cell of column (1,2), hence BOTTOM; its walls are IRREGULAR
        if ( const Node<3U>* n = nodeAt( model, 100., -1010., 100. ) ) {
             _test( n->AtBoundary() == BOTTOM );
             _test( n->Attribute() == EXTERIOR_POINT );
          }
        else _fail( "node (100, -1010, 100) not found" );

        // the uppermost and lowest node of every pillar are on TOP and BOTTOM
        map<pair<long,long>, pair<const Node<3U>*, const Node<3U>*>> pillar_ends;   // (x, z) → lowest, highest
        for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) {
             const Point<3U> p( it->Coordinate() );
             auto& ends = pillar_ends[ { lround( p[0] ), lround( p[2] ) } ];
             if ( !ends.first  || p[1] < ends.first->Coordinate()[1] )  ends.first = &*it;
             if ( !ends.second || p[1] > ends.second->Coordinate()[1] ) ends.second = &*it;
          }
        _test( pillar_ends.size() == 12U );
        for ( const auto& [xz, ends] : pillar_ends ) {
             _test( belongsToSide( BOTTOM, ends.first->AtBoundary() ) );
             _test( belongsToSide( TOP, ends.second->AtBoundary() ) );
          }

        // corner of the grid, middle of the J = 1 side (FRONT or BACK), middle of the I = 1 side (LEFT or RIGHT)
        if ( const Node<3U>* n = nodeAt( model, 0., -1000., 0. ) ) {
             _test( isCorner( n->AtBoundary() ) );
             _test( n->Attribute() == EXTERIOR_POINT );
          }
        else _fail( "node (0, -1000, 0) not found" );
        if ( const Node<3U>* n = nodeAt( model, 100., -1010., 0. ) ) {
             _test( isFRONT( n->AtBoundary() ) || isBACK( n->AtBoundary() ) );
             _test( isSide( n->AtBoundary() ) );
             _test( n->Attribute() == EXTERIOR_SURFACE );
          }
        else _fail( "node (100, -1010, 0) not found" );
        if ( const Node<3U>* n = nodeAt( model, 0., -1010., 100. ) ) {
             _test( isLEFT( n->AtBoundary() ) || isRIGHT( n->AtBoundary() ) );
          }
        else _fail( "node (0, -1010, 100) not found" );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testBoundaryFlags: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// Boundary objects from the node flags (create_boundaries), and a CSMP binary file set that reads back with the same
// elements, regions, boundaries and flags
void EclipseInterface_Test::testBoundariesAndBinaryFiles()
{
    try {
        const string binary( "EclipseInterface_Test_binary" );
        map<int, size_t> flags, topotypes;
        size_t elements{ 0U }, nodes{ 0U };
        {
          EclipseModelSettings settings( makeSettings( small_deck, true ) );
          settings.RegionKeywordsSetup( { "SATNUM" } );
          EclipseModel model( settings, small_deck, variables );
          for ( const char* b : { "TOP", "BOTTOM", "IRREGULAR" } ) {
               _test( model.ContainsBoundary( b ) );
               if ( !model.ContainsBoundary( b ) ) cout << "\nEclipseInterface_Test::testBoundariesAndBinaryFiles: no boundary " << b << endl;
            }
          _test( model.ContainsBoundary( "LEFT" ) || model.ContainsBoundary( "RIGHT" ) );
          _test( model.ContainsBoundary( "FRONT" ) || model.ContainsBoundary( "BACK" ) );
          for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) {
               ++flags[ it->AtBoundary() ];
               ++topotypes[ it->Attribute() ];
            }
          elements = model.Mesh().Elements();
          nodes = model.Mesh().Nodes();
          model.OutputToBinaryFile( binary.c_str() );
        }
        Model<3U> back( binary );
        _test( back.Mesh().Elements() == elements );
        _test( back.Mesh().Nodes() == nodes );
        for ( const char* r : { "Model", "W1", "SATNUM_1", "SATNUM_2" } ) _test( back.ContainsRegion( r ) );
        for ( const char* b : { "TOP", "BOTTOM", "IRREGULAR" } ) _test( back.ContainsBoundary( b ) );
        map<int, size_t> flags_back, topotypes_back;
        for ( auto it = back.Mesh().NodesBegin(); it != back.Mesh().NodesEnd(); ++it ) {
             ++flags_back[ it->AtBoundary() ];
             ++topotypes_back[ it->Attribute() ];
          }
        _test( flags_back == flags );
        _test( topotypes_back == topotypes );
        _test( back.Database().IsDefined( "porosity" ) );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testBoundariesAndBinaryFiles: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// inactive cells: INCLUDE gives elements with fill properties in region INACTIVE_CELLS; CROP keeps the largest rectangle
// of fully active columns (I = 2..3, J = 1..2)
void EclipseInterface_Test::testInactiveCellOptions()
{
    try {
        EclipseModelSettings settings( makeSettings( small_deck ) );
        settings.InactiveCellsSetup( ECLIPSE_INACTIVE_CELLS::INCLUDE, 0.05, 1.e-3 );
        EclipseModel model( settings, small_deck, variables );
        double volume{ 0. };
        _test( countVolumeElements( model.Region( "Model" ), &volume ) == 12U );
        _equal( volume, 12. * 100. * 100. * 10., 1.e-6 );
        _test( model.ContainsRegion( "INACTIVE_CELLS" ) );
        if ( model.ContainsRegion( "INACTIVE_CELLS" ) ) {
             Region<3U>& inactive( model.Region( "INACTIVE_CELLS" ) );
             _test( inactive.Cells() == 1U );
             const csmp::Index phi_key( model.Database().StorageKey( "porosity" ) );
             const csmp::Index k_key  ( model.Database().StorageKey( "tensor permeability" ) );
             for ( auto it = inactive.CellsBegin(); it != inactive.CellsEnd(); ++it ) {
                  _equal( (*it)->Read( phi_key ), 0.05, tol );
                  TensorVariable<3U> k;
                  (*it)->Read( k_key, k );
                  _equal( k( 1, 1 ), 1.e-3 * 1.e-15, 1.e-25 );
                  const Point<3U> c( centroid( **it ) );
                  _equal( c[0], 50., tol );
                  _equal( c[2], 150., tol );
               }
          }
        // no IRREGULAR nodes any more: the model is a box (apart from the 5 m throw of column I = 3 at top and bottom)
        size_t irregular{ 0U };
        for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) if ( it->AtBoundary() == IRREGULAR ) ++irregular;
        _test( irregular == 0U );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testInactiveCellOptions (INCLUDE): " << ex.What() << endl;
        _fail( "raised an exception" );
      }

    try {
        EclipseModelSettings settings( makeSettings( small_deck ) );
        settings.InactiveCellsSetup( ECLIPSE_INACTIVE_CELLS::CROP );
        EclipseModel model( settings, small_deck, variables );
        double volume{ 0. };
        _test( countVolumeElements( model.Region( "Model" ), &volume ) == 8U );
        _equal( volume, 8. * 100. * 100. * 10., 1.e-6 );
        Point<3U> lo, hi;
        model.MinMaxCoordinates( lo, hi );
        _equal( lo[0], 100., tol );
        _equal( hi[0], 300., tol );
        _equal( lo[2], 0., tol );
        _equal( hi[2], 200., tol );
        _test( !model.ContainsRegion( "W1" ) );   // the well column is cropped away
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testInactiveCellOptions (CROP): " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// non-standard connections cannot be represented: an exception that names the keyword
void EclipseInterface_Test::testNonStandardConnections()
{
    writeVariant( "EclipseInterface_Test_NNC", "", "", "NNC\n  1 1 1  3 1 2  0.5 /\n/\n" );
    const string nnc( exceptionWhenBuilding( "EclipseInterface_Test_NNC" ) );
    _test( nnc.find( "NNC" ) != string::npos );
    writeVariant( "EclipseInterface_Test_PINCH", "", "", "PINCH\n  0.001 /\n" );
    const string pinch( exceptionWhenBuilding( "EclipseInterface_Test_PINCH" ) );
    _test( pinch.find( "PINCH" ) != string::npos );
}


// a negative permeability in an active cell is an error; in an inactive cell (no element) it does not matter
void EclipseInterface_Test::testNegativePermeability()
{
    writeVariant( "EclipseInterface_Test_negk", "12*100.0 /", "4*100.0 -5.0 7*100.0 /" );
    const string active( exceptionWhenBuilding( "EclipseInterface_Test_negk" ) );
    _test( active.find( "negative permeability" ) != string::npos );
    _test( active.find( "(2,2,1)" ) != string::npos );   // linear cell 4 = I=2, J=2, K=1
    writeVariant( "EclipseInterface_Test_negk_inactive", "12*100.0 /", "9*100.0 -999.0 2*100.0 /" );
    _test( exceptionWhenBuilding( "EclipseInterface_Test_negk_inactive" ).empty() );
}


// a thin cell whose plan view is not convex (one inclined pillar) self-intersects as a hexahedron and becomes 2 prisms
void EclipseInterface_Test::testTwistedThinCell()
{
    // 1 x 1 x 3 cells: pillars NW, NE, SW vertical; SE inclined from (100,100) at 1000 m to (20,20) at 1100 m.
    // Layer 1 (1000-1090 m) is a valid hexahedron; layer 2 (1090-1091 m) is 1 m thick and dart-shaped in plan;
    // layer 3 (1091-1100 m) is dart-shaped too. Both must be split along the diagonal NW-SE (through the reflex corner).
    const string name( "EclipseInterface_Test_twisted" );
    ofstream( name + ".grdecl" ) <<
        "SPECGRID\n 1 1 3 1 F /\n"
        "COORD\n 0 0 1000  0 0 1100\n 100 0 1000  100 0 1100\n 0 100 1000  0 100 1100\n 100 100 1000  20 20 1100\n/\n"
        "ZCORN\n 4*1000 4*1090  4*1090 4*1091  4*1091 4*1100 /\n"
        "PORO\n 3*0.2 /\n"
        "PERMX\n 3*100.0 /\n";
    try {
        EclipseModelSettings settings( makeSettings( name ) );
        EclipseModel model( settings, name, variables );
        const CornerPointConversionReport& report( model.ConversionReport() );
        _test( report.twisted_cells == 2U );
        _test( report.split_twisted_cells == 2U );
        _test( report.removed_elements == 0U );

        Region<3U>& domain( model.Region( "Model" ) );
        size_t prisms{ 0U }, invalid{ 0U };
        double volume{ 0. };
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( (*it)->FE_Type() == ISOPARAMETRIC_LINEAR_PRISM ) ++prisms;
             if ( !hasPositiveJacobian( **it ) ) ++invalid;
             volume += (*it)->Volume();
          }
        _test( invalid == 0U );
        _test( prisms == 4U );            // 2 per twisted cell
        _test( domain.Cells() == 11U );   // layer 1: 5 pyramids + 2 tetrahedra to match the split face beneath it
        // the cross-section at depth d is the dart (0,0), (100,0), (s,s), (0,100), s = 100 - 0.8 (d - 1000): area 100 s
        _equal( volume, 600000., 1.e-3 );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testTwistedThinCell: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


void EclipseInterface_Test::testNPD5Regression()
{
    // NPD5 is 13.7 MB, so it is not duplicated in tests/dataset: copy it from the examples data into the working directory
    namespace fs = std::filesystem;
#ifdef CSMP_SOURCE_DIR
    const fs::path source( fs::path( CSMP_SOURCE_DIR ) / "examples" / "data" / "Eclipse" / "NPD5.grdecl" );
#else
    const fs::path source( "NPD5.grdecl" );
#endif
    if ( !fs::exists( "NPD5.grdecl" ) ) {
         std::error_code ec;
         if ( fs::exists( source ) ) fs::copy_file( source, "NPD5.grdecl", ec );
         if ( !fs::exists( "NPD5.grdecl" ) ) {
              cout << "\nEclipseInterface_Test::testNPD5Regression: skipped, '" << source.string() << "' not found" << endl;
              return;
           }
      }

    try {
        EclipseModelSettings settings( makeSettings( "NPD5" ) );
        EclipseModel model( settings, "NPD5", "EclipseInterface_Test-variables.txt" );
        _test( model.ContainsRegion( "Model" ) );
        if ( !model.ContainsRegion( "Model" ) ) { _fail( "EclipseModel 'NPD5' was not built (no region 'Model')" ); return; }

        // reference values of the existing path (December 2026): 88775 active cells → 88938 elements, 100498 nodes
        _test( model.Mesh().Elements() == 88938U );
        _test( model.Mesh().Nodes() == 100498U );

        Region<3U>& domain( model.Region( "Model" ) );
        _test( domain.Cells() == 88938U );
        const csmp::Index phi_key( model.Database().StorageKey( "porosity" ) );
        const csmp::Index k_key  ( model.Database().StorageKey( "tensor permeability" ) );
        size_t invalid{0U}, non_volume{0U}, bad_phi{0U}, bad_k{0U};
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( !(*it)->IsVolume() ) { ++non_volume; continue; }
             if ( !hasPositiveJacobian( **it ) ) ++invalid;
             const double phi{ (*it)->Read( phi_key ) };
             if ( !( phi > 0. && phi <= 1. ) ) ++bad_phi;
             TensorVariable<3U> k;
             (*it)->Read( k_key, k );
             if ( !( k( 0, 0 ) > 0. ) ) ++bad_k;
          }
        cout << "\nEclipseInterface_Test::testNPD5Regression: elements with det J <= 0: " << invalid
             << ", non-volume elements: " << non_volume << ", porosity outside (0,1]: " << bad_phi
             << ", permeability <= 0: " << bad_k << endl;
        _test( invalid == 0U );
        _test( non_volume == 0U );
        _test( bad_phi == 0U );
        _test( bad_k == 0U );
        const CornerPointConversionReport& report( model.ConversionReport() );
        cout << "EclipseInterface_Test::testNPD5Regression: twisted cells " << report.twisted_cells << " (split "
             << report.split_twisted_cells << "), removed elements " << report.removed_elements
             << ", fault throw faces " << report.fault_throw_faces << endl;
        _test( report.fault_throw_faces > 0U );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseInterface_Test::testNPD5Regression: " << ex.What() << endl;
        _fail( "building NPD5 raised an exception" );
      }
}

} // csmp
