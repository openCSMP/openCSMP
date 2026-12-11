// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "EclipseImport_Test.h"

#include "EclipseImport.h"
#include "EclipseModel.h"
#include "Boundary.h"
#include "Region.h"
#include "Element.h"
#include "Node.h"
#include "TensorVariable.h"
#include "Box.h"
#include "CSMP_global_enumerations.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>

using namespace std;

namespace csmp {

namespace {

const char* const grdecl_file   { "EclipseImport_Test.grdecl" };
const char* const variables_file{ "EclipseImport_Test-variables.txt" };

constexpr double cell_volume{ 100. * 100. * 10. };    // m³
constexpr double mD{ 9.869233e-16 };                  // m² per millidarcy
constexpr double tol{ 1.e-10 };

/// writes '<name>.grdecl': the test deck with one text replaced (must occur once) and text appended
void writeVariant( const string& name, const string& from, const string& to, const string& append = "" )
{
    std::ifstream in( grdecl_file );
    std::stringstream buffer;
    buffer << in.rdbuf();
    string deck( buffer.str() );
    if ( !from.empty() ) {
         const size_t pos( deck.find( from ) );
         if ( pos == string::npos || deck.find( from, pos + 1 ) != string::npos )
           throw csmp::Exception( ERROR, "EclipseImport_Test::writeVariant", "'" + from + "' must occur exactly once" );
         deck.replace( pos, from.size(), to );
      }
    std::ofstream( name + ".grdecl" ) << deck << '\n' << append << '\n';
}

/// SATNUM per layer; FACIES 1 in columns I = 1..2 and 2 in column I = 3 of layer 1, 3 in layer 2
const char* const region_arrays{ "SATNUM\n  6*1 6*2 /\nFACIES\n  2*1 2 2*1 2 6*3 /\n" };

/// imports '<name>.grdecl' and returns the message of the csmp::Exception it raised, or "" if it was imported
string exceptionWhenImporting( const string& name, const eclipse::ImportSettings& settings = eclipse::ImportSettings::Defaults() )
{
    try { (void)eclipse::EclipseImporter( settings ).BuildModel( name + ".grdecl", variables_file ); }
    catch ( const csmp::Exception& ex ) { return ex.What(); }
    return "";
}

/// true if the Jacobian determinant of the element is positive at all its integration points
bool hasPositiveJacobian( const Element<3U>& e )
{
    for ( uint32_t ip{ 0U }; ip < e.IntegrationPoints(); ++ip )
      if ( e.det_J_AtIntegrationPoint( ip ) <= 0. ) return false;
    return true;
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
    for ( uint32_t n{ 0U }; n < e.Nodes(); ++n ) c += e.N( n )->Coordinate();
    c *= 1. / e.Nodes();
    return c;
}

/// NPD5 is 13.7 MB, so it is not duplicated in tests/dataset: copies it from the examples data into the working directory
bool npd5Available()
{
    namespace fs = std::filesystem;
    if ( !fs::exists( "NPD5.grdecl" ) ) {
#ifdef CSMP_SOURCE_DIR
         const fs::path source( fs::path( CSMP_SOURCE_DIR ) / "examples" / "data" / "Eclipse" / "NPD5.grdecl" );
         std::error_code ec;
         if ( fs::exists( source ) ) fs::copy_file( source, "NPD5.grdecl", ec );
#endif
      }
    return fs::exists( "NPD5.grdecl" );
}

// ---- reference meshes: a compact fingerprint of a model, stored in EclipseImport_Test-reference.txt ------------------

const char* const reference_file{ "EclipseImport_Test-reference.txt" };

/// counts and hashes compare exactly; the sums compare with the relative tolerance fingerprint_tol
struct MeshFingerprint {
    std::map<string, uint64_t> exact;    ///< nodes, elements, hashes of elements, node flags, regions, boundaries
    std::map<string, double>   sums;     ///< weighted coordinate sums, volume, properties
};
constexpr double fingerprint_tol{ 1.e-12 };

/// FNV-1a over 64-bit values
struct Hash64 {
    uint64_t h{ 1469598103934665603ULL };
    void Add( uint64_t v ) { for ( int b{ 0 }; b < 8; ++b ) { h ^= ( v >> ( 8 * b ) ) & 0xffU; h *= 1099511628211ULL; } }
    void Add( const string& s ) { for ( unsigned char c : s ) Add( uint64_t( c ) ); Add( uint64_t( s.size() ) ); }
};

/// weight of the n-th node or element in the sums: in [1, 2), so that renumbering changes the sums
double weightOf( size_t n ) { return 1. + double( ( n * 2654435761ULL ) % 1000ULL ) / 1000.; }

/**
fingerprint of a model: counts; hashes of the elements (number, type, nodes), of the node box and TOPOTYPE flags, of the
regions (name, elements) and of the boundaries (name, faces by their nodes); weighted sums of the node coordinates
relative to the first node, the total and weighted volume of the volume elements, and (if properties) weighted sums of
porosity and of the permeability diagonal
*/
MeshFingerprint fingerprintOf( Model<3U>& model, bool properties )
{
    MeshFingerprint f;
    f.exact["nodes"]    = model.Mesh().Nodes();
    f.exact["elements"] = model.Mesh().Elements();

    Hash64 flags;
    Point<3U> origin( 0. );
    bool first{ true };
    double sx{ 0. }, sy{ 0. }, sz{ 0. };
    for ( auto it = model.Mesh().NodesBegin(); it != model.Mesh().NodesEnd(); ++it ) {
         flags.Add( it->Idx() );
         flags.Add( uint64_t( int64_t( it->AtBoundary() ) ) );
         flags.Add( uint64_t( int64_t( it->Attribute() ) ) );
         const Point<3U> p( it->Coordinate() );
         if ( first ) { origin = p; first = false; }
         const double w( weightOf( it->Idx() ) );
         sx += w * ( p[0] - origin[0] );
         sy += w * ( p[1] - origin[1] );
         sz += w * ( p[2] - origin[2] );
      }
    f.exact["node flags hash"] = flags.h;
    f.sums["weighted x"] = sx;
    f.sums["weighted y"] = sy;
    f.sums["weighted z"] = sz;

    Hash64 elements;
    double volume{ 0. }, weighted_volume{ 0. };
    for ( auto it = model.Mesh().ElementsBegin(); it != model.Mesh().ElementsEnd(); ++it ) {
         elements.Add( it->Idx() );
         elements.Add( uint64_t( int64_t( it->FE()->ElementType() ) ) );
         elements.Add( it->Nodes() );
         for ( uint32_t n{ 0 }; n < it->Nodes(); ++n ) elements.Add( it->N( n )->Idx() );
         if ( it->IsVolume() ) { volume += it->Volume(); weighted_volume += weightOf( it->Idx() ) * it->Volume(); }
      }
    f.exact["elements hash"] = elements.h;
    f.sums["volume"] = volume;
    f.sums["weighted volume"] = weighted_volume;

    Hash64 regions;
    for ( auto it = model.RegionsBegin(); it != model.RegionsEnd(); ++it ) {
         regions.Add( it->first );
         vector<size_t> members;
         for ( auto c = it->second.CellsBegin(); c != it->second.CellsEnd(); ++c ) members.push_back( (*c)->Idx() );
         std::sort( members.begin(), members.end() );
         regions.Add( members.size() );
         for ( size_t e : members ) regions.Add( e );
      }
    f.exact["regions hash"] = regions.h;

    Hash64 boundaries;
    for ( auto it = model.BoundariesBegin(); it != model.BoundariesEnd(); ++it ) {
         boundaries.Add( it->first );
         vector<vector<size_t>> faces;
         for ( auto c = it->second.CellsBegin(); c != it->second.CellsEnd(); ++c ) {
              vector<size_t> nodes;
              for ( uint32_t n{ 0 }; n < (*c)->Nodes(); ++n ) nodes.push_back( (*c)->N( n )->Idx() );
              std::sort( nodes.begin(), nodes.end() );
              faces.push_back( nodes );
           }
         std::sort( faces.begin(), faces.end() );
         boundaries.Add( faces.size() );
         for ( const auto& nodes : faces ) { boundaries.Add( nodes.size() ); for ( size_t n : nodes ) boundaries.Add( n ); }
      }
    f.exact["boundaries hash"] = boundaries.h;

    if ( properties ) {
         const csmp::Index phi_key( model.Database().StorageKey( "porosity" ) );
         const csmp::Index k_key( model.Database().StorageKey( "tensor permeability" ) );
         double phi{ 0. }, kxx{ 0. }, kyy{ 0. }, kzz{ 0. };
         for ( auto it = model.Mesh().ElementsBegin(); it != model.Mesh().ElementsEnd(); ++it ) {
              if ( !it->IsVolume() ) continue;
              const double w( weightOf( it->Idx() ) );
              TensorVariable<3U> k;
              it->Read( k_key, k );
              phi += w * it->Read( phi_key );
              kxx += w * k( 0, 0 ) / mD;   // in mD, so that the sums are of order 1
              kyy += w * k( 1, 1 ) / mD;
              kzz += w * k( 2, 2 ) / mD;
           }
         f.sums["weighted porosity"] = phi;
         f.sums["weighted kxx (mD)"] = kxx;
         f.sums["weighted kyy (mD)"] = kyy;
         f.sums["weighted kzz (mD)"] = kzz;
      }
    return f;
}

/// the entries in which a fingerprint differs from the reference (only the entries the reference has, so a reference
/// without properties is compared without them)
vector<string> differencesFrom( const MeshFingerprint& reference, const MeshFingerprint& f )
{
    vector<string> d;
    for ( const auto& [key, value] : reference.exact ) {
         const auto it = f.exact.find( key );
         if ( it == f.exact.end() || it->second != value )
           d.push_back( key + ": " + ( it == f.exact.end() ? string( "missing" ) : to_string( it->second ) ) + " instead of " + to_string( value ) );
      }
    for ( const auto& [key, value] : reference.sums ) {
         const auto it = f.sums.find( key );
         if ( it == f.sums.end() || fabs( it->second - value ) > fingerprint_tol * std::max( { 1., fabs( value ), fabs( it->second ) } ) ) {
              std::ostringstream s;
              s.precision( 17 );
              s << key << ": " << ( it == f.sums.end() ? NAN : it->second ) << " instead of " << value;
              d.push_back( s.str() );
           }
      }
    return d;
}

/// the reference fingerprints by case: lines '<case> | <key> | <value>'; '#' starts a comment
std::map<string, MeshFingerprint> readReference( const string& file )
{
    std::map<string, MeshFingerprint> cases;
    std::ifstream in( file );
    if ( !in ) throw csmp::Exception( ERROR, "EclipseImport_Test::readReference", "cannot open '" + file + "'" );
    string line;
    while ( std::getline( in, line ) ) {
         if ( line.empty() || line[0] == '#' ) continue;
         const size_t a( line.find( " | " ) ), b( line.find( " | ", a + 3 ) );
         if ( a == string::npos || b == string::npos ) throw csmp::Exception( ERROR, "EclipseImport_Test::readReference", "bad line '" + line + "'" );
         const string name( line.substr( 0, a ) ), key( line.substr( a + 3, b - a - 3 ) ), value( line.substr( b + 3 ) );
         if ( key.find( "hash" ) != string::npos || key == "nodes" || key == "elements" ) cases[name].exact[key] = std::stoull( value );
         else cases[name].sums[key] = std::stod( value );
      }
    return cases;
}

void appendReference( const string& file, const string& name, const MeshFingerprint& f )
{
    std::ofstream out( file, std::ios::app );
    out.precision( 17 );
    for ( const auto& [key, value] : f.exact ) out << name << " | " << key << " | " << value << '\n';
    for ( const auto& [key, value] : f.sums )  out << name << " | " << key << " | " << value << '\n';
}

/// the cases of the reference: the deck, the inactive-cell mode and whether the properties belong to the reference
struct ReferenceCase { string deck; eclipse::ImportSettings::InactiveCells mode; bool properties; };
const vector<ReferenceCase> reference_cases{
    { "EclipseInterface_Test", eclipse::ImportSettings::InactiveCells::Exclude, true },
    { "EclipseInterface_Test", eclipse::ImportSettings::InactiveCells::Include, true },
    { "EclipseInterface_Test", eclipse::ImportSettings::InactiveCells::Crop,    true },
    { "NPD5",                  eclipse::ImportSettings::InactiveCells::Exclude, false } };   // the old path clamps NPD5 permeabilities

string caseName( const string& deck, eclipse::ImportSettings::InactiveCells mode )
{
    using M = eclipse::ImportSettings::InactiveCells;
    return deck + " / " + ( mode == M::Exclude ? "Exclude" : mode == M::Include ? "Include" : "Crop" );
}

/// the settings of the reference meshes: those of the old path's comparison (regions from SATNUM and FACIES, Boundary
/// objects, no fault surfaces)
eclipse::ImportSettings referenceSettings( eclipse::ImportSettings::InactiveCells mode )
{
    eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
    settings.inactive_cells    = mode;
    settings.region_keywords   = { "SATNUM", "FACIES" };
    settings.create_boundaries = true;
    settings.fault_surfaces    = false;
    return settings;
}
const char* const reference_variables{ "EclipseInterface_Test-variables.txt" };

} // anonymous namespace


void EclipseImport_Test::run()
{
    TestParsing();
    TestGeometry();
    TestMesh();
    TestModelAndProperties();
    TestSameMeshAsOldPath();
    TestCpgIndices();
    TestElementsAndWellGeometry();
    TestLayerIndexBelowInactiveCell();
    TestRegionKeywords();
    TestBoundaryFlags();
    TestBoundariesAndBinaryFiles();
    TestInactiveCellOptions();
    TestNegativePermeability();
    TestTwistedThinCell();
    TestNPD5Regression();
    TestReferenceMesh();
}


// ---------------------------------------------------------------------------------------------------------------------
// 1. Parsing: the Deck holds exactly what the file says, independently of keyword order and meshing
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestParsing()
{
    try {
        const eclipse::Deck deck = eclipse::GrdeclParser().Parse( grdecl_file );
        const auto& g = deck.grid;

        // SPECGRID
        _test( g.dims.nx == 3 && g.dims.ny == 2 && g.dims.nz == 2 );
        _test( g.dims.Cells() == 12 && g.dims.Pillars() == 12 );

        // array lengths: COORD 6 per pillar, ZCORN 8 per cell, ACTNUM 1 per cell
        _test( g.coord.size()  == 6 * g.dims.Pillars() );
        _test( g.zcorn.size()  == 8 * g.dims.Cells() );   // the old reader lost ZCORN after COORD
        _test( g.actnum.size() == g.dims.Cells() );

        // ZCORN starts with the top of cell (1,1,1) and contains the 5 m throw of column I = 3
        _test( !g.zcorn.empty() && g.zcorn.front() == 1000. );
        _test( std::count( g.zcorn.begin(), g.zcorn.end(), 1005. ) > 0 );

        // ACTNUM '9*1 0 2*1': exactly cell (I=1,J=2,K=2) = linear index 9 is inactive
        _test( g.actnum.size() == 12 && g.actnum[9] == 0 );
        _test( g.ActiveCells() == 11 );
        _test( !g.mapaxes.has_value() );
        g.Validate();   // must not throw for this consistent deck

        // repeat counts and INCLUDE: PORO '6*0.20 6*0.25' comes from EclipseImport_Test_PORO.inc
        _test( deck.cell_properties.count( "PORO" ) == 1 );
        if ( deck.cell_properties.count( "PORO" ) ) {
             const auto& poro = deck.cell_properties.at( "PORO" );
             _test( poro.size() == 12 );
             _test( poro.size() == 12 && poro[0] == 0.20 && poro[5] == 0.20 && poro[6] == 0.25 && poro[11] == 0.25 );
          }
        _test( deck.included_files.size() == 1 );
        _test( deck.included_files.size() == 1 && deck.included_files.front().filename() == "EclipseImport_Test_PORO.inc" );
        for ( const char* kw : { "PERMX", "PERMY", "PERMZ" } )
          _test( deck.cell_properties.count( kw ) == 1 && deck.cell_properties.at( kw ).size() == 12 );

        // unknown keywords are skipped, not misread: NOECHO has neither data nor '/', MAPUNITS has data
        const set<string> skipped( deck.skipped_keywords.begin(), deck.skipped_keywords.end() );
        _test( skipped.count( "NOECHO" ) == 1 );
        _test( skipped.count( "MAPUNITS" ) == 1 );
        _test( skipped.count( "/" ) == 0 );   // the old reader took a lone '/' for a keyword

        // FAULTS 'F1' 2 2 1 2 1 2 'X+' → 4 faces X+ of the cells I = 2 (0-based 1), J = 1..2, K = 1..2
        _test( deck.faults.size() == 4 );
        for ( const auto& f : deck.faults ) {
             _test( f.name == "F1" && f.face == eclipse::CellFace::Xplus && f.cell.i == 1 );
             _test( f.cell.j <= 1 && f.cell.k <= 1 );
          }
        set<eclipse::CellIndex> fault_cells;
        for ( const auto& f : deck.faults ) fault_cells.insert( f.cell );
        _test( fault_cells.size() == 4 );     // distinct cells: CellIndex orders by i, j AND k

        // WELSPECS: 'W1' at column (1,1), 'W2' at column (3,2), 0-based
        _test( deck.wells.size() == 2 );
        if ( deck.wells.size() == 2 ) {
             _test( deck.wells[0].name == "W1" && deck.wells[0].i == 0 && deck.wells[0].j == 0 );
             _test( deck.wells[1].name == "W2" && deck.wells[1].i == 2 && deck.wells[1].j == 1 );
             _equal( deck.wells[1].reference_depth, 1005., tol );
          }
        // COMPDAT: both records of 'W1' are kept (the old reader dropped the second), 'W2' is SHUT over K = 1..2
        size_t w1_open{0}, w2_shut{0};
        for ( const auto& c : deck.completions ) {
             if ( c.well == "W1" && c.open && c.cell.i == 0 && c.cell.j == 0 ) ++w1_open;
             if ( c.well == "W2" && !c.open && c.cell.i == 2 && c.cell.j == 1 ) ++w2_shut;
          }
        _test( deck.completions.size() == 4 );
        _test( w1_open == 2 );
        _test( w2_shut == 2 );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestParsing: " << ex.What() << endl;
        _fail( "parsing raised an exception" );
      }

    // an inconsistent deck is rejected with an exception that names the keyword
    try {
        const string truncated =
            "SPECGRID\n 1 1 1 1 F /\n"
            "COORD\n 0 0 0 0 0 1  1 0 0 1 0 1  0 1 0 0 1 1  1 1 0 1 1 1 /\n"
            "ZCORN\n 4*0 /\n";                                 // 4 instead of 8 values
        const eclipse::Deck bad = eclipse::GrdeclParser().ParseString( truncated );
        bool rejected{ false };
        try { bad.grid.Validate(); }
        catch ( const csmp::Exception& ex ) {
            rejected = string( ex.What() ).find( "ZCORN" ) != string::npos;
          }
        _test( rejected );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestParsing (inconsistent deck): " << ex.What() << endl;
        _fail( "parsing the inconsistent deck raised an exception before Validate()" );
      }

    // non-standard connections cannot be represented: the parser throws and names the keyword
    for ( const char* keyword : { "NNC", "EDITNNC", "PINCH" } ) {
         bool rejected{ false };
         try { (void)eclipse::GrdeclParser().ParseString( string( "SPECGRID\n 1 1 2 1 F /\n" ) + keyword + "\n 1 1 1 1 1 2 0.5 /\n/\n" ); }
         catch ( const csmp::Exception& ex ) { rejected = string( ex.What() ).find( keyword ) != string::npos; }
         _test( rejected );
      }
}


// ---------------------------------------------------------------------------------------------------------------------
// 2. Geometry: corner points and volumes from the validated data, in CSMP coordinates (y = −depth)
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestGeometry()
{
    try {
        const eclipse::Deck deck = eclipse::GrdeclParser().Parse( grdecl_file );
        const eclipse::CornerPointGeometry geometry( deck.grid );

        _test( geometry.IsActive( {0, 0, 0} ) );
        _test( !geometry.IsActive( {0, 1, 1} ) );

        _equal( geometry.CellVolume( {0, 0, 0} ), cell_volume, tol );
        _equal( geometry.CellVolume( {2, 1, 1} ), cell_volume, tol );   // displaced, but still 10 m thick

        // top of cell (1,1,1) at 1000 m depth, top of the displaced cell (3,1,1) at 1005 m: y = −depth
        const auto c000 = geometry.CellCorners( {0, 0, 0} );
        const auto c200 = geometry.CellCorners( {2, 0, 0} );
        _equal( c000[0][1], -1000., tol );
        _equal( c000[4][1], -1010., tol );
        _equal( c200[0][1], -1005., tol );
        _equal( c200[4][1], -1015., tol );
        // x east: cell (3,1,1) spans 200 m … 300 m
        _equal( std::min( { c200[0][0], c200[1][0], c200[2][0], c200[3][0] } ), 200., tol );
        _equal( std::max( { c200[0][0], c200[1][0], c200[2][0], c200[3][0] } ), 300., tol );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestGeometry: " << ex.What() << endl;
        _fail( "geometry raised an exception" );
      }
}


// ---------------------------------------------------------------------------------------------------------------------
// 3. Elements: one hexahedron per active (regular) cell, the well line elements, a complete element ↔ cell map
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestMesh()
{
    try {
        const eclipse::EclipseImporter importer( eclipse::ImportSettings::Defaults() );
        const eclipse::Deck       deck = importer.Read( grdecl_file );
        const eclipse::MeshResult mesh = importer.BuildMesh( deck );

        // every element of a cell maps back to it; the inactive cell has no element
        size_t hexahedra{ 0 }, lines{ 0 };
        for ( size_t e{ 0 }; e < mesh.vset.Elements(); ++e ) {
             const auto type = static_cast<CSMP_FEM_TYPE>( mesh.vset.ElementType( e ) );
             if ( type == ISOPARAMETRIC_LINEAR_HEXAHEDRON ) ++hexahedra;
             if ( type == ISOPARAMETRIC_LINEAR_BAR ) ++lines;
             const auto cell = mesh.cells.CellOf( e );
             if ( !cell ) continue;                       // fault face elements have no cell of their own
             const auto back = mesh.cells.ElementsOf( *cell );
             _test( std::find( back.begin(), back.end(), e ) != back.end() );
          }
        _test( hexahedra == 11 );                         // regular cells → one hexahedron each, no splitting
        _test( lines == 2 );                              // the two open completions of 'W1'; 'W2' is SHUT
        _test( mesh.cells.ElementsOf( {0, 1, 1} ).empty() );
        _test( mesh.cells.ElementsOf( {2, 1, 1} ).size() == 1 );
        _test( mesh.cells.ElementsOf( {0, 0, 0} ).size() == 2 );   // hexahedron + well line element

        // element numbers start at 0 and every element has a material id (the old CellGenerator started at UINT_MAX
        // and set no material ids)
        _test( mesh.cells.Elements() >= 13 );
        for ( size_t e{ 0 }; e < mesh.vset.Elements(); ++e ) (void)mesh.vset.Pmtrl( e );   // throws if missing

        // well regions: 'W1' only
        _test( mesh.wells == set<string>{ "W1" } );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestMesh: " << ex.What() << endl;
        _fail( "meshing raised an exception" );
      }
}


// ---------------------------------------------------------------------------------------------------------------------
// 4. Model and properties: complete import into a CSMP Model with SI properties and the fault region
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestModelAndProperties()
{
    try {
        const eclipse::EclipseImporter importer( eclipse::ImportSettings::Defaults() );
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = importer.BuildModel( grdecl_file, variables_file, &report );
        const eclipse::CellMap& cells = report.cells;
        _test( model != nullptr );
        if ( !model ) return;

        // the region "Model" with all elements, which callers such as read_and_configure_ECLIPSE_model() expect
        _test( model->ContainsRegion( "Model" ) );
        _test( report.removed_degenerate_elements == 0 );

        // well region 'W1': 2 line elements on the NW pillar of cell (1,1): x = 0, z = 0, 1000 m … 1020 m depth
        _test( report.wells == set<string>{ "W1" } );
        _test( model->ContainsRegion( "W1" ) && !model->ContainsRegion( "W2" ) );
        if ( model->ContainsRegion( "W1" ) ) {
             Region<3U>& well( model->Region( "W1" ) );
             _test( well.Cells() == 2 );
             for ( auto it = well.CellsBegin(); it != well.CellsEnd(); ++it ) {
                  _test( (*it)->IsLine() );
                  for ( uint32_t n{0U}; n < (*it)->Nodes(); ++n ) {
                       _equal( (*it)->N( n )->Coordinate()[0], 0., tol );
                       _equal( (*it)->N( n )->Coordinate()[2], 0., tol );
                    }
               }
          }
        _test( report.faults == set<string>{ "F1" } );
        _test( report.twisted_cells == 0 && report.fault_throw_faces > 0 );   // column I = 3 is displaced by 5 m

        // volume of the 11 active cells
        if ( model->ContainsRegion( "Model" ) ) _equal( model->Region( "Model" ).Volume(), 11. * cell_volume, 1.e-6 );

        // bounding box: y from −1025 m (bottom of the displaced column) to −1000 m
        Point<3U> lo, hi;
        model->MinMaxCoordinates( lo, hi );
        _equal( hi[1], -1000., tol );
        _equal( lo[1], -1025., tol );

        // fault 'F1' as its own region (or Boundary) with at least the 4 cell faces
        _test( model->ContainsRegion( "F1" ) || model->ContainsBoundary( "F1" ) );
        if ( model->ContainsRegion( "F1" ) ) _test( model->Region( "F1" ).Cells() >= 4 );

        // porosity per layer and the permeability tensor in m²
        const csmp::Index phi_key( model->Database().StorageKey( "porosity" ) );
        const csmp::Index k_key  ( model->Database().StorageKey( "tensor permeability" ) );
        Region<3U>& domain( model->Region( "Model" ) );
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( !(*it)->IsVolume() ) continue;
             const auto cell = cells.CellOf( (*it)->Idx() );
             _test( cell.has_value() );
             if ( !cell ) continue;
             _equal( (*it)->Read( phi_key ), cell->k == 0 ? 0.20 : 0.25, tol );
             TensorVariable<3U> k;
             (*it)->Read( k_key, k );
             _equal( k( 0, 0 ), 100. * mD, 1.e-6 );
             _equal( k( 2, 2 ),  10. * mD, 1.e-6 );
             _equal( k( 0, 1 ),   0.,      tol );
          }
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestModelAndProperties: " << ex.What() << endl;
        _fail( "the complete import raised an exception" );
      }
}


// ---------------------------------------------------------------------------------------------------------------------
// 5. Same mesh as the old path (stage 2: the cell conversion was moved into CornerPointCellConverter; the old path is the oracle)
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestSameMeshAsOldPath()
{
    CompareWithOldPath( "EclipseInterface_Test", 0, true );   // inactive cells excluded
    CompareWithOldPath( "EclipseInterface_Test", 1, true );   // included
    CompareWithOldPath( "EclipseInterface_Test", 2, true );   // cropped

    if ( !npd5Available() ) { cout << "\nEclipseImport_Test::TestSameMeshAsOldPath: NPD5 skipped (NPD5.grdecl not found)" << endl; return; }
    // properties are not compared: the old path clamps permeabilities to the range of its property setup
    CompareWithOldPath( "NPD5", 0, false );
    // NPD5 with the default settings (fault surfaces etc.): TestNPD5Regression
}


/// builds the deck with EclipseModel and with EclipseImporter and compares the models
void EclipseImport_Test::CompareWithOldPath( const std::string& deck, int inactive_mode, bool compare_properties )
{
    const char* const variables{ "EclipseInterface_Test-variables.txt" };
    const vector<string> region_keywords{ "SATNUM", "FACIES" };
    const string label = "EclipseImport_Test::CompareWithOldPath(" + deck + ", " + to_string( inactive_mode ) + "): ";
    try {
        // old path, with the settings of EclipseInterface_Test
        EclipseModelSettings old_settings( deck );
        old_settings.MeshSetup( deck, true, false, true );
        old_settings.PoroPropertySetup( "porosity", SCALAR, ELEMENT );
        old_settings.PermPropertySetup( "tensor permeability", TENSOR, ELEMENT, "mD" );
        old_settings.InactiveCellsSetup( inactive_mode == 0 ? ECLIPSE_INACTIVE_CELLS::EXCLUDE
                                         : inactive_mode == 1 ? ECLIPSE_INACTIVE_CELLS::INCLUDE : ECLIPSE_INACTIVE_CELLS::CROP );
        old_settings.RegionKeywordsSetup( region_keywords );
        EclipseModel old_model( old_settings, deck, variables );

        // new path
        // the settings of the reference meshes: regions SATNUM and FACIES, Boundary objects, no fault surfaces (the old
        // path has none)
        const eclipse::ImportSettings settings( referenceSettings( inactive_mode == 0 ? eclipse::ImportSettings::InactiveCells::Exclude
                                                                   : inactive_mode == 1 ? eclipse::ImportSettings::InactiveCells::Include
                                                                                        : eclipse::ImportSettings::InactiveCells::Crop ) );
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( deck + ".grdecl", variables, &report );
        _test( model != nullptr );
        if ( !model ) return;
        const EclipseModel& m_old = old_model;   // const access to Mesh()
        const Model<3U>&    m_new = *model;

        // nodes: same number, coordinates, box and TOPOTYPE flags, in the same order
        _test( m_old.Mesh().Nodes() == m_new.Mesh().Nodes() );
        size_t node_mismatch{ 0 };
        if ( m_old.Mesh().Nodes() == m_new.Mesh().Nodes() ) {
             auto a = m_old.Mesh().NodesBegin();
             for ( auto b = m_new.Mesh().NodesBegin(); b != m_new.Mesh().NodesEnd(); ++a, ++b ) {
                  const Point<3U> pa( a->Coordinate() ), pb( b->Coordinate() );
                  if ( a->Idx() != b->Idx() || fabs( pa[0] - pb[0] ) + fabs( pa[1] - pb[1] ) + fabs( pa[2] - pb[2] ) > 1.e-9
                       || a->AtBoundary() != b->AtBoundary() || a->Attribute() != b->Attribute() ) ++node_mismatch;
               }
          }
        _test( node_mismatch == 0 );

        // elements: same number, types and nodes, in the same order
        _test( m_old.Mesh().Elements() == m_new.Mesh().Elements() );
        size_t element_mismatch{ 0 };
        if ( m_old.Mesh().Elements() == m_new.Mesh().Elements() ) {
             auto a = m_old.Mesh().ElementsBegin();
             for ( auto b = m_new.Mesh().ElementsBegin(); b != m_new.Mesh().ElementsEnd(); ++a, ++b ) {
                  bool same = a->Idx() == b->Idx() && a->FE()->ElementType() == b->FE()->ElementType() && a->Nodes() == b->Nodes();
                  for ( uint32_t n{ 0 }; same && n < a->Nodes(); ++n ) same = a->N( n )->Idx() == b->N( n )->Idx();
                  if ( !same ) ++element_mismatch;
               }
          }
        _test( element_mismatch == 0 );

        // regions and boundaries: same names and sizes
        map<string, size_t> regions_old, regions_new, boundaries_old, boundaries_new;
        for ( auto it = old_model.RegionsBegin(); it != old_model.RegionsEnd(); ++it ) regions_old[it->first] = it->second.Cells();
        for ( auto it = model->RegionsBegin(); it != model->RegionsEnd(); ++it ) regions_new[it->first] = it->second.Cells();
        for ( auto it = old_model.BoundariesBegin(); it != old_model.BoundariesEnd(); ++it ) boundaries_old[it->first] = it->second.Cells();
        for ( auto it = model->BoundariesBegin(); it != model->BoundariesEnd(); ++it ) boundaries_new[it->first] = it->second.Cells();
        _test( regions_old == regions_new );
        _test( boundaries_old == boundaries_new );
        if ( regions_old != regions_new ) {
             cout << '\n' << label << "regions old:";
             for ( const auto& [n, c] : regions_old ) cout << ' ' << n << '(' << c << ')';
             cout << "\n" << label << "regions new:";
             for ( const auto& [n, c] : regions_new ) cout << ' ' << n << '(' << c << ')';
             cout << endl;
          }

        // properties of the volume elements
        if ( compare_properties && element_mismatch == 0 && m_old.Mesh().Elements() == m_new.Mesh().Elements() ) {
             const csmp::Index phi_old( old_model.Database().StorageKey( "porosity" ) ), phi_new( model->Database().StorageKey( "porosity" ) );
             const csmp::Index k_old( old_model.Database().StorageKey( "tensor permeability" ) );
             const csmp::Index k_new( model->Database().StorageKey( "tensor permeability" ) );
             size_t property_mismatch{ 0 };
             auto a = old_model.Mesh().ElementsBegin();
             for ( auto b = model->Mesh().ElementsBegin(); b != model->Mesh().ElementsEnd(); ++a, ++b ) {
                  if ( !b->IsVolume() ) continue;
                  TensorVariable<3U> ka, kb;
                  a->Read( k_old, ka );
                  b->Read( k_new, kb );
                  bool same = fabs( a->Read( phi_old ) - b->Read( phi_new ) ) < 1.e-12;
                  for ( uint32_t r{ 0 }; r < 3; ++r ) for ( uint32_t c{ 0 }; c < 3; ++c ) same = same && fabs( ka( r, c ) - kb( r, c ) ) < 1.e-25;
                  if ( !same ) ++property_mismatch;
               }
             _test( property_mismatch == 0 );
          }

        // report against the old conversion report
        const auto& old_report = old_model.ConversionReport();
        _test( report.fault_throw_faces == old_report.fault_throw_faces );
        _test( report.twisted_cells == old_report.twisted_cells && report.split_twisted_cells == old_report.split_twisted_cells );
        _test( report.removed_degenerate_elements == old_report.removed_elements );

        // the stored reference mesh (TestReferenceMesh) is what the old path builds; not while new fingerprints are written
        if ( !std::getenv( "CSMP_WRITE_ECLIPSE_REFERENCE" ) ) {
             const auto reference = readReference( reference_file );
             const auto it = reference.find( caseName( deck, settings.inactive_cells ) );
             _test( it != reference.end() );
             if ( it != reference.end() ) {
                  const vector<string> d( differencesFrom( it->second, fingerprintOf( old_model, compare_properties ) ) );
                  _test( d.empty() );
                  for ( const string& s : d ) cout << '\n' << label << "old path differs from the stored reference: " << s;
               }
          }

        cout << '\n' << label << m_new.Mesh().Elements() << " elements, " << m_new.Mesh().Nodes() << " nodes; mismatches: nodes "
             << node_mismatch << ", elements " << element_mismatch << endl;
      }
    catch ( const csmp::Exception& ex ) {
        cout << '\n' << label << ex.What() << endl;
        _fail( "building with the old path or the new import raised an exception" );
      }
}

// ---------------------------------------------------------------------------------------------------------------------
// 6. Cpg indices: optional element variable with the corner-point grid indices; CellMap as Eclipse-style cell access
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestCpgIndices()
{
    const char* const name{ eclipse::CellMap::variable_name };
    eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );

    // off by default: nothing written
    try {
        _test( !settings.cpg_indices );
        const eclipse::EclipseImporter importer( settings );
        const eclipse::MeshResult mesh = importer.BuildMesh( importer.Read( grdecl_file ) );
        bool written{ false };
        for ( auto it = mesh.vset.PropertyValuesBegin(); it != mesh.vset.PropertyValuesEnd(); ++it ) written = written || it->first == name;
        _test( !written );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestCpgIndices (off): " << ex.What() << endl;
        _fail( "raised an exception" );
      }

    // on: values per element, grid dimensions and activity, binary round trip with CellMap::FromModel()
    settings.cpg_indices = true;
    try {
        const eclipse::EclipseImporter importer( settings );
        const eclipse::GridDimensions dims = importer.Read( grdecl_file ).grid.dims;
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = importer.BuildModel( grdecl_file, variables_file, &report );
        const eclipse::CellMap& cells = report.cells;

        _test( cells.Dimensions().nx == dims.nx && cells.Dimensions().ny == dims.ny && cells.Dimensions().nz == dims.nz );
        _test( cells.IsActive( { 0, 0, 0 } ) );
        _test( !cells.IsActive( { 0, 1, 1 } ) );          // ACTNUM = 0 (I = 1, J = 2, K = 2), excluded
        _test( !cells.IsActive( { dims.nx, 0, 0 } ) );    // outside the grid

        const csmp::Index key( model->Database().StorageKey( name ) );
        size_t with_cell{ 0 }, without_cell{ 0 };
        for ( auto it = model->Mesh().ElementsBegin(); it != model->Mesh().ElementsEnd(); ++it ) {
             const std::vector<double> v = it->ReadArray( key );
             _test( v.size() == 4 );
             if ( v.size() != 4 ) continue;
             if ( const auto c = cells.CellOf( it->Idx() ) ) {
                  _test( v[0] == c->i + 1. && v[1] == c->j + 1. && v[2] == c->k + 1. && v[3] == dims.Linear( *c ) + 1. );
                  ++with_cell;
               }
             else {
                  _test( v[0] == 0. && v[1] == 0. && v[2] == 0. && v[3] == 0. );
                  ++without_cell;
               }
          }
        _test( with_cell == cells.Elements() );
        _test( without_cell > 0 );                         // the fault faces of F1 have no cell

        // a later run: the model read back from its binary files gives the same map
        const std::string binary{ "EclipseImport_Test_cpg" };
        model->OutputToBinaryFile( binary.c_str() );
        Model<3U> back( binary );
        const eclipse::CellMap rebuilt = eclipse::CellMap::FromModel( back );
        _test( rebuilt.Elements() == cells.Elements() );
        for ( size_t e{ 0 }; e < model->Mesh().Elements(); ++e ) _test( rebuilt.CellOf( e ) == cells.CellOf( e ) );
        _test( rebuilt.Dimensions().nx == dims.nx && rebuilt.Dimensions().ny == dims.ny && rebuilt.Dimensions().nz == dims.nz );
        _test( rebuilt.IsActive( { 0, 0, 0 } ) );
        _test( !rebuilt.IsActive( { 0, 1, 1 } ) );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestCpgIndices (on): " << ex.What() << endl;
        _fail( "raised an exception" );
      }

    // Include: the inactive cell is converted, so it is active in the map
    try {
        eclipse::ImportSettings include( settings );
        include.inactive_cells = eclipse::ImportSettings::InactiveCells::Include;
        const eclipse::EclipseImporter importer( include );
        const eclipse::MeshResult mesh = importer.BuildMesh( importer.Read( grdecl_file ) );
        _test( mesh.cells.IsActive( { 0, 1, 1 } ) );
        _test( !mesh.cells.ElementsOf( { 0, 1, 1 } ).empty() );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestCpgIndices (Include): " << ex.What() << endl;
        _fail( "raised an exception" );
      }

    // not declared in the variables file: the import throws and names the variable
    bool thrown{ false };
    try {
        eclipse::EclipseImporter( settings ).BuildModel( grdecl_file, "EclipseInterface_Test-variables.txt" );
      }
    catch ( const csmp::Exception& ex ) {
        thrown = std::string( ex.What() ).find( name ) != std::string::npos;
      }
    _test( thrown );
}

// ---------------------------------------------------------------------------------------------------------------------
// 7. Requirements ported from EclipseInterface_Test (the test of the old path), checked on the new importer alone
// ---------------------------------------------------------------------------------------------------------------------

// valid elements and the geometry of the well line elements (EclipseInterface_Test::testSmallDeckWithWell)
void EclipseImport_Test::TestElementsAndWellGeometry()
{
    try {
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( eclipse::ImportSettings::Defaults() ).BuildModel( grdecl_file, variables_file );
        Region<3U>& domain( model->Region( "Model" ) );
        size_t volumes{ 0U }, lines{ 0U }, invalid{ 0U };
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( (*it)->IsVolume() ) { ++volumes; if ( !hasPositiveJacobian( **it ) ) ++invalid; }
             else if ( (*it)->IsLine() ) ++lines;
          }
        _test( volumes == 11U );
        _test( invalid == 0U );
        _test( lines == 2U );   // the well elements are also members of "Model"

        // well 'W1': on the NW pillar of column (1,1), from 1000 m to 1020 m depth (y = −depth), 20 m long
        _test( model->ContainsRegion( "W1" ) );
        if ( model->ContainsRegion( "W1" ) ) {
             double length{ 0. }, y_min{ numeric_limits<double>::max() }, y_max{ -numeric_limits<double>::max() };
             Region<3U>& well( model->Region( "W1" ) );
             for ( auto it = well.CellsBegin(); it != well.CellsEnd(); ++it ) {
                  for ( uint32_t n{ 0U }; n < (*it)->Nodes(); ++n ) {
                       y_min = min( y_min, (*it)->N( n )->Coordinate()[1] );
                       y_max = max( y_max, (*it)->N( n )->Coordinate()[1] );
                    }
                  length += fabs( (*it)->N( 1 )->Coordinate()[1] - (*it)->N( 0 )->Coordinate()[1] );
               }
             _equal( length, 20., tol );
             _equal( y_max, -1000., tol );
             _equal( y_min, -1020., tol );
          }
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestElementsAndWellGeometry: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// an inactive cell above an active one: the element gets the properties and the well of its own layer (the old
// converter used the position of the cell in its column instead of its layer index)
void EclipseImport_Test::TestLayerIndexBelowInactiveCell()
{
    try {
        const string name( "EclipseImport_Test_layer" );
        writeVariant( name, "9*1 0 2*1 /", "0 8*1 0 2*1 /" );   // cell (1,1,1) inactive as well
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( eclipse::ImportSettings::Defaults() ).BuildModel( name + ".grdecl", variables_file );
        Region<3U>& domain( model->Region( "Model" ) );
        _test( countVolumeElements( domain ) == 10U );
        // the only element of column (1,1) is in layer 2: porosity 0.25, centre at 1015 m
        const csmp::Index phi_key( model->Database().StorageKey( "porosity" ) );
        size_t found{ 0U };
        for ( auto it = domain.CellsBegin(); it != domain.CellsEnd(); ++it ) {
             if ( !(*it)->IsVolume() ) continue;
             const Point<3U> c( centroid( **it ) );
             if ( c[0] < 100. && c[2] < 100. ) { ++found; _equal( (*it)->Read( phi_key ), 0.25, tol ); _equal( c[1], -1015., tol ); }
          }
        _test( found == 1U );
        // well 'W1' completed in K = 1 and K = 2: only the active cell of layer 2 gets a line element, 1010 m … 1020 m
        _test( model->ContainsRegion( "W1" ) );
        if ( model->ContainsRegion( "W1" ) ) {
             Region<3U>& well( model->Region( "W1" ) );
             _test( well.Cells() == 1U );
             for ( auto it = well.CellsBegin(); it != well.CellsEnd(); ++it ) {
                  const double y0( (*it)->N( 0 )->Coordinate()[1] ), y1( (*it)->N( 1 )->Coordinate()[1] );
                  _equal( max( y0, y1 ), -1010., tol );
                  _equal( min( y0, y1 ), -1020., tol );
               }
          }
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestLayerIndexBelowInactiveCell: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// one region per value of SATNUM and FACIES, with the volume elements only; ZONES is not in the deck and is skipped
void EclipseImport_Test::TestRegionKeywords()
{
    try {
        const string name( "EclipseImport_Test_regions" );
        writeVariant( name, "", "", region_arrays );
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.region_keywords = { "SATNUM", "FACIES", "ZONES" };
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( name + ".grdecl", variables_file, &report );
        const map<string, size_t> expected{ { "SATNUM_1", 6U }, { "SATNUM_2", 5U }, { "FACIES_1", 4U }, { "FACIES_2", 2U }, { "FACIES_3", 5U } };
        for ( const auto& [region, cells] : expected ) {
             _test( model->ContainsRegion( region ) );
             if ( model->ContainsRegion( region ) ) {
                  _test( model->Region( region ).Cells() == cells );            // no well or fault face elements
                  _test( countVolumeElements( model->Region( region ) ) == cells );
               }
          }
        set<string> expected_names;
        for ( const auto& [region, cells] : expected ) expected_names.insert( region );
        _test( report.regions == expected_names );                              // nothing for ZONES
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestRegionKeywords: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// box and TOPOTYPE flags from the topology: interior nodes NOT, outer planes TOP / BOTTOM / sides, IRREGULAR around
// the inactive cell (I=1, J=2, K=2), edges and corners
void EclipseImport_Test::TestBoundaryFlags()
{
    try {
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( eclipse::ImportSettings::Defaults() ).BuildModel( grdecl_file, variables_file );

        // exactly two interior nodes: pillar (I=3, J=2) at 1010 m and 1015 m (the throw of column I = 3)
        size_t interior{ 0U }, inconsistent{ 0U };
        for ( auto it = model->Mesh().NodesBegin(); it != model->Mesh().NodesEnd(); ++it ) {
             const bool inside( it->AtBoundary() == NOT );
             if ( inside ) ++interior;
             if ( inside != ( it->Attribute() == MESH_VERTEX ) ) ++inconsistent;
          }
        _test( interior == 2U );
        _test( inconsistent == 0U );
        for ( double y : { -1010., -1015. } ) {
             const Node<3U>* n( nodeAt( *model, 200., y, 100. ) );
             _test( n && n->AtBoundary() == NOT );
          }

        // pillar (I=2, J=2) at 1010 m: inner corner of the notch left by the inactive cell, whose ceiling is the bottom
        // face of the lowest cell of column (1,2), hence BOTTOM; its walls are IRREGULAR
        if ( const Node<3U>* n = nodeAt( *model, 100., -1010., 100. ) ) {
             _test( n->AtBoundary() == BOTTOM );
             _test( n->Attribute() == EXTERIOR_POINT );
          }
        else _fail( "node (100, -1010, 100) not found" );

        // the uppermost and lowest node of every pillar are on TOP and BOTTOM
        map<pair<long,long>, pair<const Node<3U>*, const Node<3U>*>> pillar_ends;   // (x, z) → lowest, highest
        for ( auto it = model->Mesh().NodesBegin(); it != model->Mesh().NodesEnd(); ++it ) {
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
        if ( const Node<3U>* n = nodeAt( *model, 0., -1000., 0. ) ) {
             _test( isCorner( n->AtBoundary() ) );
             _test( n->Attribute() == EXTERIOR_POINT );
          }
        else _fail( "node (0, -1000, 0) not found" );
        if ( const Node<3U>* n = nodeAt( *model, 100., -1010., 0. ) ) {
             _test( isFRONT( n->AtBoundary() ) || isBACK( n->AtBoundary() ) );
             _test( isSide( n->AtBoundary() ) );
             _test( n->Attribute() == EXTERIOR_SURFACE );
          }
        else _fail( "node (100, -1010, 0) not found" );
        if ( const Node<3U>* n = nodeAt( *model, 0., -1010., 100. ) ) _test( isLEFT( n->AtBoundary() ) || isRIGHT( n->AtBoundary() ) );
        else _fail( "node (0, -1010, 100) not found" );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestBoundaryFlags: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// Boundary objects from the node flags (create_boundaries), and a CSMP binary file set that reads back with the same
// elements, regions, boundaries and flags
void EclipseImport_Test::TestBoundariesAndBinaryFiles()
{
    try {
        const string name( "EclipseImport_Test_boundaries" ), binary( "EclipseImport_Test_binary" );
        writeVariant( name, "", "", region_arrays );
        map<int, size_t> flags, topotypes;
        size_t elements{ 0U }, nodes{ 0U };
        {
          eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
          settings.create_boundaries = true;
          settings.region_keywords   = { "SATNUM" };
          const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( name + ".grdecl", variables_file );
          for ( const char* b : { "TOP", "BOTTOM", "IRREGULAR" } ) {
               _test( model->ContainsBoundary( b ) );
               if ( !model->ContainsBoundary( b ) ) cout << "\nEclipseImport_Test::TestBoundariesAndBinaryFiles: no boundary " << b << endl;
            }
          _test( model->ContainsBoundary( "LEFT" ) || model->ContainsBoundary( "RIGHT" ) );
          _test( model->ContainsBoundary( "FRONT" ) || model->ContainsBoundary( "BACK" ) );
          for ( auto it = model->Mesh().NodesBegin(); it != model->Mesh().NodesEnd(); ++it ) {
               ++flags[ it->AtBoundary() ];
               ++topotypes[ it->Attribute() ];
            }
          elements = model->Mesh().Elements();
          nodes    = model->Mesh().Nodes();
          model->OutputToBinaryFile( binary.c_str() );
        }
        Model<3U> back( binary );
        _test( back.Mesh().Elements() == elements );
        _test( back.Mesh().Nodes() == nodes );
        for ( const char* r : { "Model", "W1", "F1", "SATNUM_1", "SATNUM_2" } ) _test( back.ContainsRegion( r ) );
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
        cout << "\nEclipseImport_Test::TestBoundariesAndBinaryFiles: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// inactive cells: Include gives elements with the fill properties in region INACTIVE_CELLS; Crop keeps the largest
// rectangle of fully active columns (I = 2..3, J = 1..2)
void EclipseImport_Test::TestInactiveCellOptions()
{
    try {
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.inactive_cells           = eclipse::ImportSettings::InactiveCells::Include;
        settings.inactive_porosity        = 0.05;
        settings.inactive_permeability_mD = 1.e-3;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( grdecl_file, variables_file );
        double volume{ 0. };
        _test( countVolumeElements( model->Region( "Model" ), &volume ) == 12U );
        _equal( volume, 12. * cell_volume, 1.e-6 );
        _test( model->ContainsRegion( "INACTIVE_CELLS" ) );
        if ( model->ContainsRegion( "INACTIVE_CELLS" ) ) {
             Region<3U>& inactive( model->Region( "INACTIVE_CELLS" ) );
             _test( inactive.Cells() == 1U );
             const csmp::Index phi_key( model->Database().StorageKey( "porosity" ) );
             const csmp::Index k_key  ( model->Database().StorageKey( "tensor permeability" ) );
             for ( auto it = inactive.CellsBegin(); it != inactive.CellsEnd(); ++it ) {
                  _equal( (*it)->Read( phi_key ), 0.05, tol );
                  TensorVariable<3U> k;
                  (*it)->Read( k_key, k );
                  _equal( k( 1, 1 ), 1.e-3 * 1.e-15, 1.e-25 );   // ImportSettings::Defaults(): mD → m² with 1e-15
                  const Point<3U> c( centroid( **it ) );
                  _equal( c[0], 50., tol );
                  _equal( c[2], 150., tol );
               }
          }
        // no IRREGULAR nodes any more: the model is a box (apart from the 5 m throw of column I = 3 at top and bottom)
        size_t irregular{ 0U };
        for ( auto it = model->Mesh().NodesBegin(); it != model->Mesh().NodesEnd(); ++it ) if ( it->AtBoundary() == IRREGULAR ) ++irregular;
        _test( irregular == 0U );
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestInactiveCellOptions (Include): " << ex.What() << endl;
        _fail( "raised an exception" );
      }

    try {
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.inactive_cells = eclipse::ImportSettings::InactiveCells::Crop;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( grdecl_file, variables_file );
        double volume{ 0. };
        _test( countVolumeElements( model->Region( "Model" ), &volume ) == 8U );
        _equal( volume, 8. * cell_volume, 1.e-6 );
        Point<3U> lo, hi;
        model->MinMaxCoordinates( lo, hi );
        _equal( lo[0], 100., tol );
        _equal( hi[0], 300., tol );
        _equal( lo[2], 0., tol );
        _equal( hi[2], 200., tol );
        _test( !model->ContainsRegion( "W1" ) );   // the well column is cropped away
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestInactiveCellOptions (Crop): " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// a negative permeability in a cell with elements is an error that names the cell; in an inactive cell it does not matter
void EclipseImport_Test::TestNegativePermeability()
{
    writeVariant( "EclipseImport_Test_negk", "PERMX\n  12*100.0 /", "PERMX\n  4*100.0 -5.0 7*100.0 /" );
    const string active( exceptionWhenImporting( "EclipseImport_Test_negk" ) );
    _test( active.find( "negative permeability" ) != string::npos );
    _test( active.find( "(2,2,1)" ) != string::npos );   // linear cell 4 = I=2, J=2, K=1
    writeVariant( "EclipseImport_Test_negk_inactive", "PERMX\n  12*100.0 /", "PERMX\n  9*100.0 -999.0 2*100.0 /" );
    _test( exceptionWhenImporting( "EclipseImport_Test_negk_inactive" ).empty() );
}


// a thin cell whose plan view is not convex (one inclined pillar) self-intersects as a hexahedron and becomes 2 prisms
void EclipseImport_Test::TestTwistedThinCell()
{
    // 1 x 1 x 3 cells: pillars NW, NE, SW vertical; SE inclined from (100,100) at 1000 m to (20,20) at 1100 m.
    // Layer 1 (1000-1090 m) is a valid hexahedron; layer 2 (1090-1091 m) is 1 m thick and dart-shaped in plan;
    // layer 3 (1091-1100 m) is dart-shaped too. Both must be split along the diagonal NW-SE (through the reflex corner).
    const string name( "EclipseImport_Test_twisted" );
    std::ofstream( name + ".grdecl" ) <<
        "SPECGRID\n 1 1 3 1 F /\n"
        "COORD\n 0 0 1000  0 0 1100\n 100 0 1000  100 0 1100\n 0 100 1000  0 100 1100\n 100 100 1000  20 20 1100\n/\n"
        "ZCORN\n 4*1000 4*1090  4*1090 4*1091  4*1091 4*1100 /\n"
        "PORO\n 3*0.2 /\n"
        "PERMX\n 3*100.0 /\n";
    try {
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( eclipse::ImportSettings::Defaults() ).BuildModel( name + ".grdecl", variables_file, &report );
        _test( report.twisted_cells == 2U );
        _test( report.split_twisted_cells == 2U );
        _test( report.removed_degenerate_elements == 0U );

        Region<3U>& domain( model->Region( "Model" ) );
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
        cout << "\nEclipseImport_Test::TestTwistedThinCell: " << ex.What() << endl;
        _fail( "raised an exception" );
      }
}


// NPD5 with the default settings: the regression baseline of the new importer (EclipseInterface_Test::testNPD5Regression)
void EclipseImport_Test::TestNPD5Regression()
{
    if ( !npd5Available() ) { cout << "\nEclipseImport_Test::TestNPD5Regression: skipped (NPD5.grdecl not found)" << endl; return; }
    try {
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.create_boundaries = true;
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( "NPD5.grdecl", "EclipseInterface_Test-variables.txt", &report );

        // reference values (December 2026): 88775 active cells → 88938 cell elements and 100498 nodes, as the old path
        _test( model->Mesh().Nodes() == 100498U );
        _test( !report.faults.empty() );
        const csmp::Index phi_key( model->Database().StorageKey( "porosity" ) );
        const csmp::Index k_key  ( model->Database().StorageKey( "tensor permeability" ) );
        size_t volume{ 0 }, surface{ 0 }, other{ 0 }, invalid{ 0 }, bad_phi{ 0 }, bad_k{ 0 };
        for ( auto it = model->Mesh().ElementsBegin(); it != model->Mesh().ElementsEnd(); ++it ) {
             if ( it->IsSurface() ) { ++surface; continue; }
             if ( !it->IsVolume() ) { ++other; continue; }
             ++volume;
             if ( !hasPositiveJacobian( *it ) ) ++invalid;
             const double phi{ it->Read( phi_key ) };
             if ( !( phi > 0. && phi <= 1. ) ) ++bad_phi;
             TensorVariable<3U> k;
             it->Read( k_key, k );
             if ( !( k( 0, 0 ) > 0. ) ) ++bad_k;
          }
        _test( volume == 88938U );
        _test( surface > 0U );     // fault faces
        _test( other == 0U );      // NPD5 has no wells
        _test( invalid == 0U );
        _test( bad_phi == 0U );
        _test( bad_k == 0U );
        _test( report.fault_throw_faces == 1173U );
        _test( report.removed_degenerate_elements == 2U );   // two invalid tetrahedra of degenerate cells (README, still open)
        _test( report.twisted_cells == 0U );
        for ( const string& fault : report.faults ) _test( model->ContainsRegion( fault ) && model->Region( fault ).Cells() > 0 );
        cout << "\nEclipseImport_Test::TestNPD5Regression: " << volume << " volume elements, " << surface << " fault face elements in "
             << report.faults.size() << " fault regions; porosity outside (0,1]: " << bad_phi << ", permeability <= 0: " << bad_k
             << ", det J <= 0: " << invalid << ", fault throw faces " << report.fault_throw_faces << endl;
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestNPD5Regression: " << ex.What() << endl;
        _fail( "importing NPD5 with the default settings raised an exception" );
      }
}

// ---------------------------------------------------------------------------------------------------------------------
// 8. Reference meshes: the stored fingerprints (EclipseImport_Test-reference.txt) of the meshes that TestSameMeshAsOldPath
//    compares with the old path. They replace the old path as the reference when it is removed (step 7). While the old
//    path exists, CompareWithOldPath() checks that it gives the stored fingerprints too.
//    To store new fingerprints after an intended change of the mesh: run with CSMP_WRITE_ECLIPSE_REFERENCE=<file>, check
//    the differences, and copy the file to tests/dataset/EclipseImport_Test-reference.txt.
// ---------------------------------------------------------------------------------------------------------------------
void EclipseImport_Test::TestReferenceMesh()
{
    const char* const write_to = std::getenv( "CSMP_WRITE_ECLIPSE_REFERENCE" );
    std::map<string, MeshFingerprint> reference;
    if ( write_to ) {
         std::ofstream( write_to ) <<
             "# EclipseImport_Test reference meshes (EclipseImport_Test::TestReferenceMesh): fingerprints of the meshes the\n"
             "# old path (EclipseModel) builds, which the new importer must reproduce. Lines: <case> | <key> | <value>.\n"
             "# Counts and hashes compare exactly, sums with a relative tolerance of 1e-12. Written with\n"
             "# CSMP_WRITE_ECLIPSE_REFERENCE=<file>; settings: regions SATNUM and FACIES, Boundary objects, no fault surfaces.\n";
      }
    else {
         try { reference = readReference( reference_file ); }
         catch ( const csmp::Exception& ex ) {
             cout << "\nEclipseImport_Test::TestReferenceMesh: " << ex.What() << endl;
             _fail( "no reference meshes" );
             return;
           }
      }

    for ( const ReferenceCase& c : reference_cases ) {
         const string name( caseName( c.deck, c.mode ) );
         if ( c.deck == "NPD5" && !npd5Available() ) { cout << "\nEclipseImport_Test::TestReferenceMesh: " << name << " skipped (NPD5.grdecl not found)" << endl; continue; }
         try {
             const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( referenceSettings( c.mode ) ).BuildModel( c.deck + ".grdecl", reference_variables );
             const MeshFingerprint f( fingerprintOf( *model, c.properties ) );
             if ( write_to ) {
                  appendReference( write_to, name, f );
                  cout << "\nEclipseImport_Test::TestReferenceMesh: " << name << " written to '" << write_to << "'" << endl;
                  continue;
               }
             const auto it = reference.find( name );
             _test( it != reference.end() );
             if ( it == reference.end() ) { cout << "\nEclipseImport_Test::TestReferenceMesh: no reference for " << name << endl; continue; }
             const vector<string> d( differencesFrom( it->second, f ) );
             _test( d.empty() );
             for ( const string& s : d ) cout << "\nEclipseImport_Test::TestReferenceMesh: " << name << ": " << s;
             cout << "\nEclipseImport_Test::TestReferenceMesh: " << name << ": " << ( d.empty() ? "same as the reference" : "DIFFERS from the reference" ) << endl;
           }
         catch ( const csmp::Exception& ex ) {
             cout << "\nEclipseImport_Test::TestReferenceMesh (" << name << "): " << ex.What() << endl;
             _fail( "raised an exception" );
           }
      }
    // writing is not testing: a run with CSMP_WRITE_ECLIPSE_REFERENCE set must not pass unnoticed
    if ( write_to ) _fail( "reference meshes written (CSMP_WRITE_ECLIPSE_REFERENCE is set), not compared" );
}

} // csmp
