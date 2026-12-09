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

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>

using namespace std;

namespace csmp {

namespace {

const char* const grdecl_file   { "EclipseImport_Test.grdecl" };
const char* const variables_file{ "EclipseImport_Test-variables.txt" };

constexpr double cell_volume{ 100. * 100. * 10. };    // m³
constexpr double mD{ 9.869233e-16 };                  // m² per millidarcy
constexpr double tol{ 1.e-10 };

} // anonymous namespace


void EclipseImport_Test::run()
{
    TestParsing();
    TestGeometry();
    TestMesh();
    TestModelAndProperties();
    TestSameMeshAsOldPath();
    TestCpgIndices();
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

    // NPD5 is 13.7 MB, so it is not duplicated in tests/dataset: copy it from the examples data into the working directory
    namespace fs = std::filesystem;
    if ( !fs::exists( "NPD5.grdecl" ) ) {
#ifdef CSMP_SOURCE_DIR
         const fs::path source( fs::path( CSMP_SOURCE_DIR ) / "examples" / "data" / "Eclipse" / "NPD5.grdecl" );
         std::error_code ec;
         if ( fs::exists( source ) ) fs::copy_file( source, "NPD5.grdecl", ec );
#endif
      }
    if ( !fs::exists( "NPD5.grdecl" ) ) { cout << "\nEclipseImport_Test::TestSameMeshAsOldPath: NPD5 skipped (NPD5.grdecl not found)" << endl; return; }
    // properties are not compared: the old path clamps permeabilities to the range of its property setup
    CompareWithOldPath( "NPD5", 0, false );

    // NPD5 with the default settings: fault surfaces from its FAULTS records, on top of the same 88938 cell elements
    try {
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.create_boundaries = true;
        eclipse::ImportReport report;
        const std::unique_ptr<Model<3U>> model = eclipse::EclipseImporter( settings ).BuildModel( "NPD5.grdecl", "EclipseInterface_Test-variables.txt", &report );
        _test( !report.faults.empty() );
        size_t volume{ 0 }, surface{ 0 }, invalid{ 0 };
        for ( auto it = model->Mesh().ElementsBegin(); it != model->Mesh().ElementsEnd(); ++it ) {
             if ( it->IsVolume() ) ++volume;
             if ( it->IsSurface() ) ++surface;
             for ( uint32_t ip{ 0 }; it->IsVolume() && ip < it->IntegrationPoints(); ++ip )
               if ( it->det_J_AtIntegrationPoint( ip ) <= 0. ) { ++invalid; break; }
          }
        _test( volume == 88938 );
        _test( surface > 0 );
        _test( invalid == 0 );
        for ( const string& fault : report.faults ) _test( model->ContainsRegion( fault ) && model->Region( fault ).Cells() > 0 );
        cout << "\nEclipseImport_Test::TestSameMeshAsOldPath: NPD5 with defaults: " << volume << " volume elements, " << surface
             << " fault face elements in " << report.faults.size() << " fault regions, " << report.fault_throw_faces << " fault throw faces" << endl;
      }
    catch ( const csmp::Exception& ex ) {
        cout << "\nEclipseImport_Test::TestSameMeshAsOldPath (NPD5 defaults): " << ex.What() << endl;
        _fail( "importing NPD5 with the default settings raised an exception" );
      }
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
        eclipse::ImportSettings settings( eclipse::ImportSettings::Defaults() );
        settings.inactive_cells = inactive_mode == 0 ? eclipse::ImportSettings::InactiveCells::Exclude
                                  : inactive_mode == 1 ? eclipse::ImportSettings::InactiveCells::Include
                                                       : eclipse::ImportSettings::InactiveCells::Crop;
        settings.region_keywords   = region_keywords;
        settings.create_boundaries = true;
        settings.fault_surfaces    = false;   // the old path has no fault surfaces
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

} // csmp
