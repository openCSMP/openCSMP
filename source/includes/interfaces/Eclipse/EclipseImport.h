// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ECLIPSE_IMPORT_H
#define CSMP_ECLIPSE_IMPORT_H

/**
    @file EclipseImport.h

    INTERFACE DRAFT of the redesigned Eclipse (*.grdecl) import, see the design document
    "Eclipse Interface Redesign". Nothing here is implemented yet: every function throws a
    csmp::Exception "not implemented", so that EclipseImport_Test compiles and fails, and states
    what the implementation has to deliver.

    Pipeline (each stage has one job and hands a value to the next):

        GrdeclTokenizer → GrdeclParser → Deck ─┬→ CornerPointGeometry → CornerPointMesher → MeshResult
                                               ├→ FaultSurfaceBuilder ─────────────────────┤
                                               └→ PropertyMapper ──────────────────────────┘
                                                                         EclipseImporter (facade) → Model<3U>

    - The parser knows nothing about meshes; the Deck is plain data that can be validated on its own.
    - Grid dimensions live in one place (Deck::grid.dims); nothing depends on the order of keywords.
    - Errors are exceptions that reach the caller (no stage swallows them or returns 'true' regardless).
    - Element ↔ cell mapping (CellMap) is produced by the mesher, not reconstructed afterwards.
*/

#include "Exception.h"
#include "CSMP_global_enumerations.h"
#include "Point.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "Model.h"

#include <array>
#include <compare>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace csmp::eclipse {

[[noreturn]] inline void notImplemented( const char* where )
{
    throw csmp::Exception( ERROR, where, "not implemented yet (Eclipse interface redesign, see EclipseImport.h)" );
}


// =====================================================================================================================
// 1. Plain data
// =====================================================================================================================

/// (i,j,k) index of a corner-point cell, 0-based; total ordering and hashing over all three indices
struct CellIndex {
    uint32_t i{0}, j{0}, k{0};
    auto operator<=>( const CellIndex& ) const = default;
};

/// faces of a corner-point cell in Eclipse notation (X+ = face towards I+1 etc.)
enum class CellFace : std::int8_t { Xminus, Xplus, Yminus, Yplus, Zminus, Zplus };

struct GridDimensions {
    uint32_t nx{0}, ny{0}, nz{0};
    size_t Cells()   const { return size_t(nx) * ny * nz; }
    size_t Pillars() const { return size_t(nx + 1) * (ny + 1); }
    /// linear Eclipse cell number, I fastest, then J, then K
    size_t Linear( const CellIndex& c ) const { return c.i + size_t(nx) * ( c.j + size_t(ny) * c.k ); }
};

/// one cell face of a fault (a FAULTS record covering several cells is expanded into such faces)
struct FaultFace {
    std::string name;
    CellIndex   cell;
    CellFace    face{CellFace::Xplus};
};

/// geometry keywords of a corner-point grid as read from file (Eclipse units and conventions)
struct CornerPointData {
    GridDimensions      dims;          ///< SPECGRID or DIMENS
    std::vector<double> coord;         ///< COORD: 6 values per pillar (top x y z, bottom x y z), I fastest
    std::vector<double> zcorn;         ///< ZCORN: 8 depths per cell in Eclipse book-page order
    std::vector<int>    actnum;        ///< ACTNUM: one flag per cell; empty = all cells active
    std::optional<std::array<double,6>> mapaxes;  ///< MAPAXES, if given

    /// throws a csmp::Exception naming the offending keyword if any array length does not match dims
    void Validate() const { notImplemented( "CornerPointData::Validate" ); }
    size_t ActiveCells() const { notImplemented( "CornerPointData::ActiveCells" ); }
};

/// everything read from a *.grdecl file and its INCLUDE files, before any meshing
struct Deck {
    CornerPointData                             grid;
    std::map<std::string, std::vector<double>>  cell_properties;    ///< PORO, PERMX, NTG, SATNUM, ... (one value per cell)
    std::vector<FaultFace>                      faults;             ///< FAULTS, expanded to single faces
    std::map<std::string, double>               fault_multipliers;  ///< MULTFLT
    std::vector<std::string>                    skipped_keywords;   ///< keywords that were recognised as unknown and skipped
    std::vector<std::filesystem::path>          included_files;     ///< INCLUDE files that were read
};


// =====================================================================================================================
// 2. Reading
// =====================================================================================================================

/// one token of a grdecl stream: a keyword, a value (repeat counts n*v already expanded by the parser), or '/'
struct Token {
    enum class Kind { Keyword, Value, String, Terminator, End } kind{Kind::End};
    std::string text;
    size_t      line{0};
};

/// splits a grdecl stream into tokens: removes '--' comments (also at line ends), keeps quoted strings,
/// reports '/' as Terminator and the source line of every token for error messages
class GrdeclTokenizer {
  public:
    GrdeclTokenizer( std::istream& in, std::string source_name ) : in_( in ), source_( std::move( source_name ) ) {}
    Token Next() { notImplemented( "GrdeclTokenizer::Next" ); }
    const std::string& Source() const { return source_; }
  private:
    std::istream& in_;
    std::string   source_;
};

/// reads keywords into a Deck. Keyword handlers are registered in one table; a keyword without a handler is
/// skipped: data keywords up to their '/', and keywords known to carry no data (NOECHO, ECHO, ...) without
/// consuming anything. INCLUDE files are resolved relative to the including file.
class GrdeclParser {
  public:
    Deck Parse( const std::filesystem::path& grdecl_file ) const { notImplemented( "GrdeclParser::Parse" ); }
    /// for tests: parses text; INCLUDE paths are resolved relative to base_dir
    Deck ParseString( const std::string& text, const std::filesystem::path& base_dir = {} ) const
      { notImplemented( "GrdeclParser::ParseString" ); }
};


// =====================================================================================================================
// 3. Geometry and meshing
// =====================================================================================================================

/// pillars and cell corner points of a validated CornerPointData, in CSMP coordinates
/// (x east, y up = −depth, z north; MAPAXES applied if present)
class CornerPointGeometry {
  public:
    explicit CornerPointGeometry( const CornerPointData& grid ) : grid_( grid ) {}
    const GridDimensions& Dimensions() const { return grid_.dims; }
    bool IsActive( const CellIndex& ) const { notImplemented( "CornerPointGeometry::IsActive" ); }
    /// the 8 corners in Eclipse order (top NW, NE, SW, SE, then bottom)
    std::array<Point<3U>,8> CellCorners( const CellIndex& ) const { notImplemented( "CornerPointGeometry::CellCorners" ); }
    double CellVolume( const CellIndex& ) const { notImplemented( "CornerPointGeometry::CellVolume" ); }
  private:
    const CornerPointData& grid_;
};

/// bidirectional map between CSMP element numbers and corner-point cells (a degenerate cell may give several elements)
class CellMap {
  public:
    void Add( size_t element, const CellIndex& cell ) { notImplemented( "CellMap::Add" ); }
    std::optional<CellIndex> CellOf( size_t element ) const { notImplemented( "CellMap::CellOf" ); }
    std::vector<size_t>      ElementsOf( const CellIndex& cell ) const { notImplemented( "CellMap::ElementsOf" ); }
    size_t                   Elements() const { notImplemented( "CellMap::Elements" ); }
};

/// mesh in CSMP form plus the map back to the corner-point cells
struct MeshResult {
    VSet<3U>      vset;
    ModelTopology topology{ true };
    CellMap       cells;
};

/// options of the import
struct ImportSettings {
    bool exclude_inactive_cells{ true };   ///< inactive cells (ACTNUM = 0) produce no elements
    bool tetrahedra{ false };              ///< split every cell into tetrahedra instead of hexahedron-dominant meshing
    bool fault_surfaces{ true };           ///< create face elements and a region per fault

    /// how an Eclipse keyword becomes a CSMP variable, including the unit conversion to SI
    struct PropertyMapping {
        std::string   keyword;             ///< e.g. "PORO", or "PERM" for PERMX/PERMY/PERMZ as one tensor
        std::string   csmp_name;           ///< e.g. "porosity", "tensor permeability"
        VARIABLE_TYPE type{ SCALAR };
        PLACEMENT     place{ ELEMENT };
        double        to_SI{ 1. };         ///< factor from file unit to SI, e.g. 9.869233e-16 for mD → m²
    };
    std::vector<PropertyMapping> properties;

    /// porosity (PORO → "porosity") and permeability (PERMX/Y/Z → "tensor permeability", mD → m²)
    static ImportSettings Defaults() { notImplemented( "ImportSettings::Defaults" ); }
};

/// turns the cells of a CornerPointGeometry into finite elements (strategy: hexahedron-dominant or tetrahedral)
class CornerPointMesher {
  public:
    virtual ~CornerPointMesher() = default;
    virtual void Mesh( const CornerPointGeometry&, const ImportSettings&, MeshResult& ) const = 0;
    static std::unique_ptr<CornerPointMesher> Create( const ImportSettings& )
      { notImplemented( "CornerPointMesher::Create" ); }
};

/// face elements on the fault planes of the Deck, collected into one region (or Boundary) per fault name
class FaultSurfaceBuilder {
  public:
    void Build( const Deck&, const CornerPointGeometry&, MeshResult& ) const { notImplemented( "FaultSurfaceBuilder::Build" ); }
};

/// writes the cell properties of the Deck to the VSet according to ImportSettings::properties
class PropertyMapper {
  public:
    void Apply( const Deck&, const ImportSettings&, MeshResult& ) const { notImplemented( "PropertyMapper::Apply" ); }
};


// =====================================================================================================================
// 4. Facade
// =====================================================================================================================

/// read → validate → mesh → faults → properties → Model; replaces EclipseInterface + EclipseModel
class EclipseImporter {
  public:
    explicit EclipseImporter( ImportSettings settings ) : settings_( std::move( settings ) ) {}
    Deck       Read( const std::filesystem::path& grdecl_file ) const { notImplemented( "EclipseImporter::Read" ); }
    MeshResult BuildMesh( const Deck& ) const { notImplemented( "EclipseImporter::BuildMesh" ); }
    /// complete import; the property database comes from variables_file, cells (if given) receives the element ↔ cell map
    std::unique_ptr<Model<3U>> BuildModel( const std::filesystem::path& grdecl_file, const std::string& variables_file,
                                           CellMap* cells = nullptr ) const { notImplemented( "EclipseImporter::BuildModel" ); }
    const ImportSettings& Settings() const { return settings_; }
  private:
    ImportSettings settings_;
};

} // namespace csmp::eclipse

#endif // CSMP_ECLIPSE_IMPORT_H
