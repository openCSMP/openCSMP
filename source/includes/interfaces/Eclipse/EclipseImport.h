// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ECLIPSE_IMPORT_H
#define CSMP_ECLIPSE_IMPORT_H

/**
    @file EclipseImport.h

    Redesigned Eclipse (*.grdecl) import; see README_ECLIPSE_INTERFACE.md in this directory. Implemented in
    EclipseImport.cpp and EclipseCellConverter.cpp; EclipseImport_Test states what it delivers. Stage 2 of the redesign:
    the importer no longer uses CornerPointGrid / CellGenerator; the conversion of cells into elements was moved into
    CornerPointCellConverter (EclipseCellConverter.cpp) and gives the same mesh as the old path, node and element order
    included (EclipseImport_Test::TestSameMeshAsOldPath; NPD5: 88938 elements, 100498 nodes). The old path (EclipseModel → EclipseInterface)
    stays available until the new one has proven itself.

    Pipeline (each stage has one job and hands a value to the next):

        GrdeclTokenizer → GrdeclParser → Deck ─┬→ CornerPointGeometry → CornerPointCellConverter ─┐
                                               ├→ WellCompletionBuilder ─────────────────────────┤→ MeshResult
                                               ├→ FaultSurfaceBuilder ───────────────────────────┤
                                               └→ PropertyMapper ────────────────────────────────┘
                                                                   EclipseImporter (facade) → Model<3U> + ImportReport

    - The parser knows nothing about meshes; the Deck is plain data that can be validated on its own.
    - Grid dimensions live in one place (Deck::grid.dims); nothing depends on the order of keywords.
    - The corner-point cells become finite elements directly: one hexahedron per regular cell; only degenerate cells
      (collapsed pillar edges) are split into pyramids, prisms or tetrahedra. This is the CornerPointGrid /
      CellGenerator conversion of the old path, moved (stage 2).
    - Wells: the import only creates the well regions (line elements along the cell edges); the well models
      (Well, WellManager) are built on these regions elsewhere.
    - Errors are exceptions that reach the caller (no stage swallows them or returns 'true' regardless). Decks with
      non-standard connections (NNC, EDITNNC, EDITNNCR, NNCGEN, PINCH) are rejected: CSMP elements connect only through
      shared nodes. Fault throws (faces of neighbouring active cells that do not match) are accepted by default and
      counted; the elements across them share no nodes, so such faults are sealing.
    - Twisted cells (regular cells whose hexahedron has det J <= 0, typically very wide, extremely thin and slightly
      twisted) become 2 prisms; they are never dropped silently.
    - The model is complete for CSMP: box flags and TOPOTYPE of every node from the grid topology, Boundary objects,
      regions per well, fault, inactive cells and per value of SATNUM / ZONES / FACIES (or other integer keywords).
    - Element ↔ cell mapping (CellMap) is recorded by the stages that create elements, not reconstructed afterwards.
*/

#include "Exception.h"
#include "CSMP_global_enumerations.h"
#include "Point.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "Model.h"

#include <array>
#include <deque>
#include <compare>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace csmp::eclipse {

// =====================================================================================================================
// 1. Plain data
// =====================================================================================================================

/// (i,j,k) index of a corner-point cell, 0-based; total ordering over all three indices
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

/// a well as declared by WELSPECS
struct WellHead {
    std::string name;
    std::string group;
    uint32_t    i{0}, j{0};          ///< 0-based column of the well head
    double      reference_depth{0.}; ///< depth of the bottom-hole pressure reference (m)
    std::string phase;               ///< OIL, WATER, GAS or LIQ
};

/// one completed (perforated) cell of a well; a COMPDAT record over K1..K2 is expanded into one entry per cell.
/// Several COMPDAT records of the same well add up (the old reader kept only the first).
struct WellCompletion {
    std::string well;
    CellIndex   cell;
    bool        open{true};          ///< COMPDAT status OPEN (true) or SHUT (false)
};

/// geometry keywords of a corner-point grid as read from file (Eclipse units and conventions)
struct CornerPointData {
    GridDimensions      dims;          ///< SPECGRID or DIMENS
    std::vector<double> coord;         ///< COORD: 6 values per pillar (top x y z, bottom x y z), I fastest
    std::vector<double> zcorn;         ///< ZCORN: 8 depths per cell in Eclipse book-page order
    std::vector<int>    actnum;        ///< ACTNUM: one flag per cell; empty = all cells active
    std::optional<std::array<double,6>> mapaxes;  ///< MAPAXES, if given

    /// throws a csmp::Exception naming the offending keyword if any array length does not match dims
    void Validate() const;
    size_t ActiveCells() const;
};

/// everything read from a *.grdecl file and its INCLUDE files, before any element is created
struct Deck {
    CornerPointData                             grid;
    std::map<std::string, std::vector<double>>  cell_properties;    ///< PORO, PERMX, NTG, ROCKNUM, ... (one value per cell)
    std::vector<FaultFace>                      faults;             ///< FAULTS, expanded to single faces
    std::map<std::string, double>               fault_multipliers;  ///< MULTFLT
    std::vector<WellHead>                       wells;              ///< WELSPECS
    std::vector<WellCompletion>                 completions;        ///< COMPDAT, expanded to single cells
    std::map<std::string, std::vector<int>>     region_arrays;      ///< integer keywords for regions: SATNUM, FACIES, ZONES, FIPNUM, ...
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

/// splits a grdecl stream into tokens: removes '--' comments (also at line ends), keeps quoted strings, accepts
/// LF and CRLF line ends, reports '/' as Terminator and the source line of every token for error messages.
/// All state is in the object (the old reader kept strtok state in static variables across files).
class GrdeclTokenizer {
  public:
    GrdeclTokenizer( std::istream& in, std::string source_name ) : in_( in ), source_( std::move( source_name ) ) {}
    Token Next();
    const std::string& Source() const { return source_; }
    size_t Line() const { return line_; }   ///< number of the line read last
  private:
    void Split( const std::string& line );
    std::istream&     in_;
    std::string       source_;
    size_t            line_{0};
    std::deque<Token> pending_;   ///< tokens of the current line not yet returned
};

/// reads keywords into a Deck. Keyword handlers are registered in one table; a keyword without a handler is
/// skipped: data keywords up to their '/', and keywords known to carry no data (NOECHO, ECHO, ...) without
/// consuming anything. Every handler consumes its terminating '/'. INCLUDE files are resolved relative to the
/// including file. NNC, EDITNNC, EDITNNCR, NNCGEN and PINCH throw a csmp::Exception naming keyword, file and line
/// (non-standard connections cannot be represented). Two quirks of some exporters are tolerated (both in NPD5.grdecl):
/// '%' comment lines, and FAULTS records without their '/' (split into records of 8 items, with a warning). Unknown list
/// keywords (EQUALS, COPY, MULTIPLY, ...) are skipped up to their empty record and listed in Deck::skipped_keywords;
/// for those that change cell properties a warning says that they are not applied.
class GrdeclParser {
  public:
    Deck Parse( const std::filesystem::path& grdecl_file ) const;
    /// for tests: parses text; INCLUDE paths are resolved relative to base_dir
    Deck ParseString( const std::string& text, const std::filesystem::path& base_dir = {} ) const;
  private:
    void ParseStream( std::istream& in, const std::string& source, const std::filesystem::path& base_dir, Deck& deck ) const;
};


// =====================================================================================================================
// 3. Geometry and elements
// =====================================================================================================================

/// pillars and cell corner points of a validated CornerPointData, in CSMP coordinates
/// (x east, y up = −depth, z north, as CornerPointGrid::ConvertFromReservoirToCSMPcoordinateSystem). MAPAXES is read into
/// the Deck but not applied, as in the old path.
class CornerPointGeometry {
  public:
    explicit CornerPointGeometry( const CornerPointData& grid ) : grid_( grid ) {}
    const GridDimensions&  Dimensions() const { return grid_.dims; }
    const CornerPointData& Data() const { return grid_; }
    bool IsActive( const CellIndex& ) const;
    /// the 8 corners in Eclipse order: top NW, NE, SW, SE, then bottom NW, NE, SW, SE (corner 0 → 4 = NW pillar edge)
    std::array<Point<3U>,8> CellCorners( const CellIndex& ) const;
    /// volume of the trilinear hexahedron through the 8 corners (exact; 2 x 2 x 2 Gauss points)
    double CellVolume( const CellIndex& ) const;
  private:
    const CornerPointData& grid_;
};

/// bidirectional map between CSMP element numbers and corner-point cells: a degenerate cell may give several
/// elements, and a completed cell also owns its well line element. With the grid dimensions and the cell activity it
/// gives access to the cells as in Eclipse (replaces the unfinished GridIJK, which was removed). The import fills it
/// (ImportReport::cells); in a later CSMP run FromModel() rebuilds it from the element variable "cpg indices"
/// (ImportSettings::cpg_indices), which OutputToBinaryFile() saves with the model.
class CellMap {
  public:
    /// name of the element variable with the corner-point grid indices: ARRAY of 4 (Eclipse I, J, K, 1-based, and the
    /// global cell number, 1-based with I fastest; 0 0 0 0 for elements without a cell, i.e. fault faces). Declared in the
    /// variables file as:  cpg indices  CPG  NA  4  0  1e9  element
    static constexpr const char* variable_name{ "cpg indices" };

    void Add( size_t element, const CellIndex& cell );
    std::optional<CellIndex> CellOf( size_t element ) const;
    std::vector<size_t>      ElementsOf( const CellIndex& cell ) const;   ///< in increasing element number
    size_t                   Elements() const { return cell_of_.size(); }

    /// grid dimensions and activity per cell (linear index, I fastest)
    void SetGrid( const GridDimensions& dims, std::vector<uint8_t> activity );
    const GridDimensions& Dimensions() const { return dims_; }
    /// the cell was converted: ACTNUM after ImportSettings::inactive_cells (Include: all cells; Crop: the rectangle).
    /// A converted cell can still have no elements (fully collapsed, or all its elements had det J <= 0). In a map from
    /// FromModel(): the cell has elements.
    bool IsActive( const CellIndex& cell ) const;

    /**
    rebuilds the map from the element variable "cpg indices" of a model, e.g. one read from its binary files. NX and NY
    follow from the global cell numbers: exact if cells with elements lie in two rows in J of one layer (NX), and in two
    layers (NY); otherwise the largest I resp. J with elements. NZ is the deepest layer with elements. Throws if the
    variable is not defined or the indices contradict each other.
    */
    static CellMap FromModel( Model<3U>& model );

  private:
    std::map<size_t, CellIndex>      cell_of_;
    std::multimap<CellIndex, size_t> elements_of_;
    GridDimensions                   dims_;
    std::vector<uint8_t>             activity_;
};

/// elements in CSMP form plus the map back to the corner-point cells and the names of the regions created
struct MeshResult {
    VSet<3U>              vset;              ///< nodes, elements, element types, material ids, node box flags, properties
    ModelTopology         topology{ true };  ///< regions: all elements, wells, faults
    CellMap               cells;
    std::set<std::string> wells;             ///< names of the well regions created
    std::set<std::string> faults;            ///< names of the fault regions created
    std::set<std::string> regions;           ///< INACTIVE_CELLS and <KEYWORD>_<value> regions
    size_t twisted_cells{0}, split_twisted_cells{0}, removed_elements{0}, fault_throw_faces{0};   ///< from the conversion
    /// nodes of the 8 corners (Eclipse order, as CornerPointGeometry::CellCorners) of every cell the converter made
    /// elements for, or tried to (a cell whose elements all have det J <= 0 is listed too); for wells and fault faces
    std::map<CellIndex, std::array<size_t,8>> corner_nodes;
};

/// options of the import; they correspond to EclipseModelSettings::MeshSetup() and its *PropertySetup() functions
struct ImportSettings {
    std::string regions_file;                ///< '<prefix>-regions.txt' selecting regions: not used yet (the old path read it but did not apply it)
    /// inactive cells (ACTNUM = 0): Exclude (no elements; the outline may be stair-stepped), Include (elements with the
    /// fill properties below, region "INACTIVE_CELLS"), or Crop (only the largest rectangle in I, J of fully active columns)
    enum class InactiveCells { Exclude, Include, Crop } inactive_cells{ InactiveCells::Exclude };
    double inactive_porosity{ 0.01 };        ///< Include: porosity of inactive cells
    double inactive_permeability_mD{ 1.e-6 };///< Include: isotropic permeability of inactive cells (mD)
    std::vector<std::string> region_keywords;///< one region per value, named <KEYWORD>_<value>, e.g. SATNUM, ZONES, FACIES
    bool reject_fault_throws{ false };       ///< throw if faces of neighbouring active cells do not match (default: accept and count)
    bool well_regions{ true };               ///< one region of line elements per well with open completions
    bool fault_surfaces{ true };             ///< face elements and one region per fault
    bool create_boundaries{ false };         ///< Boundary objects TOP, BOTTOM, LEFT, RIGHT, FRONT, BACK, IRREGULAR from the node flags
    /// elements with det J <= 0 that cannot be repaired are left out and counted (true), or the import throws (false)
    bool remove_degenerate_elements{ true };
    /// write the element variable "cpg indices" (CellMap::variable_name): per element the Eclipse I, J, K and global
    /// cell number, saved with the model so that later CSMP runs can map elements to cells (CellMap::FromModel()). The
    /// variables file must declare it (BuildModel() throws otherwise, naming the line to add).
    bool cpg_indices{ false };

    /// how an Eclipse keyword becomes a CSMP variable, including the unit conversion to SI
    struct PropertyMapping {
        std::string   keyword;             ///< e.g. "PORO", "ROCKNUM", or "PERM" for PERMX/PERMY/PERMZ as one tensor
        std::string   csmp_name;           ///< e.g. "porosity", "tensor permeability", "rock type"
        VARIABLE_TYPE type{ SCALAR };
        PLACEMENT     place{ ELEMENT };
        std::string   unit;                ///< unit in the file, e.g. "mD", "D", "m2" (permeability)
        double        to_SI{ 1. };         ///< factor from file unit to SI; mD → m² uses CSMP's 1e-15 (exact: 9.869233e-16)
    };
    std::vector<PropertyMapping> properties;

    /// porosity (PORO → "porosity"), permeability (PERMX/Y/Z → "tensor permeability", mD → m² with 1e-15), rock type
    /// (ROCKNUM → "rock type"). Only these keywords are written to the VSet; a negative permeability in a cell that has
    /// elements throws (the old path made it positive silently).
    static ImportSettings Defaults();
};

/// turns the active cells into finite elements: a regular cell becomes one hexahedron; a cell with collapsed pillar
/// edges (4-bit classification) becomes pyramids, prisms or tetrahedra; a hexahedron whose top or bottom neighbour face
/// is not a full quadrilateral is split so that the mesh stays conforming. Moved from
/// CornerPointGrid::ConstructFiniteElementsFromColumns() and CellGenerator (EclipseCellConverter.cpp); element numbers start at 0 and every
/// element gets a material id. Elements are recorded under the cell's layer index (not its position in the column).
/// A regular cell whose hexahedron has det J <= 0 (twisted) becomes 2 prisms along the diagonal that keeps the faces
/// above and below conforming and gives two valid prisms; only if there is none is it left out and reported.
/// Node flags from the topology: box flags (TOP / BOTTOM for the top of the uppermost and bottom of the lowest cell of a
/// column, LEFT / RIGHT / FRONT / BACK for side faces in the first or last row of active columns, IRREGULAR for the other
/// outside faces, most specific flag at edges and corners, NOT inside) and TOPOTYPE (EXTERIOR_SURFACE / _LINE / _POINT by
/// the number of face orientations at a node, MESH_VERTEX inside).
/// Fills result.vset, the region of all elements in result.topology, result.cells and result.corner_nodes.
class CornerPointCellConverter {
  public:
    void Convert( const CornerPointGeometry&, const ImportSettings&, MeshResult& result ) const;
};

/// well regions: for every open completion one ISOPARAMETRIC_LINEAR_BAR along the vertical edge on the cell's NW pillar
/// (corners 0 → 4), reusing the cell's nodes; one region per well, named as in WELSPECS; a well without open completions
/// gets no region. Each line element is recorded in result.cells. (Old path: EclipseInterface::AddWell() →
/// CornerPointGrid::ConstructLineElement().) The well models (Well, WellManager) are built on these regions elsewhere.
class WellCompletionBuilder {
  public:
    void Build( const Deck&, const CornerPointGeometry&, MeshResult& result ) const;
};

/// face elements on the fault planes of the Deck, collected into one region per fault name (new: the old path read
/// FAULTS but never used them). A face uses the nodes of the cell named in FAULTS, or of its neighbour across the face if
/// that cell has no elements: ISOPARAMETRIC_LINEAR_QUADRILATERAL, or ISOPARAMETRIC_LINEAR_TRIANGLE where a pillar edge
/// is collapsed. A face named twice (e.g. X+ of one cell and X- of the next) gives one element.
class FaultSurfaceBuilder {
  public:
    void Build( const Deck&, const CornerPointGeometry&, MeshResult& result ) const;
};

/// writes the cell properties of the Deck to the VSet according to ImportSettings::properties, through result.cells.
/// Elements without a cell (fault faces) get 0; well line elements get the values of their cell. With
/// InactiveCells::Include, inactive cells get the fill porosity (PORO) and permeability (PERM). Values are converted
/// with to_SI and not clamped (the old path clamped them to the database range without saying where).
class PropertyMapper {
  public:
    void Apply( const Deck&, const ImportSettings&, MeshResult& result ) const;
};


// =====================================================================================================================
// 4. Facade
// =====================================================================================================================

/// what BuildModel() reports besides the model (replaces EclipseModel::GetWells(), GetFaults(), EclipseCoordinates())
struct ImportReport {
    CellMap               cells;                        ///< element ↔ corner-point cell
    std::set<std::string> wells;                        ///< well regions
    std::set<std::string> faults;                       ///< fault regions
    size_t                removed_degenerate_elements{0};
    size_t                twisted_cells{0};             ///< regular cells whose hexahedron had det J <= 0
    size_t                split_twisted_cells{0};       ///< ... replaced by 2 prisms
    size_t                fault_throw_faces{0};         ///< lateral faces between active cells that do not match
    std::set<std::string> regions;                      ///< INACTIVE_CELLS and <KEYWORD>_<value> regions
};

/// read → validate → convert cells → wells → faults → properties → Model; replaces EclipseModel + EclipseInterface
class EclipseImporter {
  public:
    explicit EclipseImporter( ImportSettings settings ) : settings_( std::move( settings ) ) {}
    /// parses and validates
    Deck       Read( const std::filesystem::path& grdecl_file ) const;
    /// elements, wells, faults, properties and regions; the Deck must be valid
    MeshResult BuildMesh( const Deck& ) const;
    /// complete import. The property database comes from variables_file. The model has the region "Model" with all
    /// elements, one region per well and fault, INACTIVE_CELLS (Include), one region per value of the region keywords, and
    /// Boundary objects if settings.create_boundaries; OutputToBinaryFile() then gives a complete CSMP binary file set.
    /// Throws if a property written to the mesh is not defined in the variables file (instead of asking on the console).
    std::unique_ptr<Model<3U>> BuildModel( const std::filesystem::path& grdecl_file, const std::string& variables_file,
                                           ImportReport* report = nullptr ) const;
    const ImportSettings& Settings() const { return settings_; }
  private:
    ImportSettings settings_;
};

} // namespace csmp::eclipse

#endif // CSMP_ECLIPSE_IMPORT_H
