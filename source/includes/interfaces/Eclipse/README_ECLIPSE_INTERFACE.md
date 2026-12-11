# Eclipse Interface

The Eclipse interface reads a corner-point grid in the Eclipse `*.grdecl` format and builds a CSMP `Model<3U>` from
it: one finite element per cell (more only for degenerate cells), the cell properties (porosity, permeability, rock
type, …) and the well regions.

There are two parts:

| Part | Files | Status |
|---|---|---|
| **Existing path** | `EclipseModel`, `EclipseInterface`, `EclipseTextFileInterface`, `CellGenerator`, `regular_grids/CornerPointGrid` | **Works** (December 2026, after the fixes listed below), including twisted cells, node flags, Boundary objects, inactive-cell options and regions from keywords. Tested by `EclipseInterface_Test`. |
| **Redesign** | `EclipseImport.h`, `EclipseImport.cpp`, `EclipseCellConverter.cpp` (namespace `csmp::eclipse`) | **Stage 2 implemented** (December 2026): new parser, geometry, cell map, wells, properties, regions and fault surfaces; the cell conversion was moved out of `CornerPointGrid` / `CellGenerator` into `CornerPointCellConverter`, so the importer no longer uses the old classes. Builds the same mesh as the existing path, node and element order included (NPD5 too). Tested by `EclipseImport_Test`. |

The redesign replaces the existing path once it has proven itself and the conversion code has moved into it
(see [Order of work](#order-of-work)).

Contents: [Using the new importer](#using-the-new-importer) · [Using the existing interface](#using-the-existing-interface) ·
[How the existing path works](#how-the-existing-path-works) · [Defects](#defects) ·
[Redesign](#redesign) · [Old → new](#old--new) · [Tests](#tests) · [Order of work](#order-of-work)

---

## Using the new importer

```cpp
#include "EclipseImport.h"

csmp::eclipse::ImportSettings settings( csmp::eclipse::ImportSettings::Defaults() );   // PORO, PERM (mD → m², 1e-15), ROCKNUM
settings.inactive_cells    = csmp::eclipse::ImportSettings::InactiveCells::Exclude;      // or Include, Crop
settings.region_keywords   = { "SATNUM", "ZONES", "FACIES" };
settings.create_boundaries = true;

csmp::eclipse::ImportReport report;
std::unique_ptr<csmp::Model<3U>> model =
    csmp::eclipse::EclipseImporter( settings ).BuildModel( "NPD5.grdecl", "NPD5-variables.txt", &report );

auto cell = report.cells.CellOf( element_index );   // (i,j,k) of an element, 0-based
```

**Cell indices (cpg indices).** `report.cells` (`CellMap`) maps elements to corner-point cells and back
(`CellOf`, `ElementsOf`), and knows the grid dimensions (`Dimensions()`) and which cells were converted (`IsActive()`).
To keep the map for later CSMP runs, set `settings.cpg_indices = true`: the import then writes the element variable
`cpg indices`, an ARRAY of 4 with the Eclipse I, J, K and the global cell number (all 1-based, I fastest; `0 0 0 0` for
fault face elements, which have no cell). It is saved with the model, and a later run rebuilds the map:

```cpp
csmp::Model<3U> model( "NPD5" );                                         // read from the binary files
csmp::eclipse::CellMap cells = csmp::eclipse::CellMap::FromModel( model );
std::vector<size_t> elements = cells.ElementsOf( { 9, 19, 2 } );          // Eclipse cell (10, 20, 3)
```

The variables file must declare it (otherwise `BuildModel()` throws and names the line to add):

```
cpg indices	CPG	NA	4	0	1e9	element
```

`FromModel()` recovers NX and NY from the global cell numbers (exact as soon as two rows of one layer and two layers
have elements) and takes NZ as the deepest layer with elements. `CellMap` replaces the unfinished `GridIJK.h` (removed).

Examples: `EclipseMeshInterface_Example` (menu 3.2) prompts for the inactive-cell mode and prints the import report,
regions, wells, faults, boundaries and the cell of an element; `Interfaces_Example` (menu 3.1, option 7, and option 10
"build all") writes NPD5 to `csmp_native_format_models`. Both read `CSMP_Eclipse_example-variables.txt`. With NPD5 the
cell elements are those of the existing path (table below) plus the fault face elements:

| Mode | Elements | of which fault faces | Fault regions |
|---|---|---|---|
| Exclude | 90,115 | 1,177 | FAULT3, FAULT5, FAULT6, FAULT9, FAULT10 |
| Include | 109,395 (19,280 in `INACTIVE_CELLS`) | 1,177 | the same 5 |
| Crop (I = 1..78, J = 14..66) | 46,436 | 913 | 4 (FAULT5 lies outside) |

The variables file must define every property the import writes (`porosity`, `tensor permeability`, and `rock type`
if the deck has ROCKNUM); otherwise `BuildModel()` throws instead of asking on the console. The model has the regions
`Model`, `ALL_CELLS`, one per well with open completions, one per fault (face elements), `INACTIVE_CELLS` (Include)
and `<KEYWORD>_<value>`.

Differences from the existing path:

- Fault surfaces: one region of quadrilateral (triangular where collapsed) face elements per fault in FAULTS.
  `settings.fault_surfaces = false` gives exactly the existing path's mesh.
- Wells are created in WELSPECS order with all their COMPDAT records; SHUT completions get no line element.
- Permeabilities are converted, not clamped: the existing path clamps them to the range of its property setup
  (21225 values in NPD5) without saying where.
- The parser tolerates two quirks of some exporters (both in NPD5): `%` comment lines, and FAULTS records without
  their `/` (split into records of 8 items, with a warning).
- EQUALS, COPY, ADD, MULTIPLY, MINVALUE, MAXVALUE and OPERATE are skipped with a warning: their property changes are
  not applied.
- Not used yet: `ImportSettings::regions_file` (the existing path reads it but does not apply it either); MAPAXES is
  read but not applied (as in the existing path).

---

## Using the existing interface

```cpp
#include "EclipseModel.h"

EclipseModelSettings settings( "NPD5" );               // reads NPD5.grdecl
settings.MeshSetup( "NPD5",                            // optional NPD5-regions.txt
                    true,                              // exclude inactive cells (false = include them, see below)
                    false,                             // tetrahedral mesh: not implemented, keep false
                    true );                            // Boundary objects TOP, BOTTOM, LEFT, ..., IRREGULAR
settings.PoroPropertySetup( "porosity", SCALAR, ELEMENT );
settings.PermPropertySetup( "tensor permeability", TENSOR, ELEMENT, "mD" );   // mD → m² with 1e-15
settings.RockNumPropertySetup( "rock type", SCALAR, ELEMENT );

// optional
settings.InactiveCellsSetup( ECLIPSE_INACTIVE_CELLS::CROP );                // or INCLUDE, porosity, permeability (mD)
settings.RegionKeywordsSetup( { "SATNUM", "ZONES", "FACIES" } );            // regions SATNUM_1, SATNUM_2, ..., FACIES_3, ...
settings.FaultThrowSetup( false );                                         // true: throw on non-matching faces

EclipseModel model( settings, "NPD5", "my-variables.txt" );   // the property names must be in the variables file;
                                                              // errors are thrown (they used to be printed and swallowed)
std::vector<std::string> wells;  model.GetWells( wells );     // names of the well regions
Region<3U>& domain = model.Region( "Model" );                 // all elements
const CornerPointConversionReport& r = model.ConversionReport();   // twisted cells, removed elements, fault throw faces
model.OutputToBinaryFile( "NPD5" );                           // complete CSMP binary file set
```

Only the properties that were set up are written to the model; other keywords in the deck are ignored.

### Options

| Option | Effect |
|---|---|
| Inactive cells `EXCLUDE` (default) | No elements for ACTNUM = 0. The outline follows the active cells and may be stair-stepped. |
| Inactive cells `INCLUDE` | Inactive cells get elements with fill porosity and permeability (default 0.01 and 1e-6 mD) and form the region `INACTIVE_CELLS`. The model has the outline of the grid, e.g. a box with planar sides. |
| Inactive cells `CROP` | Only the largest rectangle (in I and J) of columns whose cells are all active. The sides are planar; wells outside it are dropped. |
| Region keywords | One region per value of each integer keyword (SATNUM, ZONES, FACIES, PVTNUM, ROCKNUM, EQLNUM, FIPNUM), named `<KEYWORD>_<value>`, volume elements only. Keywords missing in the deck are reported and skipped. |
| Fault throws | Lateral faces of neighbouring active cells that do not match are accepted and counted (NPD5: 1173). The elements on either side share no nodes there, so **these faults are sealing**. `FaultThrowSetup( true )` throws instead. |
| Create boundaries | Boundary objects from the node flags; edge boundaries only if all six sides exist. The faces at fault throws have no neighbouring element, so they form the boundary `INTERNAL`, or belong to `IRREGULAR` where they meet the outside. |

The existing path with NPD5 (these were the results of `EclipseMeshInterface_Example` before it moved to the new
importer; `EclipseImport_Test` checks that the new importer gives the same cell elements):

| Mode | Elements | Nodes | Fault throw faces | Elements left out |
|---|---|---|---|---|
| Exclude | 88,938 | 100,498 | 1,173 | 2 tetrahedra |
| Include | 108,218 (19,280 in `INACTIVE_CELLS`) | 123,708 | 2,963 | 2 tetrahedra |
| Crop (I = 1..78, J = 14..66) | 45,523 | 52,058 | 803 | 0 |

Decks with **non-standard connections** (`NNC`, `EDITNNC`, `EDITNNCR`, `NNCGEN`, `PINCH`) are rejected with an exception
naming the keyword: CSMP elements connect only through shared nodes.

`read_and_configure_ECLIPSE_model()` (in the application repository) continues from here:
- it removes elements with det J ≤ 0;
- it turns rock types into regions;
- it reads the `*-configuration.txt` file with `InputDataManager`;
- it adjusts the TOP and BOTTOM boundary values for topography;
- it writes the CSMP binary.

The well models (`Well`, `WellManager`, also in the application repository) are built on the well regions.

No example uses the existing path any more; `EclipseInterface_Test` keeps it tested until it is removed.

---

## How the existing path works

### Classes

```mermaid
classDiagram
    direction LR
    class Model~3U~
    class EclipseModel {
      -EclipseInterface mesh_interface
      -EclipseModelSettings settings
      +GetRegions() GetFaults() GetWells()
      +EclipseCoordinates(Element) ijk
      -Initialize()
    }
    class EclipseModelSettings {
      +MeshSetup(regions, exclude_inactive, tetra, create_boundaries)
      +PoroPropertySetup() PermPropertySetup() RockNumPropertySetup() ...
    }
    class EclipseInterface {
      -keyword_, NX_ NY_ NZ_, zcorn_
      -poro_ perm_ ntg_ ... (13 property arrays)
      -faults_data_, well_data_, well_face_path_
      -CornerPointGrid grid_
      -ModelTopology* model_topology_
      +ReadFile(vset, topology, name, exclude_inactive, tetra) bool
      -ReadBlock() Read_COORD() Read_ZCORN() ...
      -AddWell()
      -WritePropertiesToVSet()
    }
    class EclipseTextFileInterface~S~ {
      +ReadFile(ifs, owner, comment_fn, block_fn)
    }
    class CornerPointGrid {
      -pillars_, columns_
      -multimap~ijk,size_t~ elementMap
      -CellGenerator* generator_
      +CreateModel(...)
      +ConstructLineElement(i, j, k)
      +WritePropertyToVSet(...)
    }
    class CellGenerator {
      +plist, fem_types, elementID
      +ConstructHexahedron() Pyramid() Prism() Tetrahedron()
      +ConstructLine() EmitLine()
    }
    class Pillar
    class VSet~3U~
    class ModelTopology

    Model~3U~ <|-- EclipseModel : is-a
    EclipseModel *-- EclipseInterface : owns
    EclipseModel *-- EclipseModelSettings
    EclipseInterface ..> EclipseTextFileInterface~S~ : creates per file
    EclipseTextFileInterface~S~ ..> EclipseInterface : calls back ReadBlock()
    EclipseInterface *-- CornerPointGrid : owns
    CornerPointGrid *-- Pillar
    CornerPointGrid --> CellGenerator : new, never deleted
    CellGenerator --> CornerPointGrid : refers back
    EclipseInterface ..> VSet~3U~ : writes properties
    EclipseInterface ..> ModelTopology : adds regions
    CornerPointGrid ..> VSet~3U~ : writes nodes, elements
```

### Sequence

```mermaid
sequenceDiagram
    participant C as caller
    participant M as EclipseModel
    participant I as EclipseInterface
    participant R as EclipseTextFileInterface
    participant G as CornerPointGrid
    participant CG as CellGenerator
    C->>M: EclipseModel(settings, name, variables)
    M->>M: Model(variables): property database
    M->>I: ReadFile(vset, topology, name, ...)
    I->>R: ReadFile(ifs, this, ...)
    loop every keyword
        R->>I: ReadBlock(keyword)
        Note over I: SPECGRID, COORD, ZCORN, ACTNUM,<br/>PORO, PERMX, FAULTS, WELSPECS, COMPDAT ...
    end
    I->>G: CreateModel(vset, topology, zcorn, ...)
    G->>G: ConstructPillarsAndColumns(zcorn)
    G->>G: classify cells (collapsed pillar edges, 4 bits)
    G->>CG: ConstructHexahedron / Pyramid / Prism / Tetrahedron per cell
    G->>G: elementMap (i,j,k) → element
    G-->>I: vset: nodes, elements, material ids, box flags
    I->>I: region ALL_CELLS
    I->>G: AddWell(): ConstructLineElement(i,j,k) per completed cell
    I->>I: one region per well
    I->>G: WritePropertiesToVSet(): through elementMap
    M->>M: Model::Initialize(topology, vset): region "Model"
    M-->>C: model (exceptions are caught and printed)
```

### What the steps do

- **Cells become elements directly; there is no meshing step.** Each cell is classified by which of its four pillar
  edges have zero length (4 bits):
  - `0000` becomes one hexahedron;
  - the other 15 codes become pyramids, prisms or tetrahedra;
  - a hexahedron is split only if the face it shares with the cell above or below is not a full quadrilateral, so that
    the mesh stays conforming.
- **Twisted cells:** a regular cell whose hexahedron has det J ≤ 0 at an integration point intersects itself. This happens
  with very wide, extremely thin cells that are slightly twisted, so that their plan view is not convex. Such a cell is
  replaced by **2 prisms**: top and bottom are split along the same diagonal and the side faces stay quadrilaterals. The
  diagonal must match the face shared with the cell above and with a degenerate cell beneath, and must give two valid
  prisms. A regular cell beneath adapts to the split face (5 pyramids and 2 tetrahedra around its centroid). Before,
  twisted cells were dropped without replacement, leaving holes.
- **Node flags** come from the topology of the grid, not from coordinates. A cell face is outside if no cell with
  elements touches it: top and bottom if the neighbouring cell in the column does not share all four corners, sides if no
  cell of the neighbouring column overlaps the face on the two shared pillars (so faces across a fault throw count as
  inside).
  - TOP for the top of the uppermost cell of a column (this follows topography), BOTTOM for the bottom of the lowest;
  - LEFT, RIGHT, FRONT, BACK for side faces in the first or last row of active columns in I or J (the side is chosen
    from the orientation of the grid);
  - IRREGULAR for all other outside faces: stair steps of the outline, walls of cavities;
  - edges and corners get the most specific flag; nodes inside get NOT.
  - TOPOTYPE: EXTERIOR_SURFACE, EXTERIOR_LINE or EXTERIOR_POINT by the number of face orientations at a node,
    MESH_VERTEX inside.
- **Coordinates:** CSMP x = east, y = −depth, z = north (`ConvertFromReservoirToCSMPcoordinateSystem`).
- **Wells:** COMPDAT records (well, I, J, K1, K2) give a cell path per well. For each completed cell, `AddWell()` adds
  one `ISOPARAMETRIC_LINEAR_BAR` along the vertical cell edge on the NW pillar (cell corners 0 → 4). The line elements
  of a well form one region, named as in WELSPECS. Only these regions are created here; the well models are built on
  them elsewhere.
- **Properties** are written per element through `CornerPointGrid::elementMap`.
- **Faults** are read, but no fault regions are created.
- **Regions** besides `ALL_CELLS`, `Model` and the wells: `INACTIVE_CELLS` and `<KEYWORD>_<value>`, see Options.

---

## Defects

### Fixed in December 2026

| Defect | Where | Effect before the fix |
|---|---|---|
| `Read_COORD()` did not consume the terminating `/` | `EclipseInterface.cpp` | The `/` was read as an unknown keyword and everything up to the next `/` was skipped, i.e. all of ZCORN. Crash in `ConstructPillarsAndColumns()`. |
| `popToken()` kept its `strtok` state in a `static` variable | `EclipseInterface.cpp` | The second Eclipse file read in a program got wrong pillar coordinates (NPD5: 88927 elements and 12 broken cells instead of 88938 and 0). |
| `CellGenerator::elementID` started at `UINT_MAX` | `CellGenerator.h` | Every element id in `elementMap` was off by 2³²−1. Crash in `WritePropertyToVSet()`. |
| No element material ids in the `VSet` | `CornerPointGrid.cpp`, `EclipseInterface::AddWell()` | `MeshManager` reads them through `VSet::Pmtrl()` (`.at()`), which threw `out_of_range`. Because `EclipseModel` swallows exceptions, the visible error was "region does not exist: Model". |
| Elements recorded under their position in the column instead of their layer | `ConstructFiniteElementsFromColumns()`, `ConstructLineElement()` | With an inactive or pinched-out cell above, an element got the properties of the wrong layer and well completions went to the wrong cell. |
| `ijk::operator<` compared `j` twice and never `k` | `CornerPointGrid.h` | All cells of a column were equivalent keys in `elementMap`. |
| Twisted cells dropped | `ConstructEclipseCell0000()` | Holes in the mesh; now 2 prisms (see above). |
| Every node that was not a pillar end point flagged IRREGULAR, interior nodes included; TOP/BOTTOM matched against the COORD pillar ends (within 2 cm), not the top of the active cells; no TOPOTYPE | `ConstructFiniteElementsFromColumns()` | Wrong boundary flags, especially on stair-stepped sides. Now from topology. |
| Keywords in the deck without a property setup written as `'unspecified'` | `WritePropertiesToVSet()` | `Model::Initialize` asked on the console whether to add the property and, without input, asked forever. |
| Negative permeability made positive silently | `WritePropertiesToVSet()` | Now an exception naming the cell, if the cell has elements. |
| `EclipseModel` caught and printed all exceptions | `EclipseModel.cpp` | Half-built models carried on. Now rethrown. |
| `create_boundaries` and `exclude_inactive_cells = false` had no effect | `EclipseModelSettings`, `CreateModel()` | Now Boundary objects and INCLUDE. |
| NNC, EDITNNC, PINCH skipped silently | `ReadBlock()` | Now an exception. |
| `EstablishBoxBoundariesFromNodeFlags` classified faces of line elements and required all six sides | `BoundaryInterface.cpp` (generic) | Errors for every model with wells; "Boundary does not exist!" for irregular outlines. Now only equidimensional elements; edge boundaries only with six sides. |

Earlier, `doc/Doxyfile` also had machine-specific paths and ten headers had unclosed comments; both are fixed.

### Still open in the existing path

| Defect | Where | Effect |
|---|---|---|
| `EclipseCoordinates()` dereferences an unchecked `find()` on `elmt_to_ijk_`, which is never filled | `EclipseModel.h` | Crash or garbage; the working map is `CornerPointGrid::elementMap`. |
| A second COMPDAT record for the same well is dropped (`map::emplace`) | `addWellPath()` | Wells with several records lose completions. |
| The COMPDAT OPEN/SHUT status is not read | `readEclipseWellCompletionsData()` | SHUT completions get line elements too. |
| COMPDATEF and COMPDATEN are read with the plain COMPDAT reader | `EclipseInterface.cpp` | The explicit face and node paths are ignored. |
| `Initialize()` registers properties from a set that is never filled | `EclipseModel.cpp:75` | Properties must already be in the variables file. |
| `ReadFile()` ignores the reader's result; the reader closes the caller's stream | `EclipseInterface.cpp`, `EclipseTextFileInterface.h` | Read errors do not reach the caller. |
| `text_line_` allocated with `new[]`, freed with `delete` | `EclipseTextFileInterface.h` | Undefined behaviour. |
| `CellGenerator` allocated with `new` and never deleted; copies share the pointer | `CornerPointGrid.cpp` | Memory leak. |
| The permeability unit of `PermPropertySetup()` is not used | `EclipseInterface.cpp` | Always mD → m² with CSMP's 1e-15 (exact 9.869233e-16), which is the intended convention. |
| `CreateModel()` ignores its `regions`, `faults`, `wells` and `tetra_mesh` parameters | `CornerPointGrid.cpp` | No fault regions, no tetrahedral option (wells, inactive cells and regions are handled by `EclipseInterface`). |
| Invalid pyramids and tetrahedra of degenerate cells are still left out | `CornerPointGrid.cpp` | NPD5: 2 tetrahedra, i.e. two small holes. Reported in `ConversionReport().removed_elements`. |

---

## Redesign

Declared in `EclipseImport.h`, implemented in `EclipseImport.cpp` and `EclipseCellConverter.cpp` (the converter). Each
stage has one job and passes plain values on.
Only the facade knows the order of the stages.

**Stage 1 (done):** the converter filled a `CornerPointGrid` and called `CreateModel()`; `WellCompletionBuilder` called
`CornerPointGrid::ConstructLineElement()`.

**Stage 2 (now):** `CornerPointCellConverter` (`EclipseCellConverter.cpp`) holds the moved code: pillars and columns
(read straight from COORD and ZCORN in book-page order, no per-cell reordering), the cell classification, the 16 cell
types, the twisted-cell split, the fault-throw count and the node flags. The 16 `ConstructEclipseCellXXXX()` functions
became tables of pieces (hexahedron, pyramid, tetrahedron, prism) emitted by one function. The converter also records
the corner nodes of every cell (`MeshResult::corner_nodes`): `WellCompletionBuilder` takes the line element from them,
and `FaultSurfaceBuilder` takes the face nodes from them instead of matching coordinates. Elements added after the
conversion (wells, fault faces) are appended to the `VSet` directly. The old classes stay until step 7, because
`TestSameMeshAsOldPath` compares with them.

### Classes

```mermaid
classDiagram
    direction LR
    class GrdeclTokenizer {
      +Next() Token
    }
    class GrdeclParser {
      +Parse(path) Deck
      +ParseString(text) Deck
    }
    class Deck {
      +CornerPointData grid
      +map cell_properties
      +vector~FaultFace~ faults
      +vector~WellHead~ wells
      +vector~WellCompletion~ completions
      +skipped_keywords, included_files
    }
    class CornerPointData {
      +GridDimensions dims
      +coord, zcorn, actnum, mapaxes
      +Validate()
    }
    class CornerPointGeometry {
      +IsActive(CellIndex)
      +CellCorners(CellIndex)
      +CellVolume(CellIndex)
    }
    class CornerPointCellConverter {
      +Convert(geometry, settings, result)
    }
    class WellCompletionBuilder {
      +Build(deck, geometry, result)
    }
    class FaultSurfaceBuilder {
      +Build(deck, geometry, result)
    }
    class PropertyMapper {
      +Apply(deck, settings, result)
    }
    class MeshResult {
      +VSet vset
      +ModelTopology topology
      +CellMap cells
      +set wells, faults
    }
    class CellMap {
      +CellOf(element) CellIndex
      +ElementsOf(CellIndex)
    }
    class ImportSettings {
      +regions_file, inactive_cells
      +region_keywords, reject_fault_throws
      +well_regions, fault_surfaces
      +create_boundaries, remove_degenerate_elements
      +vector~PropertyMapping~ properties
      +Defaults()
    }
    class EclipseImporter {
      +Read(path) Deck
      +BuildMesh(deck) MeshResult
      +BuildModel(path, variables, report) Model
    }
    class ImportReport {
      +CellMap cells
      +set wells, faults
      +removed_degenerate_elements
      +twisted_cells, fault_throw_faces
    }
    class Model~3U~

    GrdeclParser ..> GrdeclTokenizer : tokens
    GrdeclParser ..> Deck : fills
    Deck *-- CornerPointData
    CornerPointGeometry ..> CornerPointData : validated grid
    CornerPointCellConverter ..> CornerPointGeometry : cells
    WellCompletionBuilder ..> Deck : completions
    FaultSurfaceBuilder ..> Deck : faults
    PropertyMapper ..> Deck : cell_properties
    CornerPointCellConverter ..> MeshResult : elements + CellMap
    WellCompletionBuilder ..> MeshResult : well regions
    FaultSurfaceBuilder ..> MeshResult : fault regions
    PropertyMapper ..> MeshResult : values
    MeshResult *-- CellMap
    EclipseImporter *-- ImportSettings
    EclipseImporter ..> Model~3U~ : creates, Initialize(topology, vset)
    EclipseImporter ..> ImportReport : fills
```

### Sequence

```mermaid
sequenceDiagram
    participant C as caller
    participant E as EclipseImporter
    participant P as GrdeclParser
    participant G as CornerPointGeometry
    participant CC as CellConverter
    participant W as WellCompletionBuilder
    participant F as FaultSurfaceBuilder
    participant PM as PropertyMapper
    participant M as Model
    C->>E: BuildModel(grdecl, variables, &report)
    E->>P: Parse(grdecl)
    loop every token
        P->>P: handler table, INCLUDE recurses, every handler consumes its '/'
    end
    P-->>E: Deck
    E->>E: deck.grid.Validate()
    Note right of E: wrong array length: exception naming the keyword
    E->>G: CornerPointGeometry(deck.grid)
    E->>CC: Convert(geometry, settings, result)
    Note right of CC: hexahedron per regular cell,<br/>split degenerate cells, CellMap, material ids
    E->>W: Build(deck, geometry, result)
    Note right of W: line element per open completion<br/>on the NW pillar edge, region per well
    E->>F: Build(deck, geometry, result)
    E->>PM: Apply(deck, settings, result)
    E->>M: Model(variables); Initialize(topology, vset)
    E->>M: remove det J <= 0 elements; TOP / BOTTOM boundaries (optional)
    E-->>C: Model with region "Model", ImportReport
```

### Rules

- The parser knows nothing about meshes. Grid dimensions live in one place, `Deck::grid.dims`, so the order of
  keywords does not matter.
- Errors are exceptions that reach the caller and name the keyword and line.
- The tokenizer keeps all its state in the object; there are no `static` variables. It accepts LF and CRLF line ends.
- The stages that create elements record them in `CellMap`.
- Unit conversion is data: `PropertyMapping` holds the keyword, CSMP name, type, placement, unit and the factor to SI.
- No raw owning pointers.

---

## Old → new

| Existing | Redesign | Note |
|---|---|---|
| `EclipseTextFileInterface<S>`, `popToken()` | `GrdeclTokenizer` | rewritten; no callback, no static state |
| `EclipseInterface::Read*()` | `GrdeclParser` handler table | one table registers and dispatches |
| 13 property arrays, `multflt_` | `Deck::cell_properties`, `fault_multipliers` | maps keyed by keyword |
| `EclipseWell`, `EclipseWellCompletion`, `well_face_path_` | `WellHead`, `WellCompletion` | all COMPDAT records, OPEN/SHUT kept |
| `EclipseFault` | `FaultFace` | FAULTS records expanded to single faces |
| `CornerPointGrid` pillars and columns | `CornerPointGeometry`, `CornerPointCellConverter` | corners and volumes in the geometry; pillars and columns moved into the converter (stage 2) |
| `CornerPointGrid::ConstructFiniteElementsFromColumns()` + `CellGenerator` | `CornerPointCellConverter` | moved (stage 2); the 16 cell constructors are piece tables |
| `EclipseInterface::AddWell()`, `ConstructLineElement()` | `WellCompletionBuilder` | same line elements, from `MeshResult::corner_nodes`; regions in WELSPECS order |
| — (FAULTS read, never used) | `FaultSurfaceBuilder` | new |
| `WritePropertiesToVSet()` | `PropertyMapper` | units from `PropertyMapping` |
| `ijk`, `elementMap`, `elmt_to_ijk_` | `CellIndex`, `CellMap` | three-way comparison over i, j, k |
| `EclipseModel`, `EclipseModelSettings` | `EclipseImporter`, `ImportSettings`, `ImportReport` | returns a plain `Model<3U>` |
| `PolygonCell`, `PolygonGrid`, `MeshingTools`, `CornerPointCell`, `GridIJK` | removed (December 2026) | about 8,200 lines that no code used: the 2015 polygon mesher and an unfinished index map. The old path used only the enum `CORNER_POINT_CELL_FACE_INDEX` from `CornerPointCell.h`; it moved to `EclipseInterface.h` |

---

## Tests

Both tests are in the `interfaces` suite (`openCSMP-tests --suite interfaces`).

| Test | Input | Checks | Status |
|---|---|---|---|
| `EclipseInterface_Test` (existing path) | `tests/dataset/EclipseInterface_Test.grdecl`: 3 × 2 × 2 cells, one inactive, well `W1`, SATNUM, FACIES | region `Model`, 11 hexahedra, total volume, no det J ≤ 0, porosity per layer, permeability, well region `W1` with 2 line elements on the NW pillar edge | passes |
| | variants written at run time | inactive cell above an active one (layer, well); SATNUM/FACIES regions; node flags and TOPOTYPE; Boundary objects; binary file set read back with the same elements, regions, boundaries and flags; INCLUDE and CROP; NNC and PINCH rejected; negative permeability (active: error, inactive: ignored); a 1 m thick dart-shaped cell → 2 prisms, volume 600,000 m³ exact | passes |
| | `examples/data/Eclipse/NPD5.grdecl`, copied at run time | **88938 elements, 100498 nodes**; all volume elements, det J > 0, porosity in (0,1], permeability > 0; 1173 fault throw faces, no twisted cells | passes |
| `EclipseImport_Test` (redesign) | `tests/dataset/EclipseImport_Test.grdecl` (+ `_PORO.inc`): the same grid with fault `F1`, wells `W1` (two COMPDAT records) and `W2` (SHUT), INCLUDE, NOECHO, MAPUNITS, comments at line ends | parsing, NNC rejection, validation, geometry, elements and cell map, well and fault regions, model and properties; cpg indices: off by default, values per element (0 for fault faces), grid dimensions and activity (Exclude, Include), binary file set read back and `CellMap::FromModel()` giving the same map, error if the variables file does not declare the variable | passes |
| | `EclipseInterface_Test.grdecl` (inactive cells excluded, included, cropped) and NPD5, built with both paths | same nodes (coordinates, box and TOPOTYPE flags), elements (types, nodes), regions, Boundary objects, porosity and permeability (not for NPD5, see clamping above), conversion report | passes: identical |
| | ported from `EclipseInterface_Test`, on `EclipseImport_Test.grdecl` and variants written at run time | det J > 0 and well geometry (1000–1020 m on the NW pillar edge); layer index below an inactive cell (properties, well); SATNUM/FACIES regions (volume elements only, ZONES skipped); node box and TOPOTYPE flags; Boundary objects and a binary file set read back with the same elements, regions, boundaries and flags; Include (fill properties, `INACTIVE_CELLS`) and Crop (extent, well cropped away); negative permeability (error naming the cell, ignored in an inactive cell); a 1 m thick dart-shaped cell → 2 prisms, volume 600,000 m³ | passes |
| | stored reference meshes (`TestReferenceMesh`, `EclipseImport_Test-reference.txt`) | the 4 meshes of `TestSameMeshAsOldPath` (3 inactive-cell modes, NPD5): counts and hashes of elements, node flags, regions and boundaries exact; coordinate, volume and property sums within 1e-12; the old path matches the stored values too | passes |
| | NPD5 with the default settings (`TestNPD5Regression`) | 88938 volume elements, 100498 nodes, det J > 0, porosity in (0,1], permeability > 0; 1177 fault face elements in 5 fault regions; 1173 fault throw faces, 2 removed elements, no twisted cells | passes |

The NPD5 numbers are the regression baseline for the new importer. To keep the 13.7 MB file out of `tests/dataset`,
the test binary gets `CSMP_SOURCE_DIR` from `CMakeLists.txt`.

---

## Order of work

`EclipseInterface_Test` and the comparison in `EclipseImport_Test` must stay green throughout.

1. ~~`GrdeclTokenizer`, `GrdeclParser`, `CornerPointData::Validate()`~~ (stage 1, done)
2. ~~`CornerPointGeometry`, `CellMap`~~ (stage 1, done)
3. ~~`CornerPointCellConverter` and `WellCompletionBuilder` calling `CornerPointGrid`~~ (stage 1, done)
4. ~~`PropertyMapper`, `FaultSurfaceBuilder` and the facade; NPD5 compared with the existing path~~ (stage 1, done)
5. ~~Port `EclipseMeshInterface_Example` and `Interfaces_Example` to `EclipseImporter`~~ (done); port
   `read_and_configure_ECLIPSE_model()` (application repository).
6. ~~Stage 2: move `ConstructPillarsAndColumns()`, `ConstructFiniteElementsFromColumns()`, `CellGenerator`, the twisted-cell
   split and `AssignBoundaryFlags()` into `CornerPointCellConverter`; drop `MeshResult::grid`~~ (done; same mesh, same
   example results)
7. Remove the old classes (`EclipseModel`, `EclipseInterface`, `CellGenerator`, `Pillar`, `CornerPointGrid`). The unused
   `PolygonCell`, `PolygonGrid`, `MeshingTools`, `CornerPointCell` and `GridIJK` were already removed in December 2026. `EclipseModel` is marked `[[deprecated]]` since December 2026
   (pointing to `EclipseImporter`). On hold; the TODO list below must be done first.

### TODO before step 7 (on hold)

- [ ] Port `read_and_configure_ECLIPSE_model()` in the application repository to `EclipseImporter` (it still uses
      `EclipseModel`; removing the old classes would break that build).
- [x] Reference data instead of the old path (done in December 2026): `tests/dataset/EclipseImport_Test-reference.txt`
      holds fingerprints of the four meshes `TestSameMeshAsOldPath` compares (`EclipseInterface_Test.grdecl` with
      inactive cells excluded, included and cropped, and NPD5). Counts and 64-bit hashes of the elements (type, nodes),
      the node box and TOPOTYPE flags, the regions and the boundaries compare exactly; weighted sums of the coordinates,
      the volume and the properties (not for NPD5, whose permeabilities the old path clamps) with a relative tolerance
      of 1e-12. `TestReferenceMesh` compares the new importer with them, and `CompareWithOldPath` checks that the old
      path gives them too, so they carry its guarantee after step 7, when `TestSameMeshAsOldPath` is removed. After an
      intended change of the mesh, run the tests with `CSMP_WRITE_ECLIPSE_REFERENCE=<file>` (the test then fails on
      purpose, as it writes instead of comparing) and copy the file to `tests/dataset`.
- [x] Port the requirements of `EclipseInterface_Test` that `EclipseImport_Test` did not cover (done in December 2026,
      section 7 of `EclipseImport_Test`); `EclipseInterface_Test` can be removed with the old path. The NPD5 baseline
      counts are now checked on the new importer alone (`TestNPD5Regression`); a full reference of the NPD5 mesh for
      `TestSameMeshAsOldPath` is `TestReferenceMesh` (item above).
- [ ] `EclipseTextFileInterface` stays: `StraightLineMeshInterface` uses it as a general text reader. Decide whether to
      move and rename it to a generic reader.
- [x] Cell index access in the style of Eclipse (the intent of the unfinished, unused `GridIJK.h`): done in December
      2026, see "Cell indices (cpg indices)" above. `GridIJK.h` was removed.
      What was planned: `ImportReport::cells` (`CellMap`)
      already maps element numbers ↔ (i,j,k) both ways. Missing:
      - grid dimensions and cell activity next to the map (they are only in the `Deck`, which `BuildModel()` does not
        return);
      - persistence: the map exists only in memory during the import. Store it as an element variable (e.g. the Eclipse
        I, J, K, or the linear cell index, with a "no cell" value for fault face elements) so that
        `OutputToBinaryFile()` saves it and later CSMP runs can rebuild the map from the model. To decide: variable name
        and type, whether it is optional (`ImportSettings`), and that it must be defined in the variables file.
- [ ] Then step 7, followed by the full ctest suite and both examples.
