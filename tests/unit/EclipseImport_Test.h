// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ECLIPSE_IMPORT_TEST_H
#define CSMP_ECLIPSE_IMPORT_TEST_H

#include "Test.h"

#include <string>

namespace csmp {

/**
    Specification test for the redesigned Eclipse import (EclipseImport.h). It was written before the
    implementation; every check names one requirement, and all of them must pass (a failure is a regression).

    Input: tests/dataset/EclipseImport_Test.grdecl (+ EclipseImport_Test_PORO.inc via INCLUDE),
    a 3 x 2 x 2 corner-point grid of 100 m x 100 m x 10 m cells, top at 1000 m depth, whose cells in
    column I = 3 are displaced 5 m downwards (fault 'F1' between I = 2 and I = 3), with one inactive cell
    (I = 1, J = 2, K = 2), porosity 0.20 / 0.25 per layer from the INCLUDE file and PERMX = PERMY = 100 mD,
    PERMZ = 10 mD. It also contains the keywords that broke the old reader: NOECHO (no data, no '/'),
    MAPUNITS (unknown, with data) and comments at line ends. Wells: 'W1' in column (1,1) with two COMPDAT records
    (K = 1 and K = 2, OPEN), 'W2' in column (3,2) with one SHUT completion over K = 1..2.

    1. Parsing    : dimensions, array lengths, repeat counts n*v, INCLUDE, skipped keywords, FAULTS expansion,
                    WELSPECS, COMPDAT (several records per well, OPEN/SHUT), COORD must not swallow ZCORN,
                    Validate() rejects inconsistent decks
    2. Geometry   : cell volumes and corner depths (fault throw), active cells, CSMP coordinates (y = −depth)
    3. Elements   : one hexahedron per active cell, well line elements for open completions only, element ↔ cell
                    map both ways, element numbers from 0, material ids
    4. Model      : region "Model", well region 'W1' on the NW pillar edge, fault region 'F1', porosity per layer,
                    permeability tensor converted from mD to m²
    5. Same mesh  : the old path (EclipseModel) and this import build the same model from EclipseInterface_Test.grdecl
                    (inactive cells excluded, included and cropped) and from NPD5: nodes, elements, node flags,
                    regions, boundaries and properties (fault surfaces off, as the old path has none);
                    removed with the old path in step 7
    6. Cpg indices: ImportSettings::cpg_indices writes the element variable "cpg indices" (I, J, K, global cell number),
                    CellMap knows the grid dimensions and the cell activity, and CellMap::FromModel() rebuilds the map from
                    a model read back from its binary files
    7. Ported from EclipseInterface_Test (so that it can be removed with the old path): valid elements and well
                    geometry, layer index below an inactive cell, SATNUM/FACIES regions, node box and TOPOTYPE flags,
                    Boundary objects and binary files read back, Include/Crop, negative permeability, a twisted thin
                    cell split into 2 prisms, and the NPD5 baseline (88938 cell elements, 100498 nodes, 1173 fault
                    throw faces, porosity and permeability ranges). Variants of the deck are written at run time.
    8. Reference  : the stored fingerprints (tests/dataset/EclipseImport_Test-reference.txt) of the meshes compared in 5.
                    (counts and hashes of elements, node flags, regions and boundaries; coordinate, volume and property
                    sums); 5. checks that the old path gives them, so they replace it as the reference in step 7

    The existing path is tested separately by EclipseInterface_Test.
*/
class EclipseImport_Test : public Test
{
  public:
    EclipseImport_Test() = default;
    void run() override;

  private:
    void TestParsing();
    void TestGeometry();
    void TestMesh();
    void TestModelAndProperties();
    void TestSameMeshAsOldPath();
    void TestCpgIndices();
    // requirements ported from EclipseInterface_Test, checked on the new importer alone
    void TestElementsAndWellGeometry();
    void TestLayerIndexBelowInactiveCell();
    void TestRegionKeywords();
    void TestBoundaryFlags();
    void TestBoundariesAndBinaryFiles();
    void TestInactiveCellOptions();
    void TestNegativePermeability();
    void TestTwistedThinCell();
    void TestNPD5Regression();
    void TestReferenceMesh();
    void CompareWithOldPath( const std::string& deck, int inactive_mode, bool compare_properties );
};

} // csmp

#endif // CSMP_ECLIPSE_IMPORT_TEST_H
