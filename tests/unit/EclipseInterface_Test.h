// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ECLIPSE_INTERFACE_TEST_H
#define CSMP_ECLIPSE_INTERFACE_TEST_H

#include "Test.h"

namespace csmp {

/**
    Regression test of the existing Eclipse path: EclipseModelSettings → EclipseModel → EclipseInterface →
    CornerPointGrid / CellGenerator, set up the way read_and_configure_ECLIPSE_model() and EclipseMeshInterface_Example
    use it. It pins down what works today, so that the redesigned EclipseImporter (EclipseImport.h) can be checked
    against the same results.

    1. Small deck with a well (tests/dataset/EclipseInterface_Test.grdecl, 3 x 2 x 2 cells, one inactive, well 'W1'
       completed in cell column I = 1, J = 1, layers K = 1..2):
       - region "Model", one hexahedron per active cell, total volume, no element with det J <= 0;
       - porosity per layer, permeability converted from mD;
       - well region 'W1': one line element per completed cell along the vertical edge on the cell's NW pillar.
    Further checks, mostly on variants of the small deck written at run time:
       - an inactive cell above an active one (properties and well of the right layer);
       - regions from SATNUM and FACIES; box and BREP flags of the nodes; Boundary objects and a binary file set read back;
       - inactive cells INCLUDE (fill properties, region INACTIVE_CELLS) and CROP (largest box of fully active columns);
       - exceptions for NNC / PINCH and for negative permeability in an active cell;
       - a thin, dart-shaped (twisted) cell replaced by 2 prisms, volume preserved.
    2. NPD5 (examples/data/Eclipse/NPD5.grdecl, 100 x 100 x 11 cells): element and node counts, all elements valid,
       physically meaningful porosity and permeability. Skipped with a message if the file cannot be found.
*/
class EclipseInterface_Test : public Test
{
  public:
    EclipseInterface_Test() = default;
    void run() override;

  private:
    void testSmallDeckWithWell();
    void testLayerIndexBelowInactiveCell();
    void testRegionKeywords();
    void testBoundaryFlags();
    void testBoundariesAndBinaryFiles();
    void testInactiveCellOptions();
    void testNonStandardConnections();
    void testNegativePermeability();
    void testTwistedThinCell();
    void testNPD5Regression();
};

} // csmp

#endif // CSMP_ECLIPSE_INTERFACE_TEST_H
