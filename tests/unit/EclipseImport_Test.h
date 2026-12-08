// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_ECLIPSE_IMPORT_TEST_H
#define CSMP_ECLIPSE_IMPORT_TEST_H

#include "Test.h"

namespace csmp {

/**
    Specification test for the redesigned Eclipse import (EclipseImport.h). It is written before the
    implementation and therefore fails until the classes are implemented; every check names one requirement.

    Input: tests/dataset/EclipseImport_Test.grdecl (+ EclipseImport_Test_PORO.inc via INCLUDE),
    a 3 x 2 x 2 corner-point grid of 100 m x 100 m x 10 m cells, top at 1000 m depth, whose cells in
    column I = 3 are displaced 5 m downwards (fault 'F1' between I = 2 and I = 3), with one inactive cell
    (I = 1, J = 2, K = 2), porosity 0.20 / 0.25 per layer from the INCLUDE file and PERMX = PERMY = 100 mD,
    PERMZ = 10 mD. It also contains the keywords that broke the old reader: NOECHO (no data, no '/'),
    MAPUNITS (unknown, with data) and comments at line ends.

    1. Parsing    : dimensions, array lengths, repeat counts n*v, INCLUDE, skipped keywords, FAULTS expansion,
                    COORD must not swallow ZCORN, Validate() rejects inconsistent decks
    2. Geometry   : cell volumes and corner depths (fault throw), active cells, CSMP coordinates (y = −depth)
    3. Mesh       : one hexahedron per active cell, element ↔ cell map both ways, fault surface 'F1'
    4. Properties : porosity per layer, permeability tensor converted from mD to m²
*/
class EclipseImport_Test : public Test
{
  public:
    EclipseImport_Test() = default;
    void run() override;

  private:
    void testParsing();
    void testGeometry();
    void testMesh();
    void testModelAndProperties();
};

} // csmp

#endif // CSMP_ECLIPSE_IMPORT_TEST_H
