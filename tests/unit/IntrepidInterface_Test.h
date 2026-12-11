// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_INTREPID_INTERFACE_TEST_H
#define CSMP_INTREPID_INTERFACE_TEST_H

#include "CSMP_definitions.h"
#include "Test.h"
#include <string>

namespace csmp {

/**
    Tests of the IntrepidInterface (GeoModeller / CGAL '.mesh' files): diagnostics and repair of defective meshes, and
    identification of the sides of a box-shaped model.

    The tests write their own mesh file: a block of n x n x n cubes with six tetrahedra each, triangles on its outside
    and on one horizontal surface inside, and an uneven top surface.
*/
class IntrepidInterface_Test : public Test {
  public:
    virtual void run();

    /// a mesh with defects is repaired; the coordinates are converted to the CSMP convention; the sides of the box are found and become regions, node flags and boundaries
    void Test_RepairAndBoxBoundaries();

    /// without repair and without identification of the sides, the mesh is handed on as it is in the file;
    /// with CSMP_COORDINATES the coordinates are not converted
    void Test_NoRepairNoBoxBoundaries();

    /// a mesh without defects is not changed
    void Test_MeshWithoutDefects();

  private:
    /// writes the mesh file; returns the number of cubes per axis
    uint32_t WriteMesh( const std::string& file_name, bool with_defects ) const;
};

} // csmp

#endif /* CSMP_INTREPID_INTERFACE_TEST_H */
