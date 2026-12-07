// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef INTREPID_INTERFACE_H
#define INTREPID_INTERFACE_H

#include <iostream>
#include <cmath>
#include <cstdint>

namespace csmp {

template<uint32_t> class VSet;
class ModelTopology;

/**
    Interface to import the tetrahedron / triangle meshes of GeoModeller (Intrepid Geophysics) that are written via CGAL
    in the INRIA Medit '.mesh' format.

    Read() checks the mesh for defects (elements without volume or area, inverted tetrahedra, triangles that are not
    connected with the tetrahedra, holes in the surfaces on the outside), reports them and repairs the mesh if this is
    wanted. It converts the coordinates of GeoModeller (easting, northing, elevation) to the CSMP convention (x to the
    east, y = elevation, z to the south), and it identifies the sides of a box-shaped model (LEFT, RIGHT, BOTTOM, TOP,
    BACK and FRONT as defined in Box.h, where TOP may be an uneven surface such as the topography), so that the Model
    can turn them into Boundary objects. See Read() for the details.
*/
class IntrepidInterface {
	public:

    /// what Read() does if the mesh in the file has defects
    enum MESH_REPAIR {
        ASK_BEFORE_REPAIR, ///< report the defects and ask on the console whether the mesh shall be repaired
        REPAIR,            ///< report the defects and repair the mesh without asking (non-interactive use)
        DO_NOT_REPAIR      ///< report the defects and hand on the mesh as it is
    };

    /// coordinate system of the mesh file
    enum FILE_COORDINATES {
        EAST_NORTH_UP,     ///< GeoModeller: x = easting, y = northing, z = elevation; converted to the CSMP convention
        CSMP_COORDINATES   ///< x to the east, y = elevation, z to the south; the coordinates are not changed
    };

    /// reads Intrepid meshfile into a VSet, checking the mesh and identifying its regions and box boundaries in model topology
  	void Read( const char* filename, VSet<3U>&, ModelTopology&,
               MESH_REPAIR repair = ASK_BEFORE_REPAIR,
               bool identify_box_boundaries = true,
               FILE_COORDINATES coordinates = EAST_NORTH_UP ) const;

  private:
    /// writes regions file allowing user to select subregions that shall be part of computational model
    void OutputRegionsFile() const;
};


} // end csmp

#endif
