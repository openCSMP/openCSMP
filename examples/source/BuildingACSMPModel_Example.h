// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef BUILDING_A_CSMP_MODEL_EXAMPLE_H
#define BUILDING_A_CSMP_MODEL_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
    @brief Interactive introduction to building and querying a CSMP Model.

    Loads a mesh from CSMP binary files, queries its structure,
    accesses regions and boundaries, reads and writes variables,
    introduces PropertyHandle, sets Dirichlet flags on the FRONT/BACK
    boundaries and writes a legacy VTK file (x-coordinate1.vtk).
    Default model: 'one_sphere_0.45_tetra' (3D), variable file: PassiveAdvectionOfTracer_Example-variables.txt.
*/
class BuildingACSMPModel_Example final : public Example {
public:
    void Run()            override;
    void Specifications() override;
    ~BuildingACSMPModel_Example() override = default;
};

} // csmp

#endif // BUILDING_A_CSMP_MODEL_EXAMPLE_H
