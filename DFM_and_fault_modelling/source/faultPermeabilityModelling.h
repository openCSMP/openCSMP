// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  fault_permeability_modeling.h
//  CSMP_ReservoirSimulator
//
//

#ifndef CSMP_FAULT_PERMEABILITY_MODELLING_H
#define CSMP_FAULT_PERMEABILITY_MODELLING_H

#include <iostream>
#include <set>
#include <string>
#include <vector>
#include "CSMP_definitions.h"

namespace csmp {

template<uint32_t> class Model;
class InSituStress;

/**  @page permeability_modelling_data_file  Format of '<model>-permeability-modeling-data.txt'

     Read by faultPermeabilityModelling() and fracturePropertyModelling() (when the user answers yes to the
     question for a data file), written by them when the data were entered at the console.
     Values are separated by white space (line breaks are optional, except for the first two lines):

     line 1: header (free text, echoed to the screen)
     line 2: free text or empty (skipped)
     then:   n  name_1 ... name_n                      fault / fracture regions (n = 1..9999)
             depth  density  overburden  Sv  SH  Sh  trend
             [ x_sample  y_sample  z_sample ]          optional

     - name: the exact name of a region, or a prefix ending with '*' (e.g. 'f*' selects f1_fw, f2, f9b, ...).
       A name that is neither is treated as a prefix as well (legacy files, e.g. 'FRACS' -> FRACS1, FRACS2).
       Prefixes select only lower-dimensional regions (surfaces in 3D, lines in 2D); the merged regions
       'faults' / 'fractures' and 'Model' are never selected.
     - depth: true vertical depth (TVD, m, > 0) of the stress measurement. Legacy: a negative value is
       interpreted as the y-coordinate (elevation) of the measurement; the TVD is then overburden / (density g).
     - density: rock density (kg/m3) for the vertical stress gradient
     - overburden: lithostatic pressure at the measurement (Pa); a value <= 0 is replaced by density g depth
     - Sv, SH, Sh: vertical, maximum and minimum horizontal stress normalised by the overburden (SH >= Sh)
     - trend: azimuth of SHmax (degrees clockwise from north, 0-360; x = east, y = up, z = south; 2D: y = north)
     - x_sample y_sample z_sample: model coordinates of the stress measurement (y = elevation); if omitted the
       measurement is placed at the model barycenter (in 3D at the TVD 'depth').

     Example (Sandbox_layers, 27 fault surfaces f*, normal faulting at 1000 m TVD, SHmax N-S):

         'Sandbox_layers-permeability-modeling-data.txt' fault regions to be included into fault property modeling.

         1 f*
         1000 2500 0 1 0.85 0.7 0
*/

/// selects regions by exact name or prefix (see the data file format), only lower-dimensional (dim-1) regions
template<uint32_t dim>
std::set<std::string>  selectFractureRegions( const Model<dim>&, const std::vector<std::string>& names_or_prefixes );

/// reads region names and stress data from '<model>-permeability-modeling-data.txt' (format: see above)
template<uint32_t dim>
void inputFromFile( const Model<dim>& model, const char* file_name, std::set<std::string>& regions,
                    double& depth, double& rdensity, double& overburden,
                    double& Sv, double& SH, double& Sh, double& trend, std::vector<double>& sample_location );

/// reads region names and stress data from the console (same quantities as inputFromFile())
template<uint32_t dim>
void inputFromConsole( const Model<dim>& model, std::set<std::string>& regions,
                       double& depth, double& rdensity, double& overburden,
                       double& Sv, double& SH, double& Sh, double& trend, std::vector<double>& sample_location );

/// writes region names and stress data in the format read by inputFromFile()
void outputToFile( const char* file_name, const std::set<std::string>& regions,
                   double depth, double rdensity, double overburden,
                   double Sv, double SH, double Sh, double trend, const std::vector<double>& sample_location );

/// constructs the in situ stress, resolving legacy/default input (negative depth, overburden <= 0, sample location)
template<uint32_t dim>
InSituStress  inSituStressForModel( const Model<dim>&, double depth, double rdensity, double overburden,
                                    double Sv, double SH, double Sh, double trend, std::vector<double>& sample_location );

/// returns base_name, or base_name with a numbered suffix if a region of that name exists already
template<uint32_t dim>
std::string  unusedRegionName( const Model<dim>&, const std::string& base_name );

/**

@todo  identify the rocks that the fault juxtaposes against one-another:
       How?
        - have regions and boundary of the fault at the same time. One for property modeling the other for flow simulation
        - 1. use integer code to transfer region names to variables, storing mapping in a map
        - 2. find elements adjacent to fault surfaces via their nodes: put pointers into map
        - 3. extract these elements that share face with surface
        - 4. group fault elements on the basis which materials are juxtaposed against one-another along them: granite-granite,  granite-sediments etc.
        - 5. form corresponding boundaries
        - 6. make permeability model dependent on which rocks are juxtaposed against eachother along fault

@todo  !!! deal with the case where fault planes have holes because the surfaces are shared with other faults
          (consider only the longest closed loop of tipline segments, drop Dirichlet conditions from interior loops)
          
@todo  ! move stress tensor inside the bounding box of model so that one can see it

@todo  !! SKUA_Interface   for the output of properties to pointcloud

@todo  !!! vertical relative permeability modeling for fractured porous media (make experiments with Shaho's simulator)

*/
/** Fault permeability modelling on the triangulated fault surfaces of a 3D model (e.g. Sandbox_layers):
    failure criteria from the in situ stress, dilatation, fracture / breccia / composite permeability.
    Variables that the workflow needs but the model lacks are created. Results are written to VTU and the
    model can be saved under a new name. Interactive; see the function documentation for the dialogue.
*/
void faultPermeabilityModelling( const char* model_name );

}

#endif /* CSMP_FAULT_PERMEABILITY_MODELLING_H */
