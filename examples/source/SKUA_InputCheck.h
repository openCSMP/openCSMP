// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_SKUA_INPUT_CHECK_H
#define CSMP_SKUA_INPUT_CHECK_H

#include "VSet.h"
#include "ModelTopology.h"
#include "Exception.h"
#include "CSMP_ElementSpecifications.h"
#include "ModelSubDomain.h"

#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace csmp {

/**
    Checks that a SKUA model (VSet binary file + ModelTopology text file '*.asc' written by the
    SKUA adapter) is consistent before a Model is built from it. CSMP requires that

      1. every cell ID of the topology lies in the range 0..cells-1 of the mesh, where the cells are
         the mesh's Elements, followed by its Faces and its Interfaces (consecutive, unique numbering);
      2. every cell of the mesh belongs to a domain (region) of the topology;
      3. the domains do not overlap (each cell is listed only once): the Model constructor compares the
         number of listed cells with the number of mesh cells and would otherwise try to reduce the mesh;
      4. the element types of the cells match the types declared for their domain;
      5. each domain refers to the cells its kind requires (kind as determined from its name by modelSubdomainType()):
         Regions to Elements (IDs 0..elements-1), Boundaries to Faces (elements..elements+faces-1) and
         SplitBoundaries to Interfaces (elements+faces..cells-1). Boundary/SplitBoundary::AccumulateByNumber()
         rely on this; with Element IDs in a Boundary they would access non-existing Faces.

    All violations are collected and reported together; then a csmp::Exception (FATAL_ERROR) is thrown,
    which terminates the program. Nothing is changed in the VSet or the topology.
*/
template<uint32_t dim>
void CheckSKUAInputConsistency( const VSet<dim>& vset, const ModelTopology& topology, const std::string& model_name )
{
    const size_t ncells = vset.Elements() + vset.Faces() + vset.Interfaces();
    auto typeName = [&vset]( size_t id ) {
        return CSMP_ElementSpecifications::CSMP_TypeName( vset.HybridElementTypeMesh() ? vset.ElementType( id )
                                                                                       : vset.ElementType( 0 ) );
    };

    std::vector<long>                                   owner( ncells, -1L );  // index of the first domain listing a cell
    std::vector<std::string>                            domain_names;
    std::map<std::string,size_t>                        out_of_range;          // domain -> number of IDs >= ncells
    std::map<std::pair<std::string,std::string>,size_t> overlaps;              // domain pair -> shared cells
    std::map<std::string,std::map<std::string,size_t>>  wrong_types;           // domain -> undeclared type -> count
    std::map<std::string,std::pair<std::string,size_t>> wrong_kind;            // domain -> (required cell kind, violating IDs)
    const size_t first_face = vset.Elements(), first_interface = vset.Elements() + vset.Faces();

    for ( auto dit = topology.DomainsBegin(); dit != topology.DomainsEnd(); ++dit ) {
         const std::string& name     = dit->first;
         const auto&        declared = dit->second.first;
         const long         index    = static_cast<long>( domain_names.size() );
         const PLACEMENT    kind     = modelSubdomainType( name );
         const size_t       lo       = ( kind == BOUNDARY ) ? first_face : ( kind == SPLIT_BOUNDARY ) ? first_interface : 0U;
         const size_t       hi       = ( kind == BOUNDARY ) ? first_interface : ( kind == SPLIT_BOUNDARY ) ? ncells : first_face;
         const char*        required = ( kind == BOUNDARY ) ? "Boundary -> Faces" : ( kind == SPLIT_BOUNDARY ) ? "SplitBoundary -> Interfaces"
                                                                                                         : "Region -> Elements";
         domain_names.push_back( name );
         for ( const size_t id : dit->second.second ) {
              if ( id >= ncells ) { ++out_of_range[name]; continue; }
              if ( id < lo || id >= hi ) { wrong_kind[name].first = required; ++wrong_kind[name].second; }
              if ( owner[id] >= 0 ) ++overlaps[ std::make_pair( domain_names[ static_cast<size_t>(owner[id]) ], name ) ];
              else                  owner[id] = index;
              const std::string type = typeName( id );
              if ( declared.find( type ) == declared.end() ) ++wrong_types[name][type];
           }
      }

    // cells that are not in any domain, as ranges, with their element types
    std::vector<std::pair<size_t,size_t>> missing_ranges;
    std::map<std::string,size_t>          missing_types;
    for ( size_t id = 0; id < ncells; ++id )
      if ( owner[id] < 0 ) {
           if ( !missing_ranges.empty() && missing_ranges.back().second + 1 == id ) missing_ranges.back().second = id;
           else missing_ranges.emplace_back( id, id );
           ++missing_types[ typeName( id ) ];
        }

    if ( out_of_range.empty() && overlaps.empty() && wrong_types.empty() && missing_ranges.empty() && wrong_kind.empty() ) {
         std::cout << "\nCheckSKUAInputConsistency: model '" << model_name << "' is consistent ("
                   << domain_names.size() << " domains, " << ncells << " cells: " << vset.Elements() << " elements, "
                   << vset.Faces() << " faces, " << vset.Interfaces() << " interfaces)." << std::endl;
         return;
      }

    std::ostringstream msg;
    msg << "inconsistent SKUA input for model '" << model_name << "' (mesh: " << vset.Elements() << " elements, "
        << vset.Faces() << " faces, " << vset.Interfaces() << " interfaces = cell IDs 0.." << ncells-1 << "):";
    for ( const auto& [name, count] : out_of_range )
      msg << "\n  - domain '" << name << "' lists " << count << " cell IDs >= " << ncells << " (not in the mesh)";
    if ( !missing_ranges.empty() ) {
         size_t nmissing = 0;
         for ( const auto& [type, count] : missing_types ) nmissing += count;
         msg << "\n  - " << nmissing << " cells are not in any domain, IDs:";
         for ( size_t i = 0; i < missing_ranges.size() && i < 5; ++i )
           msg << " " << missing_ranges[i].first << "-" << missing_ranges[i].second;
         if ( missing_ranges.size() > 5 ) msg << " ...";
         msg << "; types:";
         for ( const auto& [type, count] : missing_types ) msg << " " << count << " x " << type;
      }
    for ( const auto& [names, count] : overlaps )
      msg << "\n  - domains '" << names.first << "' and '" << names.second << "' overlap in " << count << " cells";
    for ( const auto& [name, types] : wrong_types )
      for ( const auto& [type, count] : types )
        msg << "\n  - domain '" << name << "' contains " << count << " cells of undeclared type " << type;
    for ( const auto& [name, kind] : wrong_kind )
      msg << "\n  - domain '" << name << "' (" << kind.first << ") contains " << kind.second << " cells of another kind";
    msg << "\nPlease correct the SKUA export (*.asc file); the model cannot be built from these data.";

    throw csmp::Exception( FATAL_ERROR, "CheckSKUAInputConsistency", msg.str() );
}

/**
    Repairs two known deficiencies of VSets written by the SKUA adapter (2022) and reports what was done.
    Call it after CheckSKUAInputConsistency(), before the Model is built.

      1. Node manifolds of split boundaries (type SPLIT_BOUNDARY) whose duplicated node lacks the PERIMETER_SURFACE
         topology flag ('gflags'), i.e. nodes flagged MESH_VERTEX next to a PERIMETER_SURFACE partner, get this flag.
      2. Manifold types were stored with the ManifoldType enumeration of that time, which had SPLIT_BOUNDARY_TERMINATION
         (value 5) before SPLIT_BOUNDARY_END (value 6). Both now are SPLIT_BOUNDARY_END (value 5), which also covers
         terminations against Boundaries and other SplitBoundaries; value 6 is outside of the current enumeration and
         is therefore converted to SPLIT_BOUNDARY_END.
*/
template<uint32_t dim>
void RepairSKUAInput( VSet<dim>& vset, const ModelTopology& /* topology */, const std::string& model_name )
{
    constexpr int8_t legacy_split_boundary_end{6};
    size_t flagged = 0, converted = 0;
    auto gflags = vset.BREP_FlagsBegin();
    for ( auto mit = vset.PmanifoldsBegin(); mit != vset.PmanifoldsEnd(); ++mit ) {
         if ( static_cast<int8_t>( mit->second ) == legacy_split_boundary_end ) {
              mit->second = ManifoldType::SPLIT_BOUNDARY_END;
              ++converted;
              continue;
           }
         if ( mit->second != ManifoldType::SPLIT_BOUNDARY ) continue;
         size_t perimeter = 0, vertex = 0;
         for ( const size_t node : mit->first ) {
              if      ( *(gflags + node) == PERIMETER_SURFACE ) ++perimeter;
              else if ( *(gflags + node) == MESH_VERTEX )       ++vertex;
           }
         if ( perimeter > 0 && vertex > 0 && perimeter + vertex == mit->first.size() )
           for ( const size_t node : mit->first )
             if ( *(gflags + node) == MESH_VERTEX ) { *(gflags + node) = PERIMETER_SURFACE; ++flagged; }
      }

    std::cout << "\nRepairSKUAInput: model '" << model_name << "': set PERIMETER_SURFACE on " << flagged
              << " split nodes flagged MESH_VERTEX; converted " << converted
              << " manifold types from the former value 6 to SPLIT_BOUNDARY_END." << std::endl;
}

} // namespace csmp

#endif // CSMP_SKUA_INPUT_CHECK_H
