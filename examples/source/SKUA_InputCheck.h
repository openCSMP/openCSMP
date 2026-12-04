// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_SKUA_INPUT_CHECK_H
#define CSMP_SKUA_INPUT_CHECK_H

#include "VSet.h"
#include "ModelTopology.h"
#include "Exception.h"
#include "CSMP_ElementSpecifications.h"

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
      4. the element types of the cells match the types declared for their domain.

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

    for ( auto dit = topology.DomainsBegin(); dit != topology.DomainsEnd(); ++dit ) {
         const std::string& name     = dit->first;
         const auto&        declared = dit->second.first;
         const long         index    = static_cast<long>( domain_names.size() );
         domain_names.push_back( name );
         for ( const size_t id : dit->second.second ) {
              if ( id >= ncells ) { ++out_of_range[name]; continue; }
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

    if ( out_of_range.empty() && overlaps.empty() && wrong_types.empty() && missing_ranges.empty() ) {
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
    msg << "\nPlease correct the SKUA export (*.asc file); the model cannot be built from these data.";

    throw csmp::Exception( FATAL_ERROR, "CheckSKUAInputConsistency", msg.str() );
}

/**
    Repairs two known deficiencies of VSets written by the SKUA adapter (2022) and reports what was done.
    Call it after CheckSKUAInputConsistency(), before the Model is built.

      1. Chains of line elements (e.g. the box edges EDGE1..EDGE12, see Box.h) carry REGION_BOUNDARY (-28) in
         'pfverts' at both ends of every bar, even where two bars of the same domain share a node. As in
         LineElementMesher, the 'pfverts' entry of such a shared node must hold the index of the adjacent bar
         (face f of a bar lies opposite its node 1-f). Only such entries are changed: bars that meet bars of other
         domains (e.g. at box corners) or that do not share a node (chains cut by split nodes) keep REGION_BOUNDARY.
         Face and InterFace objects are not touched.
      2. Node manifolds of split boundaries (type SPLIT_BOUNDARY) whose duplicated node lacks the PERIMETER_SURFACE
         topology flag ('gflags'), i.e. nodes flagged MESH_VERTEX next to a PERIMETER_SURFACE partner, get this flag.

    Split-boundary manifolds that reach the model exterior (all nodes EXTERIOR_*) are stored as SPLIT_BOUNDARY by
    the adapter, whereas CSMP classifies them as SPLIT_BOUNDARY_END; they are only counted and reported because
    NodeManifoldManager will warn about each of them.
*/
template<uint32_t dim>
void RepairSKUAInput( VSet<dim>& vset, const ModelTopology& topology, const std::string& model_name )
{
    // 1. linking adjacent line elements of the same domain
    std::vector<const std::string*> domain_of( vset.Elements() + vset.Faces() + vset.Interfaces(), nullptr );
    for ( auto dit = topology.DomainsBegin(); dit != topology.DomainsEnd(); ++dit )
      for ( const size_t id : dit->second.second )
        if ( id < domain_of.size() ) domain_of[id] = &dit->first;

    auto isLinearBar = [&vset]( size_t eid ) {
        const int8_t type = vset.HybridElementTypeMesh() ? vset.ElementType( eid ) : vset.ElementType( 0 );
        return CSMP_ElementSpecifications::CSMP_TypeName( type ).find( "LINEAR_BAR" ) != std::string::npos
               && vset.PfvertsSize( eid ) == 2U;
    };
    std::map<size_t,std::vector<size_t>> bars_at_node;
    auto plist = vset.PlistBegin();
    for ( size_t eid = 0; eid < vset.Elements(); ++eid )
      if ( isLinearBar( eid ) )
        for ( const size_t node : *(plist + eid) ) bars_at_node[node].push_back( eid );

    size_t linked = 0;
    for ( const auto& [node, bars] : bars_at_node )
      for ( const size_t eid : bars ) {
           const auto& nodes = *(plist + eid);
           const uint32_t face = ( nodes[1] == node ) ? 0U : 1U;  // face opposite of the other node
           auto entry = vset.PfvertsBegin( eid ) + face;
           if ( *entry != REGION_BOUNDARY ) continue;
           size_t partner = eid, partners = 0;
           for ( const size_t other : bars )
             if ( other != eid && domain_of[other] != nullptr && domain_of[other] == domain_of[eid] ) { partner = other; ++partners; }
           if ( partners == 1U ) { *entry = static_cast<int64_t>( partner ); ++linked; }
        }

    // 2. missing PERIMETER_SURFACE flags of split nodes, 3. split-boundary manifolds at the model exterior
    size_t flagged = 0, exterior = 0;
    auto gflags = vset.BREP_FlagsBegin();
    for ( auto mit = vset.PmanifoldsBegin(); mit != vset.PmanifoldsEnd(); ++mit ) {
         if ( mit->second != ManifoldType::SPLIT_BOUNDARY ) continue;
         size_t perimeter = 0, vertex = 0, outside = 0;
         for ( const size_t node : mit->first )
           switch ( *(gflags + node) ) {
             case PERIMETER_SURFACE: ++perimeter; break;
             case MESH_VERTEX:       ++vertex;    break;
             case EXTERIOR_SURFACE: case EXTERIOR_LINE: case EXTERIOR_POINT: ++outside; break;
             default: break;
           }
         if ( perimeter > 0 && vertex > 0 && perimeter + vertex == mit->first.size() ) {
              for ( const size_t node : mit->first )
                if ( *(gflags + node) == MESH_VERTEX ) { *(gflags + node) = PERIMETER_SURFACE; ++flagged; }
           }
         else if ( outside == mit->first.size() ) ++exterior;
      }

    std::cout << "\nRepairSKUAInput: model '" << model_name << "': linked " << linked
              << " ends of adjacent line elements in 'pfverts' (were REGION_BOUNDARY); set PERIMETER_SURFACE on "
              << flagged << " split nodes flagged MESH_VERTEX.";
    if ( exterior > 0 )
      std::cout << "\n  Note: " << exterior << " split-boundary manifolds reach the model exterior; stored as SPLIT_BOUNDARY,"
                   " CSMP classifies them as SPLIT_BOUNDARY_END (NodeManifoldManager warns about each; expected).";
    std::cout << std::endl;
}

} // namespace csmp

#endif // CSMP_SKUA_INPUT_CHECK_H
