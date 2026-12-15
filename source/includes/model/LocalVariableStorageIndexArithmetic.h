// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H
#define CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H

#include "Index.h"

namespace csmp {
namespace localVariableDispatch {

/** @name Index arithmetic of the element, face and interface integration point variables

    The records of these variables follow the local variables of the storee, one record per integration point:

      offset = total depth of the local variables + ip * total depth of an integration point record + offset in the record

    The offsets of finite volume (sector, facet) integration point variables are computed by containerOffset() and
    LocalVariableStorage::FVIPOffsets() (Index keys) and by finiteVolumeIntegrationPointOffsets() (INDEX keys). There is
    one integration point per sector or facet.
*/
//@{
/// offset of the data of the variable idx at integration point ip
template<class IP>
constexpr auto integrationPointDataOffset( const csmp::Index& idx, IP ip ) noexcept
  { return idx.localVariables.totalDataDepth + ip * idx.integrationPointVariables.ipvCell.totalDataDepth + idx.dataOffset; }

/// offset of the flags of the variable idx at integration point ip
template<class IP>
constexpr auto integrationPointFlagOffset( const csmp::Index& idx, IP ip ) noexcept
  { return idx.localVariables.totalFlagDepth + ip * idx.integrationPointVariables.ipvCell.totalFlagDepth + idx.flagOffset; }

/// integration points of an element, face or interface
template<class CELL>
inline auto integrationPoints( const CELL* cell ) { return cell->IntegrationPoints(); }
//@}

} // localVariableDispatch
} // csmp

#endif /* CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H */
