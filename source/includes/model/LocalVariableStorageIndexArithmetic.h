// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H
#define CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H

// To be absolutely safe while preprocessor directives are always global, some checkes are done here.
#ifdef IPS_SI
LocalVariableStorageIndexArithmetic: macro IPS_SI for local variable storage has already been defined elsewhere!
#endif
#ifdef DATA_OFFSET_TO_IP
LocalVariableStorageIndexArithmetic: macro DATA_OFFSET_TO_IP for local variable storage has already been defined elsewhere!
#endif
#ifdef DATA_OFFSET_IP
LocalVariableStorageIndexArithmetic: macro DATA_OFFSET_IP for local variable storage has already been defined elsewhere!
#endif
#ifdef FLAG_OFFSET_TO_IP
LocalVariableStorageIndexArithmetic: macro FLAG_OFFSET_TO_IP for local variable storage has already been defined elsewhere!
#endif
#ifdef FLAG_OFFSET_IP
LocalVariableStorageIndexArithmetic: macro FLAG_OFFSET_IP for local variable storage has already been defined elsewhere!
#endif

// CRT call for elements/faces/interfaces
#define IPS_SI static_cast<const STOREE<dim>*>(this)->IntegrationPoints()                        ///< simplex integration points

// element/face/interface integration point offsets

// offset to the first element integration point value stored
#define DATA_OFFSET_TO_IP idx.localVariables.totalDataDepth

#define DATA_OFFSET_IP DATA_OFFSET_TO_IP + ip * idx.integrationPointVariables.ipvCell.totalDataDepth + idx.dataOffset

#define FLAG_OFFSET_TO_IP idx.localVariables.totalFlagDepth

#define FLAG_OFFSET_IP FLAG_OFFSET_TO_IP + ip * idx.integrationPointVariables.ipvCell.totalFlagDepth + idx.flagOffset

// The offsets of finite volume (sector/facet) integration point variables are computed by localVariableDispatch::containerOffset()
// and LocalVariableStorage::FVIPOffsets() (Index keys) and by localVariableDispatch::finiteVolumeIntegrationPointOffsets() (INDEX keys).
// There is one integration point per sector or facet.

#endif /* CSMP_LOCAL_VARIABLE_STORAGE_INDEX_ARITHMETIC_H - macro definitions */
