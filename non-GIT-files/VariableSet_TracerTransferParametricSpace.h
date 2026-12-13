// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLESET_TRACERTRANSFERPARAMETRICSPACE_H
#define CSMP_VARIABLESET_TRACERTRANSFERPARAMETRICSPACE_H

/**
@file VariableSet_TracerTransferParametricSpace.h
@brief Variable set VariableSet_TracerTransferParametricSpace: compile-time keys of the variables in VariableSet_TracerTransferParametricSpace-variables.txt

Written by PropertyDatabase::WriteVariableSetToHeaderFile() from the variable file VariableSet_TracerTransferParametricSpace-variables.txt,
which is the single source of truth of this set. DO NOT EDIT: change the variable file and regenerate
(VariableSetHeaders_Test fails while the two differ and writes the regenerated header).
*/

#include "Index.h"
#include "Exception.h"
#include "PropertyDatabase.h"

namespace csmp { namespace variables {

struct VariableSet_TracerTransferParametricSpace {

  // single phase flow
  csmp::INDEX<SCALAR,NODE> key_FVPV; // FV pore volume [m s-1]
  csmp::INDEX<SCALAR,NODE> key_C; // concentration [kg m-3]
  csmp::INDEX<TENSOR,ELEMENT> key_K; // conductivity [m s-1]
  csmp::INDEX<SCALAR,ELEMENT> key_D; // diffusivity [m2 s-1]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fAk; // facet area permeability [m4]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_ff; // facet flux [m2 s-1]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_ffC; // facet flux concentration [m2 s-1]
  csmp::INDEX<SCALAR,MODEL> key_RHO; // fluid density [kg m-3]
  csmp::INDEX<SCALAR,NODE> key_PF; // fluid pressure [Pa]
  csmp::INDEX<SCALAR,MODEL> key_MU; // fluid viscosity [Pa s]
  csmp::INDEX<SCALAR,NODE> key_FB; // flux balance [m3 s-1]
  csmp::INDEX<SCALAR,NODE> key_NC; // new concentration [kg m-3]
  csmp::INDEX<SCALAR,NODE> key_NQV; // nodal fluid volume source [m3]
  csmp::INDEX<TENSOR,ELEMENT> key_k; // permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_PHI; // porosity [X]
  csmp::INDEX<SCALAR,ELEMENT> key_THI; // thickness [m]
  csmp::INDEX<VECTOR,ELEMENT> key_V; // velocity [m s-1]

  /// keys of the variables in the database of a model; throws if a variable is missing or differs from VariableSet_TracerTransferParametricSpace-variables.txt
  template<uint32_t dim>
  explicit VariableSet_TracerTransferParametricSpace( const PropertyDatabase<dim>& db )
    : key_FVPV( INDEX<SCALAR,NODE>( db.StorageKey("FV pore volume") ) )
    , key_C( INDEX<SCALAR,NODE>( db.StorageKey("concentration") ) )
    , key_K( INDEX<TENSOR,ELEMENT>( db.StorageKey("conductivity") ) )
    , key_D( INDEX<SCALAR,ELEMENT>( db.StorageKey("diffusivity") ) )
    , key_fAk( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area permeability") ) )
    , key_ff( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux") ) )
    , key_ffC( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux concentration") ) )
    , key_RHO( INDEX<SCALAR,MODEL>( db.StorageKey("fluid density") ) )
    , key_PF( INDEX<SCALAR,NODE>( db.StorageKey("fluid pressure") ) )
    , key_MU( INDEX<SCALAR,MODEL>( db.StorageKey("fluid viscosity") ) )
    , key_FB( INDEX<SCALAR,NODE>( db.StorageKey("flux balance") ) )
    , key_NC( INDEX<SCALAR,NODE>( db.StorageKey("new concentration") ) )
    , key_NQV( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid volume source") ) )
    , key_k( INDEX<TENSOR,ELEMENT>( db.StorageKey("permeability") ) )
    , key_PHI( INDEX<SCALAR,ELEMENT>( db.StorageKey("porosity") ) )
    , key_THI( INDEX<SCALAR,ELEMENT>( db.StorageKey("thickness") ) )
    , key_V( INDEX<VECTOR,ELEMENT>( db.StorageKey("velocity") ) )
  {
    static_cast<void>( registered_ );  // the set is registered before it is used, even if initialisation is deferred
    if ( key_FVPV.type != SCALAR || key_FVPV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'FV pore volume' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_C.type != SCALAR || key_C.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'concentration' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_K.type != TENSOR || key_K.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'conductivity' must be TENSOR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_D.type != SCALAR || key_D.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'diffusivity' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_fAk.type != VECTOR || key_fAk.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'facet area permeability' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_ff.type != SCALAR || key_ff.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'facet flux' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_ffC.type != SCALAR || key_ffC.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'facet flux concentration' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_RHO.type != SCALAR || key_RHO.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'fluid density' must be SCALAR placed on MODEL (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_PF.type != SCALAR || key_PF.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'fluid pressure' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_MU.type != SCALAR || key_MU.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'fluid viscosity' must be SCALAR placed on MODEL (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_FB.type != SCALAR || key_FB.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'flux balance' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_NC.type != SCALAR || key_NC.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'new concentration' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_NQV.type != SCALAR || key_NQV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_k.type != TENSOR || key_k.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'permeability' must be TENSOR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_PHI.type != SCALAR || key_PHI.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'porosity' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_THI.type != SCALAR || key_THI.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'thickness' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
    if ( key_V.type != VECTOR || key_V.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransferParametricSpace::VariableSet_TracerTransferParametricSpace:",
        "variable 'velocity' must be VECTOR placed on ELEMENT (as in VariableSet_TracerTransferParametricSpace-variables.txt)" );
  }

  /// registers the names of the variables of this set, so that PropertyDatabase::DeleteProperty() refuses to delete them
  static inline const bool registered_{ csmp::RegisterVariableSet( "VariableSet_TracerTransferParametricSpace", {
      "FV pore volume",
      "concentration",
      "conductivity",
      "diffusivity",
      "facet area permeability",
      "facet flux",
      "facet flux concentration",
      "fluid density",
      "fluid pressure",
      "fluid viscosity",
      "flux balance",
      "new concentration",
      "nodal fluid volume source",
      "permeability",
      "porosity",
      "thickness",
      "velocity" } ) };
};

} } // end namespace csmp::variables

#endif // CSMP_VARIABLESET_TRACERTRANSFERPARAMETRICSPACE_H
