// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLESET_TRACERTRANSFER_H
#define CSMP_VARIABLESET_TRACERTRANSFER_H

/**
@file VariableSet_TracerTransfer.h
@brief Variable set VariableSet_TracerTransfer: compile-time keys of the variables in VariableSet_TracerTransfer-variables.txt

Written by PropertyDatabase::WriteVariableSetToHeaderFile() from the variable file VariableSet_TracerTransfer-variables.txt,
which is the single source of truth of this set. DO NOT EDIT: change the variable file and regenerate
(VariableSetHeaders_Test fails while the two differ and writes the regenerated header).
*/

#include "Index.h"
#include "Exception.h"
#include "PropertyDatabase.h"

namespace csmp { namespace variables {

struct VariableSet_TracerTransfer {

  // generic finite volume scheme
  csmp::INDEX<SCALAR,NODE> key_acc_; // accumulation [kg m-3]
  csmp::INDEX<SCALAR,NODE> key_FV; // finite volume [m s-1]
  csmp::INDEX<SCALAR,NODE> key_out_; // outflow [m3]

  // multiphase flow
  csmp::INDEX<SCALAR,ELEMENT> key_CT; // total system compressibility [1/Pa]

  // numeric modelling
  csmp::INDEX<SCALAR,NODE> key_PF0; // previous fluid pressure [Pa]

  // single phase flow
  csmp::INDEX<SCALAR,NODE> key_FVPV; // FV pore volume [m s-1]
  csmp::INDEX<SCALAR,NODE> key_C0; // concentration [kg m-3]
  csmp::INDEX<SCALAR,ELEMENT> key_K; // conductivity [m s-1]
  csmp::INDEX<SCALAR,ELEMENT> key_D; // diffusivity [m2 s-1]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA; // facet area [m2 s-1]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fAk; // facet area permeability [m4]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_ff; // facet flux [m2 s-1]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_ffC; // facet flux concentration [m2 s-1]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; // facet normal [m2 s-1]
  csmp::INDEX<SCALAR,MODEL> key_RHO; // fluid density [kg m-3]
  csmp::INDEX<SCALAR,NODE> key_PF; // fluid pressure [Pa]
  csmp::INDEX<SCALAR,MODEL> key_MU; // fluid viscosity [Pa s]
  csmp::INDEX<SCALAR,ELEMENT> key_QV; // fluid volume source [m3/(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_FB; // flux balance [m3 s-1]
  csmp::INDEX<SCALAR,NODE> key_C1; // new concentration [kg m-3]
  csmp::INDEX<SCALAR,NODE> key_NQV; // nodal fluid volume source [m3]
  csmp::INDEX<VECTOR,NODE> key_VTN; // nodal velocity [m s-1]
  csmp::INDEX<SCALAR,ELEMENT> key_k; // permeability [m2]
  csmp::INDEX<VECTOR,ELEMENT> key_VP; // pore velocity [m s-1]
  csmp::INDEX<SCALAR,ELEMENT> key_PHI; // porosity [X]
  csmp::INDEX<SCALAR,NODE> key_C; // previous concentration [kg m-3]
  csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_SPV; // sector pore volume [m3]
  csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_SV; // sector volume [m3]
  csmp::INDEX<TENSOR,ELEMENT> key_KK; // tensor conductivity [m s-1]
  csmp::INDEX<TENSOR,ELEMENT> key_kk; // tensor permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_THI; // thickness [m]
  csmp::INDEX<VECTOR,ELEMENT> key_VT; // total velocity [m s-1]
  csmp::INDEX<VECTOR,ELEMENT> key_V; // velocity [m s-1]
  csmp::INDEX<SCALAR,ELEMENT> key_F; // volume flux [m s-1]

  /// keys of the variables in the database of a model; throws if a variable is missing or differs from VariableSet_TracerTransfer-variables.txt
  template<uint32_t dim>
  explicit VariableSet_TracerTransfer( const PropertyDatabase<dim>& db )
    : key_acc_( INDEX<SCALAR,NODE>( db.StorageKey("accumulation") ) )
    , key_FV( INDEX<SCALAR,NODE>( db.StorageKey("finite volume") ) )
    , key_out_( INDEX<SCALAR,NODE>( db.StorageKey("outflow") ) )
    , key_CT( INDEX<SCALAR,ELEMENT>( db.StorageKey("total system compressibility") ) )
    , key_PF0( INDEX<SCALAR,NODE>( db.StorageKey("previous fluid pressure") ) )
    , key_FVPV( INDEX<SCALAR,NODE>( db.StorageKey("FV pore volume") ) )
    , key_C0( INDEX<SCALAR,NODE>( db.StorageKey("concentration") ) )
    , key_K( INDEX<SCALAR,ELEMENT>( db.StorageKey("conductivity") ) )
    , key_D( INDEX<SCALAR,ELEMENT>( db.StorageKey("diffusivity") ) )
    , key_fA( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area") ) )
    , key_fAk( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area permeability") ) )
    , key_ff( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux") ) )
    , key_ffC( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux concentration") ) )
    , key_fn( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet normal") ) )
    , key_RHO( INDEX<SCALAR,MODEL>( db.StorageKey("fluid density") ) )
    , key_PF( INDEX<SCALAR,NODE>( db.StorageKey("fluid pressure") ) )
    , key_MU( INDEX<SCALAR,MODEL>( db.StorageKey("fluid viscosity") ) )
    , key_QV( INDEX<SCALAR,ELEMENT>( db.StorageKey("fluid volume source") ) )
    , key_FB( INDEX<SCALAR,NODE>( db.StorageKey("flux balance") ) )
    , key_C1( INDEX<SCALAR,NODE>( db.StorageKey("new concentration") ) )
    , key_NQV( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid volume source") ) )
    , key_VTN( INDEX<VECTOR,NODE>( db.StorageKey("nodal velocity") ) )
    , key_k( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability") ) )
    , key_VP( INDEX<VECTOR,ELEMENT>( db.StorageKey("pore velocity") ) )
    , key_PHI( INDEX<SCALAR,ELEMENT>( db.StorageKey("porosity") ) )
    , key_C( INDEX<SCALAR,NODE>( db.StorageKey("previous concentration") ) )
    , key_SPV( INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( db.StorageKey("sector pore volume") ) )
    , key_SV( INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( db.StorageKey("sector volume") ) )
    , key_KK( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor conductivity") ) )
    , key_kk( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor permeability") ) )
    , key_THI( INDEX<SCALAR,ELEMENT>( db.StorageKey("thickness") ) )
    , key_VT( INDEX<VECTOR,ELEMENT>( db.StorageKey("total velocity") ) )
    , key_V( INDEX<VECTOR,ELEMENT>( db.StorageKey("velocity") ) )
    , key_F( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume flux") ) )
  {
    static_cast<void>( registered_ );  // the set is registered before it is used, even if initialisation is deferred
    if ( key_acc_.type != SCALAR || key_acc_.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'accumulation' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_FV.type != SCALAR || key_FV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'finite volume' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_out_.type != SCALAR || key_out_.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'outflow' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_CT.type != SCALAR || key_CT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'total system compressibility' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_PF0.type != SCALAR || key_PF0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'previous fluid pressure' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_FVPV.type != SCALAR || key_FVPV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'FV pore volume' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_C0.type != SCALAR || key_C0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'concentration' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_K.type != SCALAR || key_K.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_D.type != SCALAR || key_D.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'diffusivity' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_fA.type != SCALAR || key_fA.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'facet area' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_fAk.type != VECTOR || key_fAk.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'facet area permeability' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_ff.type != SCALAR || key_ff.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'facet flux' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_ffC.type != SCALAR || key_ffC.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'facet flux concentration' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_fn.type != VECTOR || key_fn.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'facet normal' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_RHO.type != SCALAR || key_RHO.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'fluid density' must be SCALAR placed on MODEL (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_PF.type != SCALAR || key_PF.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'fluid pressure' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_MU.type != SCALAR || key_MU.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'fluid viscosity' must be SCALAR placed on MODEL (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_QV.type != SCALAR || key_QV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'fluid volume source' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_FB.type != SCALAR || key_FB.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'flux balance' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_C1.type != SCALAR || key_C1.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'new concentration' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_NQV.type != SCALAR || key_NQV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_VTN.type != VECTOR || key_VTN.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'nodal velocity' must be VECTOR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_k.type != SCALAR || key_k.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'permeability' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_VP.type != VECTOR || key_VP.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'pore velocity' must be VECTOR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_PHI.type != SCALAR || key_PHI.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'porosity' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_C.type != SCALAR || key_C.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'previous concentration' must be SCALAR placed on NODE (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_SPV.type != SCALAR || key_SPV.place != SECTOR_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'sector pore volume' must be SCALAR placed on SECTOR_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_SV.type != SCALAR || key_SV.place != SECTOR_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'sector volume' must be SCALAR placed on SECTOR_INTEGRATION_POINT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_KK.type != TENSOR || key_KK.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'tensor conductivity' must be TENSOR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_kk.type != TENSOR || key_kk.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'tensor permeability' must be TENSOR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_THI.type != SCALAR || key_THI.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'thickness' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_VT.type != VECTOR || key_VT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'total velocity' must be VECTOR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_V.type != VECTOR || key_V.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'velocity' must be VECTOR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
    if ( key_F.type != SCALAR || key_F.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TracerTransfer::VariableSet_TracerTransfer:",
        "variable 'volume flux' must be SCALAR placed on ELEMENT (as in VariableSet_TracerTransfer-variables.txt)" );
  }

  /// registers the names of the variables of this set, so that PropertyDatabase::DeleteProperty() refuses to delete them
  static inline const bool registered_{ csmp::RegisterVariableSet( "VariableSet_TracerTransfer", {
      "accumulation",
      "finite volume",
      "outflow",
      "total system compressibility",
      "previous fluid pressure",
      "FV pore volume",
      "concentration",
      "conductivity",
      "diffusivity",
      "facet area",
      "facet area permeability",
      "facet flux",
      "facet flux concentration",
      "facet normal",
      "fluid density",
      "fluid pressure",
      "fluid viscosity",
      "fluid volume source",
      "flux balance",
      "new concentration",
      "nodal fluid volume source",
      "nodal velocity",
      "permeability",
      "pore velocity",
      "porosity",
      "previous concentration",
      "sector pore volume",
      "sector volume",
      "tensor conductivity",
      "tensor permeability",
      "thickness",
      "total velocity",
      "velocity",
      "volume flux" } ) };
};

} } // end namespace csmp::variables

#endif // CSMP_VARIABLESET_TRACERTRANSFER_H
