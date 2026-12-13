// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLESET_CO2GEOSEQUESTRATION_H
#define CSMP_VARIABLESET_CO2GEOSEQUESTRATION_H

/**
@file VariableSet_CO2GeoSequestration.h
@brief Variable set VariableSet_CO2GeoSequestration: compile-time keys of the variables in CO2-geo-sequestration-variables.txt

Written by PropertyDatabase::WriteVariableSetToHeaderFile() from the variable file CO2-geo-sequestration-variables.txt,
which is the single source of truth of this set. DO NOT EDIT: change the variable file and regenerate
(VariableSetHeaders_Test fails while the two differ and writes the regenerated header).
*/

#include "Index.h"
#include "Exception.h"
#include "PropertyDatabase.h"

namespace csmp { namespace variables {

struct VariableSet_CO2GeoSequestration {

  // ???
  csmp::INDEX<SCALAR,ELEMENT> key_diff; // CO2 diffusivity [m2/Pa]
  csmp::INDEX<SCALAR,NODE> key_fvPV; // FV pore volume [m3]
  csmp::INDEX<SCALAR,NODE> key_fv_ctr; // FV total rock compressibility [m3]
  csmp::INDEX<SCALAR,NODE> key_fv_ctm; // FV total system compressibility [kg]
  csmp::INDEX<SCALAR,MODEL> key_g; // acceleration gravity [m/s2]
  csmp::INDEX<SCALAR,ELEMENT> key_bcp; // brooks corey parameter [none]
  csmp::INDEX<ARRAY,NODE> key_Xbulk; // bulk mass and fractions [none]
  csmp::INDEX<SCALAR,ELEMENT> key_diffpc; // capillary diffusivity [m2/Pa]
  csmp::INDEX<SCALAR,NODE> key_CFL; // cfl multiplier [none]
  csmp::INDEX<SCALAR,ELEMENT> key_dsCO2; // change of saturation carbonic phase [m3/m3]
  csmp::INDEX<ARRAY,NODE> key_H2O_comp; // composition aqueous phase [Xmass]
  csmp::INDEX<ARRAY,NODE> key_CO2_comp; // composition carbonic phase [Ymass]
  csmp::INDEX<SCALAR,NODE> key_cH2O; // compressibility aqueous phase [1/Pa]
  csmp::INDEX<SCALAR,NODE> key_cCO2; // compressibility carbonic phase [1/Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_cR; // compressibility rock [1/Pa]
  csmp::INDEX<SCALAR,MODEL> key_dt; // default time increment [s]
  csmp::INDEX<SCALAR,NODE> key_rhoH2O; // density aqueous phase [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_rhoCO2; // density carbonic phase [kg/m3]
  csmp::INDEX<VECTOR,ELEMENT> key_dip; // dip vector [none]
  csmp::INDEX<SCALAR,NODE> key_CO2aq; // dissolved CO2 [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_rhod; // dry rock density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_eC; // electric conductivity [S/m]
  csmp::INDEX<SCALAR,ELEMENT> key_Ne; // element number [none]
  csmp::INDEX<SCALAR,ELEMENT> key_ePHS; // element system state [none]
  csmp::INDEX<SCALAR,MODEL> key_eoi; // end of injection [secs]
  csmp::INDEX<SCALAR,ELEMENT> key_Qe; // energy source [W/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_pd; // entry pressure [Pa]
  csmp::INDEX<SCALAR,NODE> key_H2Og; // evaporated water [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_EVI; // event index [none]
  csmp::INDEX<VECTOR,FACE> key_dipf; // face dip vector [none]
  csmp::INDEX<VECTOR,FACE> key_fgt; // face gravity term [N/m]
  csmp::INDEX<VECTOR,FACE> key_flt; // face total mobility permeability product [1/(Pa.s)]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA; // facet area [m2]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; // facet normal [none]
  csmp::INDEX<SCALAR,ELEMENT> key_QM; // fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_pf; // fluid pressure [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_gt; // gravity term [N/m]
  csmp::INDEX<SCALAR,ELEMENT> key_Qh; // heat source [W/m3]
  csmp::INDEX<SCALAR,NODE> key_IFT; // interfacial tension [N/m]
  csmp::INDEX<SCALAR,NODE> key_mCO2; // mass CO2 [kg]
  csmp::INDEX<SCALAR,NODE> key_mH2O; // mass H2O [kg]
  csmp::INDEX<SCALAR,NODE> key_mNaCl; // mass NaCl [kg]
  csmp::INDEX<SCALAR,NODE> key_mNaClaq; // mass NaClaq [kg]
  csmp::INDEX<SCALAR,NODE> key_rhom; // mixture density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_lH2O; // mobility aqueous phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_lCO2; // mobility carbonic phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,MODEL> key_t; // model time [s]
  csmp::INDEX<SCALAR,NODE> key_nQM; // nodal fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_nPHS; // nodal system state [none]
  csmp::INDEX<SCALAR,NODE> key_Nn; // node number [int]
  csmp::INDEX<ARRAY,NODE> key_NTA; // non-wetting phase timing array [none]
  csmp::INDEX<SCALAR,NODE> key_sCO2_0; // old saturation carbonic phase [m3/m3]
  csmp::INDEX<ARRAY,MODEL> key_t_out; // output times [s]
  csmp::INDEX<SCALAR,ELEMENT> key_k; // permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_k_cal; // permeability calibration factor [none]
  csmp::INDEX<SCALAR,ELEMENT> key_phi; // porosity [none]
  csmp::INDEX<SCALAR,NODE> key_SwDrToImb; // previous drainage endpoint [X]
  csmp::INDEX<SCALAR,ELEMENT> key_QM0; // previous fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_pf0; // previous fluid pressure [Pa]
  csmp::INDEX<SCALAR,NODE> key_SwImbToDr; // previous imbibition endpoint [X]
  csmp::INDEX<SCALAR,NODE> key_nQM0; // previous nodal fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_rpf0; // previous reduced fluid pressure [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_psrH2O; // pseudo residual saturation aqueous phase [X]
  csmp::INDEX<SCALAR,ELEMENT> key_psrCO2; // pseudo residual saturation carbonic phase [X]
  csmp::INDEX<SCALAR,NODE> key_RAC; // rate count [none]
  csmp::INDEX<SCALAR,NODE> key_rpf; // reduced fluid pressure [Pa]
  csmp::INDEX<ARRAY,ELEMENT> key_kri_param; // relative permeability model parameters [none]
  csmp::INDEX<SCALAR,ELEMENT> key_srH2O; // residual saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_srCO2; // residual saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_RRT; // rocktype [int]
  csmp::INDEX<SCALAR,MODEL> key_TMAX; // run duration [s]
  csmp::INDEX<SCALAR,NODE> key_NaClaq; // salinity [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_NaCl; // salt [kg]
  csmp::INDEX<SCALAR,NODE> key_sH2O; // saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_sCO2; // saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_SCC; // schedule count [none]
  csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_sPV; // sector pore volume [m3]
  csmp::INDEX<SCALAR,ELEMENT> key_ssH2O; // shock saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_SYC; // synchronize count [none]
  csmp::INDEX<SCALAR,NODE> key_T; // temperature [oC]
  csmp::INDEX<TENSOR,ELEMENT> key_kk; // tensor permeability [m2]
  csmp::INDEX<TENSOR,ELEMENT> key_LT; // tensor total mobility permeability product [m2/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_Kr; // thermal conductivity [W/(m.K)]
  csmp::INDEX<SCALAR,NODE> key_KH2O; // thermal conductivity aqueous phase [W/(m.K)]
  csmp::INDEX<SCALAR,NODE> key_KCO2; // thermal conductivity carbonic phase [W/(m.K)]
  csmp::INDEX<SCALAR,ELEMENT> key_thi; // thickness [m]
  csmp::INDEX<SCALAR,NODE> key_mTot; // total mass [kg]
  csmp::INDEX<SCALAR,ELEMENT> key_lambda_t; // total mobility permeability product [m2/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_ct; // total system compressibility [1/Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_vt; // total velocity [kg/s]
  csmp::INDEX<SCALAR,NODE> key_UPC; // update count [none]
  csmp::INDEX<SCALAR,ELEMENT> key_kV; // vertical permeability [m2]
  csmp::INDEX<SCALAR,NODE> key_muH2O; // viscosity aqueous phase [Pa.s]
  csmp::INDEX<SCALAR,NODE> key_muCO2; // viscosity carbonic phase [Pa.s]

  /// keys of the variables in the database of a model; throws if a variable is missing or differs from CO2-geo-sequestration-variables.txt
  template<uint32_t dim>
  explicit VariableSet_CO2GeoSequestration( const PropertyDatabase<dim>& db )
    : key_diff( INDEX<SCALAR,ELEMENT>( db.StorageKey("CO2 diffusivity") ) )
    , key_fvPV( INDEX<SCALAR,NODE>( db.StorageKey("FV pore volume") ) )
    , key_fv_ctr( INDEX<SCALAR,NODE>( db.StorageKey("FV total rock compressibility") ) )
    , key_fv_ctm( INDEX<SCALAR,NODE>( db.StorageKey("FV total system compressibility") ) )
    , key_g( INDEX<SCALAR,MODEL>( db.StorageKey("acceleration gravity") ) )
    , key_bcp( INDEX<SCALAR,ELEMENT>( db.StorageKey("brooks corey parameter") ) )
    , key_Xbulk( INDEX<ARRAY,NODE>( db.StorageKey("bulk mass and fractions") ) )
    , key_diffpc( INDEX<SCALAR,ELEMENT>( db.StorageKey("capillary diffusivity") ) )
    , key_CFL( INDEX<SCALAR,NODE>( db.StorageKey("cfl multiplier") ) )
    , key_dsCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("change of saturation carbonic phase") ) )
    , key_H2O_comp( INDEX<ARRAY,NODE>( db.StorageKey("composition aqueous phase") ) )
    , key_CO2_comp( INDEX<ARRAY,NODE>( db.StorageKey("composition carbonic phase") ) )
    , key_cH2O( INDEX<SCALAR,NODE>( db.StorageKey("compressibility aqueous phase") ) )
    , key_cCO2( INDEX<SCALAR,NODE>( db.StorageKey("compressibility carbonic phase") ) )
    , key_cR( INDEX<SCALAR,ELEMENT>( db.StorageKey("compressibility rock") ) )
    , key_dt( INDEX<SCALAR,MODEL>( db.StorageKey("default time increment") ) )
    , key_rhoH2O( INDEX<SCALAR,NODE>( db.StorageKey("density aqueous phase") ) )
    , key_rhoCO2( INDEX<SCALAR,NODE>( db.StorageKey("density carbonic phase") ) )
    , key_dip( INDEX<VECTOR,ELEMENT>( db.StorageKey("dip vector") ) )
    , key_CO2aq( INDEX<SCALAR,NODE>( db.StorageKey("dissolved CO2") ) )
    , key_rhod( INDEX<SCALAR,ELEMENT>( db.StorageKey("dry rock density") ) )
    , key_eC( INDEX<SCALAR,ELEMENT>( db.StorageKey("electric conductivity") ) )
    , key_Ne( INDEX<SCALAR,ELEMENT>( db.StorageKey("element number") ) )
    , key_ePHS( INDEX<SCALAR,ELEMENT>( db.StorageKey("element system state") ) )
    , key_eoi( INDEX<SCALAR,MODEL>( db.StorageKey("end of injection") ) )
    , key_Qe( INDEX<SCALAR,ELEMENT>( db.StorageKey("energy source") ) )
    , key_pd( INDEX<SCALAR,ELEMENT>( db.StorageKey("entry pressure") ) )
    , key_H2Og( INDEX<SCALAR,NODE>( db.StorageKey("evaporated water") ) )
    , key_EVI( INDEX<SCALAR,NODE>( db.StorageKey("event index") ) )
    , key_dipf( INDEX<VECTOR,FACE>( db.StorageKey("face dip vector") ) )
    , key_fgt( INDEX<VECTOR,FACE>( db.StorageKey("face gravity term") ) )
    , key_flt( INDEX<VECTOR,FACE>( db.StorageKey("face total mobility permeability product") ) )
    , key_fA( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area") ) )
    , key_fn( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet normal") ) )
    , key_QM( INDEX<SCALAR,ELEMENT>( db.StorageKey("fluid mass source") ) )
    , key_pf( INDEX<SCALAR,NODE>( db.StorageKey("fluid pressure") ) )
    , key_gt( INDEX<VECTOR,ELEMENT>( db.StorageKey("gravity term") ) )
    , key_Qh( INDEX<SCALAR,ELEMENT>( db.StorageKey("heat source") ) )
    , key_IFT( INDEX<SCALAR,NODE>( db.StorageKey("interfacial tension") ) )
    , key_mCO2( INDEX<SCALAR,NODE>( db.StorageKey("mass CO2") ) )
    , key_mH2O( INDEX<SCALAR,NODE>( db.StorageKey("mass H2O") ) )
    , key_mNaCl( INDEX<SCALAR,NODE>( db.StorageKey("mass NaCl") ) )
    , key_mNaClaq( INDEX<SCALAR,NODE>( db.StorageKey("mass NaClaq") ) )
    , key_rhom( INDEX<SCALAR,NODE>( db.StorageKey("mixture density") ) )
    , key_lH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility aqueous phase") ) )
    , key_lCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility carbonic phase") ) )
    , key_t( INDEX<SCALAR,MODEL>( db.StorageKey("model time") ) )
    , key_nQM( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid mass source") ) )
    , key_nPHS( INDEX<SCALAR,NODE>( db.StorageKey("nodal system state") ) )
    , key_Nn( INDEX<SCALAR,NODE>( db.StorageKey("node number") ) )
    , key_NTA( INDEX<ARRAY,NODE>( db.StorageKey("non-wetting phase timing array") ) )
    , key_sCO2_0( INDEX<SCALAR,NODE>( db.StorageKey("old saturation carbonic phase") ) )
    , key_t_out( INDEX<ARRAY,MODEL>( db.StorageKey("output times") ) )
    , key_k( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability") ) )
    , key_k_cal( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability calibration factor") ) )
    , key_phi( INDEX<SCALAR,ELEMENT>( db.StorageKey("porosity") ) )
    , key_SwDrToImb( INDEX<SCALAR,NODE>( db.StorageKey("previous drainage endpoint") ) )
    , key_QM0( INDEX<SCALAR,ELEMENT>( db.StorageKey("previous fluid mass source") ) )
    , key_pf0( INDEX<SCALAR,NODE>( db.StorageKey("previous fluid pressure") ) )
    , key_SwImbToDr( INDEX<SCALAR,NODE>( db.StorageKey("previous imbibition endpoint") ) )
    , key_nQM0( INDEX<SCALAR,NODE>( db.StorageKey("previous nodal fluid mass source") ) )
    , key_rpf0( INDEX<SCALAR,NODE>( db.StorageKey("previous reduced fluid pressure") ) )
    , key_psrH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("pseudo residual saturation aqueous phase") ) )
    , key_psrCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("pseudo residual saturation carbonic phase") ) )
    , key_RAC( INDEX<SCALAR,NODE>( db.StorageKey("rate count") ) )
    , key_rpf( INDEX<SCALAR,NODE>( db.StorageKey("reduced fluid pressure") ) )
    , key_kri_param( INDEX<ARRAY,ELEMENT>( db.StorageKey("relative permeability model parameters") ) )
    , key_srH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation aqueous phase") ) )
    , key_srCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation carbonic phase") ) )
    , key_RRT( INDEX<SCALAR,ELEMENT>( db.StorageKey("rocktype") ) )
    , key_TMAX( INDEX<SCALAR,MODEL>( db.StorageKey("run duration") ) )
    , key_NaClaq( INDEX<SCALAR,NODE>( db.StorageKey("salinity") ) )
    , key_NaCl( INDEX<SCALAR,NODE>( db.StorageKey("salt") ) )
    , key_sH2O( INDEX<SCALAR,NODE>( db.StorageKey("saturation aqueous phase") ) )
    , key_sCO2( INDEX<SCALAR,NODE>( db.StorageKey("saturation carbonic phase") ) )
    , key_SCC( INDEX<SCALAR,NODE>( db.StorageKey("schedule count") ) )
    , key_sPV( INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( db.StorageKey("sector pore volume") ) )
    , key_ssH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("shock saturation aqueous phase") ) )
    , key_SYC( INDEX<SCALAR,NODE>( db.StorageKey("synchronize count") ) )
    , key_T( INDEX<SCALAR,NODE>( db.StorageKey("temperature") ) )
    , key_kk( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor permeability") ) )
    , key_LT( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor total mobility permeability product") ) )
    , key_Kr( INDEX<SCALAR,ELEMENT>( db.StorageKey("thermal conductivity") ) )
    , key_KH2O( INDEX<SCALAR,NODE>( db.StorageKey("thermal conductivity aqueous phase") ) )
    , key_KCO2( INDEX<SCALAR,NODE>( db.StorageKey("thermal conductivity carbonic phase") ) )
    , key_thi( INDEX<SCALAR,ELEMENT>( db.StorageKey("thickness") ) )
    , key_mTot( INDEX<SCALAR,NODE>( db.StorageKey("total mass") ) )
    , key_lambda_t( INDEX<SCALAR,ELEMENT>( db.StorageKey("total mobility permeability product") ) )
    , key_ct( INDEX<SCALAR,ELEMENT>( db.StorageKey("total system compressibility") ) )
    , key_vt( INDEX<VECTOR,ELEMENT>( db.StorageKey("total velocity") ) )
    , key_UPC( INDEX<SCALAR,NODE>( db.StorageKey("update count") ) )
    , key_kV( INDEX<SCALAR,ELEMENT>( db.StorageKey("vertical permeability") ) )
    , key_muH2O( INDEX<SCALAR,NODE>( db.StorageKey("viscosity aqueous phase") ) )
    , key_muCO2( INDEX<SCALAR,NODE>( db.StorageKey("viscosity carbonic phase") ) )
  {
    static_cast<void>( registered_ );  // the set is registered before it is used, even if initialisation is deferred
    if ( key_diff.type != SCALAR || key_diff.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'CO2 diffusivity' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fvPV.type != SCALAR || key_fvPV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'FV pore volume' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fv_ctr.type != SCALAR || key_fv_ctr.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'FV total rock compressibility' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fv_ctm.type != SCALAR || key_fv_ctm.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'FV total system compressibility' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_g.type != SCALAR || key_g.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'acceleration gravity' must be SCALAR placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_bcp.type != SCALAR || key_bcp.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'brooks corey parameter' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Xbulk.type != ARRAY || key_Xbulk.place != NODE || key_Xbulk.dataDepth != 4U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'bulk mass and fractions' must be ARRAY of length 4 placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_diffpc.type != SCALAR || key_diffpc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'capillary diffusivity' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_CFL.type != SCALAR || key_CFL.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'cfl multiplier' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_dsCO2.type != SCALAR || key_dsCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'change of saturation carbonic phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_H2O_comp.type != ARRAY || key_H2O_comp.place != NODE || key_H2O_comp.dataDepth != 3U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'composition aqueous phase' must be ARRAY of length 3 placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_CO2_comp.type != ARRAY || key_CO2_comp.place != NODE || key_CO2_comp.dataDepth != 2U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'composition carbonic phase' must be ARRAY of length 2 placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_cH2O.type != SCALAR || key_cH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'compressibility aqueous phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_cCO2.type != SCALAR || key_cCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'compressibility carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_cR.type != SCALAR || key_cR.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'compressibility rock' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_dt.type != SCALAR || key_dt.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'default time increment' must be SCALAR placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rhoH2O.type != SCALAR || key_rhoH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'density aqueous phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rhoCO2.type != SCALAR || key_rhoCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'density carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_dip.type != VECTOR || key_dip.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'dip vector' must be VECTOR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_CO2aq.type != SCALAR || key_CO2aq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'dissolved CO2' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rhod.type != SCALAR || key_rhod.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'dry rock density' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_eC.type != SCALAR || key_eC.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'electric conductivity' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Ne.type != SCALAR || key_Ne.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'element number' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_ePHS.type != SCALAR || key_ePHS.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'element system state' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_eoi.type != SCALAR || key_eoi.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'end of injection' must be SCALAR placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Qe.type != SCALAR || key_Qe.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'energy source' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_pd.type != SCALAR || key_pd.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'entry pressure' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_H2Og.type != SCALAR || key_H2Og.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'evaporated water' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_EVI.type != SCALAR || key_EVI.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'event index' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_dipf.type != VECTOR || key_dipf.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'face dip vector' must be VECTOR placed on FACE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fgt.type != VECTOR || key_fgt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'face gravity term' must be VECTOR placed on FACE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_flt.type != VECTOR || key_flt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'face total mobility permeability product' must be VECTOR placed on FACE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fA.type != SCALAR || key_fA.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'facet area' must be SCALAR placed on FACET_INTEGRATION_POINT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_fn.type != VECTOR || key_fn.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'facet normal' must be VECTOR placed on FACET_INTEGRATION_POINT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_QM.type != SCALAR || key_QM.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'fluid mass source' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_pf.type != SCALAR || key_pf.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'fluid pressure' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_gt.type != VECTOR || key_gt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'gravity term' must be VECTOR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Qh.type != SCALAR || key_Qh.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'heat source' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_IFT.type != SCALAR || key_IFT.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'interfacial tension' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_mCO2.type != SCALAR || key_mCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mass CO2' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_mH2O.type != SCALAR || key_mH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mass H2O' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_mNaCl.type != SCALAR || key_mNaCl.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mass NaCl' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_mNaClaq.type != SCALAR || key_mNaClaq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mass NaClaq' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rhom.type != SCALAR || key_rhom.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mixture density' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_lH2O.type != SCALAR || key_lH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mobility aqueous phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_lCO2.type != SCALAR || key_lCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'mobility carbonic phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_t.type != SCALAR || key_t.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'model time' must be SCALAR placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_nQM.type != SCALAR || key_nQM.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'nodal fluid mass source' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_nPHS.type != SCALAR || key_nPHS.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'nodal system state' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Nn.type != SCALAR || key_Nn.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'node number' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_NTA.type != ARRAY || key_NTA.place != NODE || key_NTA.dataDepth != 7U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'non-wetting phase timing array' must be ARRAY of length 7 placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_sCO2_0.type != SCALAR || key_sCO2_0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'old saturation carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_t_out.type != ARRAY || key_t_out.place != MODEL || key_t_out.dataDepth != 1000U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'output times' must be ARRAY of length 1000 placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_k.type != SCALAR || key_k.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'permeability' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_k_cal.type != SCALAR || key_k_cal.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'permeability calibration factor' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_phi.type != SCALAR || key_phi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'porosity' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_SwDrToImb.type != SCALAR || key_SwDrToImb.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous drainage endpoint' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_QM0.type != SCALAR || key_QM0.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous fluid mass source' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_pf0.type != SCALAR || key_pf0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous fluid pressure' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_SwImbToDr.type != SCALAR || key_SwImbToDr.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous imbibition endpoint' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_nQM0.type != SCALAR || key_nQM0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous nodal fluid mass source' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rpf0.type != SCALAR || key_rpf0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'previous reduced fluid pressure' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_psrH2O.type != SCALAR || key_psrH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'pseudo residual saturation aqueous phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_psrCO2.type != SCALAR || key_psrCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'pseudo residual saturation carbonic phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_RAC.type != SCALAR || key_RAC.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'rate count' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_rpf.type != SCALAR || key_rpf.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'reduced fluid pressure' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_kri_param.type != ARRAY || key_kri_param.place != ELEMENT || key_kri_param.dataDepth != 8U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'relative permeability model parameters' must be ARRAY of length 8 placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_srH2O.type != SCALAR || key_srH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'residual saturation aqueous phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_srCO2.type != SCALAR || key_srCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'residual saturation carbonic phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_RRT.type != SCALAR || key_RRT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'rocktype' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_TMAX.type != SCALAR || key_TMAX.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'run duration' must be SCALAR placed on MODEL (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_NaClaq.type != SCALAR || key_NaClaq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'salinity' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_NaCl.type != SCALAR || key_NaCl.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'salt' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_sH2O.type != SCALAR || key_sH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'saturation aqueous phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_sCO2.type != SCALAR || key_sCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'saturation carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_SCC.type != SCALAR || key_SCC.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'schedule count' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_sPV.type != SCALAR || key_sPV.place != SECTOR_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'sector pore volume' must be SCALAR placed on SECTOR_INTEGRATION_POINT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_ssH2O.type != SCALAR || key_ssH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'shock saturation aqueous phase' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_SYC.type != SCALAR || key_SYC.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'synchronize count' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_T.type != SCALAR || key_T.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'temperature' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_kk.type != TENSOR || key_kk.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'tensor permeability' must be TENSOR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_LT.type != TENSOR || key_LT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'tensor total mobility permeability product' must be TENSOR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_Kr.type != SCALAR || key_Kr.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'thermal conductivity' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_KH2O.type != SCALAR || key_KH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'thermal conductivity aqueous phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_KCO2.type != SCALAR || key_KCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'thermal conductivity carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_thi.type != SCALAR || key_thi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'thickness' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_mTot.type != SCALAR || key_mTot.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'total mass' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_lambda_t.type != SCALAR || key_lambda_t.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'total mobility permeability product' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_ct.type != SCALAR || key_ct.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'total system compressibility' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_vt.type != VECTOR || key_vt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'total velocity' must be VECTOR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_UPC.type != SCALAR || key_UPC.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'update count' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_kV.type != SCALAR || key_kV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'vertical permeability' must be SCALAR placed on ELEMENT (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_muH2O.type != SCALAR || key_muH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'viscosity aqueous phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
    if ( key_muCO2.type != SCALAR || key_muCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestration::VariableSet_CO2GeoSequestration:",
        "variable 'viscosity carbonic phase' must be SCALAR placed on NODE (as in CO2-geo-sequestration-variables.txt)" );
  }

  /// registers the names of the variables of this set, so that PropertyDatabase::DeleteProperty() refuses to delete them
  static inline const bool registered_{ csmp::RegisterVariableSet( "VariableSet_CO2GeoSequestration", {
      "CO2 diffusivity",
      "FV pore volume",
      "FV total rock compressibility",
      "FV total system compressibility",
      "acceleration gravity",
      "brooks corey parameter",
      "bulk mass and fractions",
      "capillary diffusivity",
      "cfl multiplier",
      "change of saturation carbonic phase",
      "composition aqueous phase",
      "composition carbonic phase",
      "compressibility aqueous phase",
      "compressibility carbonic phase",
      "compressibility rock",
      "default time increment",
      "density aqueous phase",
      "density carbonic phase",
      "dip vector",
      "dissolved CO2",
      "dry rock density",
      "electric conductivity",
      "element number",
      "element system state",
      "end of injection",
      "energy source",
      "entry pressure",
      "evaporated water",
      "event index",
      "face dip vector",
      "face gravity term",
      "face total mobility permeability product",
      "facet area",
      "facet normal",
      "fluid mass source",
      "fluid pressure",
      "gravity term",
      "heat source",
      "interfacial tension",
      "mass CO2",
      "mass H2O",
      "mass NaCl",
      "mass NaClaq",
      "mixture density",
      "mobility aqueous phase",
      "mobility carbonic phase",
      "model time",
      "nodal fluid mass source",
      "nodal system state",
      "node number",
      "non-wetting phase timing array",
      "old saturation carbonic phase",
      "output times",
      "permeability",
      "permeability calibration factor",
      "porosity",
      "previous drainage endpoint",
      "previous fluid mass source",
      "previous fluid pressure",
      "previous imbibition endpoint",
      "previous nodal fluid mass source",
      "previous reduced fluid pressure",
      "pseudo residual saturation aqueous phase",
      "pseudo residual saturation carbonic phase",
      "rate count",
      "reduced fluid pressure",
      "relative permeability model parameters",
      "residual saturation aqueous phase",
      "residual saturation carbonic phase",
      "rocktype",
      "run duration",
      "salinity",
      "salt",
      "saturation aqueous phase",
      "saturation carbonic phase",
      "schedule count",
      "sector pore volume",
      "shock saturation aqueous phase",
      "synchronize count",
      "temperature",
      "tensor permeability",
      "tensor total mobility permeability product",
      "thermal conductivity",
      "thermal conductivity aqueous phase",
      "thermal conductivity carbonic phase",
      "thickness",
      "total mass",
      "total mobility permeability product",
      "total system compressibility",
      "total velocity",
      "update count",
      "vertical permeability",
      "viscosity aqueous phase",
      "viscosity carbonic phase" } ) };
};

} } // end namespace csmp::variables

#endif // CSMP_VARIABLESET_CO2GEOSEQUESTRATION_H
