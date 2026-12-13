// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLESET_CO2GEOSEQUESTRATIONFULLMULTIPHYSICS_H
#define CSMP_VARIABLESET_CO2GEOSEQUESTRATIONFULLMULTIPHYSICS_H

/**
@file VariableSet_CO2GeoSequestrationFullMultiphysics.h
@brief Variable set VariableSet_CO2GeoSequestrationFullMultiphysics: compile-time keys of the variables in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt

Written by PropertyDatabase::WriteVariableSetToHeaderFile() from the variable file VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt,
which is the single source of truth of this set. DO NOT EDIT: change the variable file and regenerate
(VariableSetHeaders_Test fails while the two differ and writes the regenerated header).
*/

#include "Index.h"
#include "Exception.h"
#include "PropertyDatabase.h"

namespace csmp { namespace variables {

struct VariableSet_CO2GeoSequestrationFullMultiphysics {

  // chemistry
  csmp::INDEX<ARRAY,NODE> key_Xbulk; // bulk mass and fractions [none]
  csmp::INDEX<ARRAY,NODE> key_H2O_comp; // composition aqueous phase [Xmass]
  csmp::INDEX<ARRAY,NODE> key_CO2_comp; // composition carbonic phase [Ymass]
  csmp::INDEX<SCALAR,NODE> key_NaCl; // salt [m3/m3]

  // fluid properties
  csmp::INDEX<SCALAR,NODE> key_cH2O; // compressibility aqueous phase [1/Pa]
  csmp::INDEX<SCALAR,NODE> key_cCO2; // compressibility carbonic phase [1/Pa]
  csmp::INDEX<SCALAR,NODE> key_rhoH2O; // density aqueous phase [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_rhoCO2; // density carbonic phase [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_IFT; // interfacial tension [N/m]
  csmp::INDEX<SCALAR,NODE> key_rhom; // mixture density [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_muH2O; // viscosity aqueous phase [Pa.s]
  csmp::INDEX<SCALAR,NODE> key_muCO2; // viscosity carbonic phase [Pa.s]

  // geophysics
  csmp::INDEX<SCALAR,ELEMENT> key_eC; // electric conductivity [S/m]

  // heat flow
  csmp::INDEX<SCALAR,NODE> key_KH2O; // thermal conductivity aqueous phase [W/(m.K)]

  // heat transfer
  csmp::INDEX<SCALAR,ELEMENT> key_Qe; // energy source [W/m3]
  csmp::INDEX<SCALAR,NODE> key_T; // temperature [oC]
  csmp::INDEX<SCALAR,ELEMENT> key_Kr; // thermal conductivity [W/(m.K)]
  csmp::INDEX<SCALAR,NODE> key_KCO2; // thermal conductivity carbonic phase [W/(m.K)]

  // mechanics
  csmp::INDEX<SCALAR,ELEMENT> key_Bio; // Biot alpha [none]
  csmp::INDEX<SCALAR,ELEMENT> key_BioT; // Biot term [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_nu; // Poissons ratio [X]
  csmp::INDEX<SCALAR,ELEMENT> key_E; // Youngs modulus [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_rhob; // bulk density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_coh; // cohesion [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_cR; // compressibility rock [1/Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_dil; // dilatation [none]
  csmp::INDEX<VECTOR,NODE> key_displ; // displacement [m]
  csmp::INDEX<SCALAR,ELEMENT> key_rhod; // dry rock density [kg/m3]
  csmp::INDEX<SCALAR,REGION> key_Se; // effective stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT_INTEGRATION_POINT> key_fail; // failure [binary]
  csmp::INDEX<VECTOR,NODE> key_F; // force [kgm/s2]
  csmp::INDEX<SCALAR,ELEMENT> key_frica; // friction angle [deg]
  csmp::INDEX<SCALAR,ELEMENT> key_SSmax; // max shear stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_Smean; // mean stress [Pa]
  csmp::INDEX<SCALAR,FACE> key_Sn; // normal stress [Pa]
  csmp::INDEX<SCALAR,NODE> key_op; // overburden pressure [Pa]
  csmp::INDEX<SCALAR,MODEL> key_Sv; // overburden stress [Pa]
  csmp::INDEX<VECTOR,FACE> key_Ss; // shear stress [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig1; // sigma1 [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig2; // sigma2 [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig3; // sigma3 [Pa]
  csmp::INDEX<TENSOR,ELEMENT> key_e; // strain [none]
  csmp::INDEX<TENSOR,ELEMENT> key_S; // stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_Sy; // stress-y [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_dV; // volume change [m3]

  // multiphase flow
  csmp::INDEX<SCALAR,ELEMENT> key_diff; // CO2 diffusivity [m2/Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_rhoH2Obc; // barycenter aqueous phase density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_muH2Obc; // barycenter aqueous phase viscosity [Pa.s]
  csmp::INDEX<SCALAR,ELEMENT> key_rhoCO2bc; // barycenter carbonic phase density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_muCO2bc; // barycenter carbonic phase viscosity [Pa.s]
  csmp::INDEX<SCALAR,ELEMENT> key_bcp; // brooks corey parameter [none]
  csmp::INDEX<SCALAR,ELEMENT> key_diffpc; // capillary diffusivity [m2/Pa]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_FCAP; // capillary flux CO2 density area product [kg]
  csmp::INDEX<SCALAR,ELEMENT> key_dsCO2; // change of saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_ePHS; // element system state [none]
  csmp::INDEX<SCALAR,ELEMENT> key_pd; // entry pressure [Pa]
  csmp::INDEX<VECTOR,FACE> key_fgt; // face gravity term [N/m]
  csmp::INDEX<VECTOR,FACE> key_flt; // face total mobility permeability product [1/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_QM; // fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_pf; // fluid pressure [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_QV; // fluid volume source [m3/(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_fb; // flux balance [m3]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_FGRAV; // gravitational CO2 flux density area product [kg]
  csmp::INDEX<VECTOR,ELEMENT> key_Fg; // gravity force [kgm/s2]
  csmp::INDEX<VECTOR,ELEMENT> key_gt; // gravity term [N/m]
  csmp::INDEX<SCALAR,NODE> key_mum; // mixture viscosity [Pa.s]
  csmp::INDEX<SCALAR,ELEMENT> key_lH2O; // mobility aqueous phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_lCO2; // mobility carbonic phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,MODEL> key_t; // model time [s]
  csmp::INDEX<SCALAR,NODE> key_nQM; // nodal fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_nQV; // nodal fluid volume source [m3/(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_nPHS; // nodal system state [none]
  csmp::INDEX<SCALAR,NODE> key_sCO2_0; // old saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_SwDrToImb; // previous drainage endpoint [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_SwImbToDr; // previous imbibition endpoint [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_psrH2O; // pseudo residual saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_psrCO2; // pseudo residual saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_rpf; // reduced fluid pressure [Pa]
  csmp::INDEX<ARRAY,ELEMENT> key_kri_param; // relative permeability model parameters [none]
  csmp::INDEX<SCALAR,ELEMENT> key_srH2O; // residual saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_srCO2; // residual saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_sH2O; // saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_sCO2; // saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_ssH2O; // shock saturation aqueous phase [m3/m3]
  csmp::INDEX<TENSOR,ELEMENT> key_LT; // tensor total mobility permeability product [m2/(Pa.s)]
  csmp::INDEX<SCALAR,NODE> key_TDS; // total dissolved solids [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_lambda_t; // total mobility permeability product [m2/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_ct; // total system compressibility [1/Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_vt; // total velocity [m/s]
  csmp::INDEX<SCALAR,ELEMENT> key_kV; // vertical permeability [m2]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_FVISC; // viscous flux density area product [kg]
  csmp::INDEX<SCALAR,ELEMENT> key_qf; // volume flux [m3/s]

  // numeric modelling
  csmp::INDEX<SCALAR,NODE> key_fvPV; // FV pore volume [m3]
  csmp::INDEX<SCALAR,MODEL> key_dt; // default time increment [s]
  csmp::INDEX<VECTOR,ELEMENT> key_dip; // dip vector [none]
  csmp::INDEX<SCALAR,ELEMENT> key_Ne; // element number [none]
  csmp::INDEX<SCALAR,MODEL> key_eoi; // end of injection [secs]
  csmp::INDEX<VECTOR,FACE> key_dipf; // face dip vector [none]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA; // facet area [m2]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_qfCO2; // facet flux carbonic phase [m3/s]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; // facet normal [none]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_qft; // facet total flux [m3/s]
  csmp::INDEX<SCALAR,NODE> key_Nn; // node number [int]
  csmp::INDEX<ARRAY,MODEL> key_t_out; // output times [s]
  csmp::INDEX<SCALAR,ELEMENT> key_QM0; // previous fluid mass source [kg/(kg.s)]
  csmp::INDEX<SCALAR,NODE> key_pf0; // previous fluid pressure [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_QV0; // previous fluid volume source [m3(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_nQV0; // previous nodal fluid volume source [m3(m3.s)]
  csmp::INDEX<SCALAR,MODEL> key_TMAX; // run duration [s]
  csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_sPV; // sector pore volume [m3]
  csmp::INDEX<SCALAR,ELEMENT> key_thi; // thickness [m]
  csmp::INDEX<SCALAR,ELEMENT> key_V; // volume [m3]

  // output
  csmp::INDEX<SCALAR,NODE> key_CO2aq; // dissolved CO2 [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_H2Og; // evaporated water [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_mCO2; // mass CO2 [kg]
  csmp::INDEX<SCALAR,NODE> key_mH2O; // mass H2O [kg]
  csmp::INDEX<SCALAR,NODE> key_mNaClaq; // mass NaClaq [kg]
  csmp::INDEX<SCALAR,NODE> key_mNaClsd; // mass NaClsd [kg]
  csmp::INDEX<SCALAR,NODE> key_NaClaq; // salinity [kg/m3]

  // physical constants
  csmp::INDEX<SCALAR,MODEL> key_g; // acceleration gravity [m/s2]

  // property modelling
  csmp::INDEX<SCALAR,ELEMENT> key_kFbr; // fault breccia permeability [m2]
  csmp::INDEX<SCALAR,REGION> key_Fs; // fault size [m]
  csmp::INDEX<SCALAR,ELEMENT> key_kf; // fracture permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_k; // permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_k_cal; // permeability calibration factor [none]
  csmp::INDEX<SCALAR,ELEMENT> key_phi; // porosity [none]
  csmp::INDEX<SCALAR,ELEMENT> key_RRT; // rocktype [int]
  csmp::INDEX<SCALAR,REGION> key_AS; // slip patch area [m2]
  csmp::INDEX<TENSOR,ELEMENT> key_kk; // tensor permeability [m2]

  /// keys of the variables in the database of a model; throws if a variable is missing or differs from VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt
  template<uint32_t dim>
  explicit VariableSet_CO2GeoSequestrationFullMultiphysics( const PropertyDatabase<dim>& db )
    : key_Xbulk( INDEX<ARRAY,NODE>( db.StorageKey("bulk mass and fractions") ) )
    , key_H2O_comp( INDEX<ARRAY,NODE>( db.StorageKey("composition aqueous phase") ) )
    , key_CO2_comp( INDEX<ARRAY,NODE>( db.StorageKey("composition carbonic phase") ) )
    , key_NaCl( INDEX<SCALAR,NODE>( db.StorageKey("salt") ) )
    , key_cH2O( INDEX<SCALAR,NODE>( db.StorageKey("compressibility aqueous phase") ) )
    , key_cCO2( INDEX<SCALAR,NODE>( db.StorageKey("compressibility carbonic phase") ) )
    , key_rhoH2O( INDEX<SCALAR,NODE>( db.StorageKey("density aqueous phase") ) )
    , key_rhoCO2( INDEX<SCALAR,NODE>( db.StorageKey("density carbonic phase") ) )
    , key_IFT( INDEX<SCALAR,NODE>( db.StorageKey("interfacial tension") ) )
    , key_rhom( INDEX<SCALAR,NODE>( db.StorageKey("mixture density") ) )
    , key_muH2O( INDEX<SCALAR,NODE>( db.StorageKey("viscosity aqueous phase") ) )
    , key_muCO2( INDEX<SCALAR,NODE>( db.StorageKey("viscosity carbonic phase") ) )
    , key_eC( INDEX<SCALAR,ELEMENT>( db.StorageKey("electric conductivity") ) )
    , key_KH2O( INDEX<SCALAR,NODE>( db.StorageKey("thermal conductivity aqueous phase") ) )
    , key_Qe( INDEX<SCALAR,ELEMENT>( db.StorageKey("energy source") ) )
    , key_T( INDEX<SCALAR,NODE>( db.StorageKey("temperature") ) )
    , key_Kr( INDEX<SCALAR,ELEMENT>( db.StorageKey("thermal conductivity") ) )
    , key_KCO2( INDEX<SCALAR,NODE>( db.StorageKey("thermal conductivity carbonic phase") ) )
    , key_Bio( INDEX<SCALAR,ELEMENT>( db.StorageKey("Biot alpha") ) )
    , key_BioT( INDEX<SCALAR,ELEMENT>( db.StorageKey("Biot term") ) )
    , key_nu( INDEX<SCALAR,ELEMENT>( db.StorageKey("Poissons ratio") ) )
    , key_E( INDEX<SCALAR,ELEMENT>( db.StorageKey("Youngs modulus") ) )
    , key_rhob( INDEX<SCALAR,ELEMENT>( db.StorageKey("bulk density") ) )
    , key_coh( INDEX<SCALAR,ELEMENT>( db.StorageKey("cohesion") ) )
    , key_cR( INDEX<SCALAR,ELEMENT>( db.StorageKey("compressibility rock") ) )
    , key_dil( INDEX<SCALAR,ELEMENT>( db.StorageKey("dilatation") ) )
    , key_displ( INDEX<VECTOR,NODE>( db.StorageKey("displacement") ) )
    , key_rhod( INDEX<SCALAR,ELEMENT>( db.StorageKey("dry rock density") ) )
    , key_Se( INDEX<SCALAR,REGION>( db.StorageKey("effective stress") ) )
    , key_fail( INDEX<SCALAR,ELEMENT_INTEGRATION_POINT>( db.StorageKey("failure") ) )
    , key_F( INDEX<VECTOR,NODE>( db.StorageKey("force") ) )
    , key_frica( INDEX<SCALAR,ELEMENT>( db.StorageKey("friction angle") ) )
    , key_SSmax( INDEX<SCALAR,ELEMENT>( db.StorageKey("max shear stress") ) )
    , key_Smean( INDEX<SCALAR,ELEMENT>( db.StorageKey("mean stress") ) )
    , key_Sn( INDEX<SCALAR,FACE>( db.StorageKey("normal stress") ) )
    , key_op( INDEX<SCALAR,NODE>( db.StorageKey("overburden pressure") ) )
    , key_Sv( INDEX<SCALAR,MODEL>( db.StorageKey("overburden stress") ) )
    , key_Ss( INDEX<VECTOR,FACE>( db.StorageKey("shear stress") ) )
    , key_sig1( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma1") ) )
    , key_sig2( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma2") ) )
    , key_sig3( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma3") ) )
    , key_e( INDEX<TENSOR,ELEMENT>( db.StorageKey("strain") ) )
    , key_S( INDEX<TENSOR,ELEMENT>( db.StorageKey("stress") ) )
    , key_Sy( INDEX<SCALAR,ELEMENT>( db.StorageKey("stress-y") ) )
    , key_dV( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume change") ) )
    , key_diff( INDEX<SCALAR,ELEMENT>( db.StorageKey("CO2 diffusivity") ) )
    , key_rhoH2Obc( INDEX<SCALAR,ELEMENT>( db.StorageKey("barycenter aqueous phase density") ) )
    , key_muH2Obc( INDEX<SCALAR,ELEMENT>( db.StorageKey("barycenter aqueous phase viscosity") ) )
    , key_rhoCO2bc( INDEX<SCALAR,ELEMENT>( db.StorageKey("barycenter carbonic phase density") ) )
    , key_muCO2bc( INDEX<SCALAR,ELEMENT>( db.StorageKey("barycenter carbonic phase viscosity") ) )
    , key_bcp( INDEX<SCALAR,ELEMENT>( db.StorageKey("brooks corey parameter") ) )
    , key_diffpc( INDEX<SCALAR,ELEMENT>( db.StorageKey("capillary diffusivity") ) )
    , key_FCAP( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("capillary flux CO2 density area product") ) )
    , key_dsCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("change of saturation carbonic phase") ) )
    , key_ePHS( INDEX<SCALAR,ELEMENT>( db.StorageKey("element system state") ) )
    , key_pd( INDEX<SCALAR,ELEMENT>( db.StorageKey("entry pressure") ) )
    , key_fgt( INDEX<VECTOR,FACE>( db.StorageKey("face gravity term") ) )
    , key_flt( INDEX<VECTOR,FACE>( db.StorageKey("face total mobility permeability product") ) )
    , key_QM( INDEX<SCALAR,ELEMENT>( db.StorageKey("fluid mass source") ) )
    , key_pf( INDEX<SCALAR,NODE>( db.StorageKey("fluid pressure") ) )
    , key_QV( INDEX<SCALAR,ELEMENT>( db.StorageKey("fluid volume source") ) )
    , key_fb( INDEX<SCALAR,NODE>( db.StorageKey("flux balance") ) )
    , key_FGRAV( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("gravitational CO2 flux density area product") ) )
    , key_Fg( INDEX<VECTOR,ELEMENT>( db.StorageKey("gravity force") ) )
    , key_gt( INDEX<VECTOR,ELEMENT>( db.StorageKey("gravity term") ) )
    , key_mum( INDEX<SCALAR,NODE>( db.StorageKey("mixture viscosity") ) )
    , key_lH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility aqueous phase") ) )
    , key_lCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility carbonic phase") ) )
    , key_t( INDEX<SCALAR,MODEL>( db.StorageKey("model time") ) )
    , key_nQM( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid mass source") ) )
    , key_nQV( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid volume source") ) )
    , key_nPHS( INDEX<SCALAR,NODE>( db.StorageKey("nodal system state") ) )
    , key_sCO2_0( INDEX<SCALAR,NODE>( db.StorageKey("old saturation carbonic phase") ) )
    , key_SwDrToImb( INDEX<SCALAR,NODE>( db.StorageKey("previous drainage endpoint") ) )
    , key_SwImbToDr( INDEX<SCALAR,NODE>( db.StorageKey("previous imbibition endpoint") ) )
    , key_psrH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("pseudo residual saturation aqueous phase") ) )
    , key_psrCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("pseudo residual saturation carbonic phase") ) )
    , key_rpf( INDEX<SCALAR,NODE>( db.StorageKey("reduced fluid pressure") ) )
    , key_kri_param( INDEX<ARRAY,ELEMENT>( db.StorageKey("relative permeability model parameters") ) )
    , key_srH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation aqueous phase") ) )
    , key_srCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation carbonic phase") ) )
    , key_sH2O( INDEX<SCALAR,NODE>( db.StorageKey("saturation aqueous phase") ) )
    , key_sCO2( INDEX<SCALAR,NODE>( db.StorageKey("saturation carbonic phase") ) )
    , key_ssH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("shock saturation aqueous phase") ) )
    , key_LT( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor total mobility permeability product") ) )
    , key_TDS( INDEX<SCALAR,NODE>( db.StorageKey("total dissolved solids") ) )
    , key_lambda_t( INDEX<SCALAR,ELEMENT>( db.StorageKey("total mobility permeability product") ) )
    , key_ct( INDEX<SCALAR,ELEMENT>( db.StorageKey("total system compressibility") ) )
    , key_vt( INDEX<VECTOR,ELEMENT>( db.StorageKey("total velocity") ) )
    , key_kV( INDEX<SCALAR,ELEMENT>( db.StorageKey("vertical permeability") ) )
    , key_FVISC( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("viscous flux density area product") ) )
    , key_qf( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume flux") ) )
    , key_fvPV( INDEX<SCALAR,NODE>( db.StorageKey("FV pore volume") ) )
    , key_dt( INDEX<SCALAR,MODEL>( db.StorageKey("default time increment") ) )
    , key_dip( INDEX<VECTOR,ELEMENT>( db.StorageKey("dip vector") ) )
    , key_Ne( INDEX<SCALAR,ELEMENT>( db.StorageKey("element number") ) )
    , key_eoi( INDEX<SCALAR,MODEL>( db.StorageKey("end of injection") ) )
    , key_dipf( INDEX<VECTOR,FACE>( db.StorageKey("face dip vector") ) )
    , key_fA( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area") ) )
    , key_qfCO2( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux carbonic phase") ) )
    , key_fn( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet normal") ) )
    , key_qft( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet total flux") ) )
    , key_Nn( INDEX<SCALAR,NODE>( db.StorageKey("node number") ) )
    , key_t_out( INDEX<ARRAY,MODEL>( db.StorageKey("output times") ) )
    , key_QM0( INDEX<SCALAR,ELEMENT>( db.StorageKey("previous fluid mass source") ) )
    , key_pf0( INDEX<SCALAR,NODE>( db.StorageKey("previous fluid pressure") ) )
    , key_QV0( INDEX<SCALAR,ELEMENT>( db.StorageKey("previous fluid volume source") ) )
    , key_nQV0( INDEX<SCALAR,NODE>( db.StorageKey("previous nodal fluid volume source") ) )
    , key_TMAX( INDEX<SCALAR,MODEL>( db.StorageKey("run duration") ) )
    , key_sPV( INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( db.StorageKey("sector pore volume") ) )
    , key_thi( INDEX<SCALAR,ELEMENT>( db.StorageKey("thickness") ) )
    , key_V( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume") ) )
    , key_CO2aq( INDEX<SCALAR,NODE>( db.StorageKey("dissolved CO2") ) )
    , key_H2Og( INDEX<SCALAR,NODE>( db.StorageKey("evaporated water") ) )
    , key_mCO2( INDEX<SCALAR,NODE>( db.StorageKey("mass CO2") ) )
    , key_mH2O( INDEX<SCALAR,NODE>( db.StorageKey("mass H2O") ) )
    , key_mNaClaq( INDEX<SCALAR,NODE>( db.StorageKey("mass NaClaq") ) )
    , key_mNaClsd( INDEX<SCALAR,NODE>( db.StorageKey("mass NaClsd") ) )
    , key_NaClaq( INDEX<SCALAR,NODE>( db.StorageKey("salinity") ) )
    , key_g( INDEX<SCALAR,MODEL>( db.StorageKey("acceleration gravity") ) )
    , key_kFbr( INDEX<SCALAR,ELEMENT>( db.StorageKey("fault breccia permeability") ) )
    , key_Fs( INDEX<SCALAR,REGION>( db.StorageKey("fault size") ) )
    , key_kf( INDEX<SCALAR,ELEMENT>( db.StorageKey("fracture permeability") ) )
    , key_k( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability") ) )
    , key_k_cal( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability calibration factor") ) )
    , key_phi( INDEX<SCALAR,ELEMENT>( db.StorageKey("porosity") ) )
    , key_RRT( INDEX<SCALAR,ELEMENT>( db.StorageKey("rocktype") ) )
    , key_AS( INDEX<SCALAR,REGION>( db.StorageKey("slip patch area") ) )
    , key_kk( INDEX<TENSOR,ELEMENT>( db.StorageKey("tensor permeability") ) )
  {
    static_cast<void>( registered_ );  // the set is registered before it is used, even if initialisation is deferred
    if ( key_Xbulk.type != ARRAY || key_Xbulk.place != NODE || key_Xbulk.dataDepth != 4U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'bulk mass and fractions' must be ARRAY of length 4 placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_H2O_comp.type != ARRAY || key_H2O_comp.place != NODE || key_H2O_comp.dataDepth != 3U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'composition aqueous phase' must be ARRAY of length 3 placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_CO2_comp.type != ARRAY || key_CO2_comp.place != NODE || key_CO2_comp.dataDepth != 2U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'composition carbonic phase' must be ARRAY of length 2 placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_NaCl.type != SCALAR || key_NaCl.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'salt' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_cH2O.type != SCALAR || key_cH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'compressibility aqueous phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_cCO2.type != SCALAR || key_cCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'compressibility carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhoH2O.type != SCALAR || key_rhoH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'density aqueous phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhoCO2.type != SCALAR || key_rhoCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'density carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_IFT.type != SCALAR || key_IFT.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'interfacial tension' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhom.type != SCALAR || key_rhom.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mixture density' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_muH2O.type != SCALAR || key_muH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'viscosity aqueous phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_muCO2.type != SCALAR || key_muCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'viscosity carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_eC.type != SCALAR || key_eC.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'electric conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_KH2O.type != SCALAR || key_KH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'thermal conductivity aqueous phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Qe.type != SCALAR || key_Qe.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'energy source' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_T.type != SCALAR || key_T.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'temperature' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Kr.type != SCALAR || key_Kr.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'thermal conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_KCO2.type != SCALAR || key_KCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'thermal conductivity carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Bio.type != SCALAR || key_Bio.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'Biot alpha' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_BioT.type != SCALAR || key_BioT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'Biot term' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_nu.type != SCALAR || key_nu.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'Poissons ratio' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_E.type != SCALAR || key_E.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'Youngs modulus' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhob.type != SCALAR || key_rhob.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'bulk density' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_coh.type != SCALAR || key_coh.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'cohesion' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_cR.type != SCALAR || key_cR.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'compressibility rock' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dil.type != SCALAR || key_dil.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'dilatation' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_displ.type != VECTOR || key_displ.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'displacement' must be VECTOR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhod.type != SCALAR || key_rhod.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'dry rock density' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Se.type != SCALAR || key_Se.place != REGION )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'effective stress' must be SCALAR placed on REGION (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fail.type != SCALAR || key_fail.place != ELEMENT_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'failure' must be SCALAR placed on ELEMENT_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_F.type != VECTOR || key_F.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'force' must be VECTOR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_frica.type != SCALAR || key_frica.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'friction angle' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_SSmax.type != SCALAR || key_SSmax.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'max shear stress' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Smean.type != SCALAR || key_Smean.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mean stress' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Sn.type != SCALAR || key_Sn.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'normal stress' must be SCALAR placed on FACE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_op.type != SCALAR || key_op.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'overburden pressure' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Sv.type != SCALAR || key_Sv.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'overburden stress' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Ss.type != VECTOR || key_Ss.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'shear stress' must be VECTOR placed on FACE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sig1.type != VECTOR || key_sig1.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'sigma1' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sig2.type != VECTOR || key_sig2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'sigma2' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sig3.type != VECTOR || key_sig3.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'sigma3' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_e.type != TENSOR || key_e.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'strain' must be TENSOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_S.type != TENSOR || key_S.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'stress' must be TENSOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Sy.type != SCALAR || key_Sy.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'stress-y' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dV.type != SCALAR || key_dV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'volume change' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_diff.type != SCALAR || key_diff.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'CO2 diffusivity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhoH2Obc.type != SCALAR || key_rhoH2Obc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'barycenter aqueous phase density' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_muH2Obc.type != SCALAR || key_muH2Obc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'barycenter aqueous phase viscosity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rhoCO2bc.type != SCALAR || key_rhoCO2bc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'barycenter carbonic phase density' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_muCO2bc.type != SCALAR || key_muCO2bc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'barycenter carbonic phase viscosity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_bcp.type != SCALAR || key_bcp.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'brooks corey parameter' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_diffpc.type != SCALAR || key_diffpc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'capillary diffusivity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_FCAP.type != SCALAR || key_FCAP.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'capillary flux CO2 density area product' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dsCO2.type != SCALAR || key_dsCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'change of saturation carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_ePHS.type != SCALAR || key_ePHS.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'element system state' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_pd.type != SCALAR || key_pd.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'entry pressure' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fgt.type != VECTOR || key_fgt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'face gravity term' must be VECTOR placed on FACE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_flt.type != VECTOR || key_flt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'face total mobility permeability product' must be VECTOR placed on FACE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_QM.type != SCALAR || key_QM.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fluid mass source' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_pf.type != SCALAR || key_pf.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fluid pressure' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_QV.type != SCALAR || key_QV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fluid volume source' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fb.type != SCALAR || key_fb.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'flux balance' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_FGRAV.type != SCALAR || key_FGRAV.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'gravitational CO2 flux density area product' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Fg.type != VECTOR || key_Fg.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'gravity force' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_gt.type != VECTOR || key_gt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'gravity term' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_mum.type != SCALAR || key_mum.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mixture viscosity' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_lH2O.type != SCALAR || key_lH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mobility aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_lCO2.type != SCALAR || key_lCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mobility carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_t.type != SCALAR || key_t.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'model time' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_nQM.type != SCALAR || key_nQM.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'nodal fluid mass source' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_nQV.type != SCALAR || key_nQV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_nPHS.type != SCALAR || key_nPHS.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'nodal system state' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sCO2_0.type != SCALAR || key_sCO2_0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'old saturation carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_SwDrToImb.type != SCALAR || key_SwDrToImb.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous drainage endpoint' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_SwImbToDr.type != SCALAR || key_SwImbToDr.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous imbibition endpoint' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_psrH2O.type != SCALAR || key_psrH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'pseudo residual saturation aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_psrCO2.type != SCALAR || key_psrCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'pseudo residual saturation carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_rpf.type != SCALAR || key_rpf.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'reduced fluid pressure' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_kri_param.type != ARRAY || key_kri_param.place != ELEMENT || key_kri_param.dataDepth != 8U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'relative permeability model parameters' must be ARRAY of length 8 placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_srH2O.type != SCALAR || key_srH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'residual saturation aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_srCO2.type != SCALAR || key_srCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'residual saturation carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sH2O.type != SCALAR || key_sH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'saturation aqueous phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sCO2.type != SCALAR || key_sCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'saturation carbonic phase' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_ssH2O.type != SCALAR || key_ssH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'shock saturation aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_LT.type != TENSOR || key_LT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'tensor total mobility permeability product' must be TENSOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_TDS.type != SCALAR || key_TDS.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'total dissolved solids' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_lambda_t.type != SCALAR || key_lambda_t.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'total mobility permeability product' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_ct.type != SCALAR || key_ct.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'total system compressibility' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_vt.type != VECTOR || key_vt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'total velocity' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_kV.type != SCALAR || key_kV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'vertical permeability' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_FVISC.type != SCALAR || key_FVISC.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'viscous flux density area product' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_qf.type != SCALAR || key_qf.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'volume flux' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fvPV.type != SCALAR || key_fvPV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'FV pore volume' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dt.type != SCALAR || key_dt.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'default time increment' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dip.type != VECTOR || key_dip.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'dip vector' must be VECTOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Ne.type != SCALAR || key_Ne.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'element number' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_eoi.type != SCALAR || key_eoi.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'end of injection' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_dipf.type != VECTOR || key_dipf.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'face dip vector' must be VECTOR placed on FACE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fA.type != SCALAR || key_fA.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'facet area' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_qfCO2.type != SCALAR || key_qfCO2.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'facet flux carbonic phase' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_fn.type != VECTOR || key_fn.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'facet normal' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_qft.type != SCALAR || key_qft.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'facet total flux' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Nn.type != SCALAR || key_Nn.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'node number' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_t_out.type != ARRAY || key_t_out.place != MODEL || key_t_out.dataDepth != 1000U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'output times' must be ARRAY of length 1000 placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_QM0.type != SCALAR || key_QM0.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous fluid mass source' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_pf0.type != SCALAR || key_pf0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous fluid pressure' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_QV0.type != SCALAR || key_QV0.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous fluid volume source' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_nQV0.type != SCALAR || key_nQV0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'previous nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_TMAX.type != SCALAR || key_TMAX.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'run duration' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_sPV.type != SCALAR || key_sPV.place != SECTOR_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'sector pore volume' must be SCALAR placed on SECTOR_INTEGRATION_POINT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_thi.type != SCALAR || key_thi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'thickness' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_V.type != SCALAR || key_V.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'volume' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_CO2aq.type != SCALAR || key_CO2aq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'dissolved CO2' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_H2Og.type != SCALAR || key_H2Og.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'evaporated water' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_mCO2.type != SCALAR || key_mCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mass CO2' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_mH2O.type != SCALAR || key_mH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mass H2O' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_mNaClaq.type != SCALAR || key_mNaClaq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mass NaClaq' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_mNaClsd.type != SCALAR || key_mNaClsd.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'mass NaClsd' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_NaClaq.type != SCALAR || key_NaClaq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'salinity' must be SCALAR placed on NODE (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_g.type != SCALAR || key_g.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'acceleration gravity' must be SCALAR placed on MODEL (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_kFbr.type != SCALAR || key_kFbr.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fault breccia permeability' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_Fs.type != SCALAR || key_Fs.place != REGION )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fault size' must be SCALAR placed on REGION (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_kf.type != SCALAR || key_kf.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'fracture permeability' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_k.type != SCALAR || key_k.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'permeability' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_k_cal.type != SCALAR || key_k_cal.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'permeability calibration factor' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_phi.type != SCALAR || key_phi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'porosity' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_RRT.type != SCALAR || key_RRT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'rocktype' must be SCALAR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_AS.type != SCALAR || key_AS.place != REGION )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'slip patch area' must be SCALAR placed on REGION (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
    if ( key_kk.type != TENSOR || key_kk.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_CO2GeoSequestrationFullMultiphysics::VariableSet_CO2GeoSequestrationFullMultiphysics:",
        "variable 'tensor permeability' must be TENSOR placed on ELEMENT (as in VariableSet_CO2GeoSequestrationFullMultiphysics-variables.txt)" );
  }

  /// registers the names of the variables of this set, so that PropertyDatabase::DeleteProperty() refuses to delete them
  static inline const bool registered_{ csmp::RegisterVariableSet( "VariableSet_CO2GeoSequestrationFullMultiphysics", {
      "bulk mass and fractions",
      "composition aqueous phase",
      "composition carbonic phase",
      "salt",
      "compressibility aqueous phase",
      "compressibility carbonic phase",
      "density aqueous phase",
      "density carbonic phase",
      "interfacial tension",
      "mixture density",
      "viscosity aqueous phase",
      "viscosity carbonic phase",
      "electric conductivity",
      "thermal conductivity aqueous phase",
      "energy source",
      "temperature",
      "thermal conductivity",
      "thermal conductivity carbonic phase",
      "Biot alpha",
      "Biot term",
      "Poissons ratio",
      "Youngs modulus",
      "bulk density",
      "cohesion",
      "compressibility rock",
      "dilatation",
      "displacement",
      "dry rock density",
      "effective stress",
      "failure",
      "force",
      "friction angle",
      "max shear stress",
      "mean stress",
      "normal stress",
      "overburden pressure",
      "overburden stress",
      "shear stress",
      "sigma1",
      "sigma2",
      "sigma3",
      "strain",
      "stress",
      "stress-y",
      "volume change",
      "CO2 diffusivity",
      "barycenter aqueous phase density",
      "barycenter aqueous phase viscosity",
      "barycenter carbonic phase density",
      "barycenter carbonic phase viscosity",
      "brooks corey parameter",
      "capillary diffusivity",
      "capillary flux CO2 density area product",
      "change of saturation carbonic phase",
      "element system state",
      "entry pressure",
      "face gravity term",
      "face total mobility permeability product",
      "fluid mass source",
      "fluid pressure",
      "fluid volume source",
      "flux balance",
      "gravitational CO2 flux density area product",
      "gravity force",
      "gravity term",
      "mixture viscosity",
      "mobility aqueous phase",
      "mobility carbonic phase",
      "model time",
      "nodal fluid mass source",
      "nodal fluid volume source",
      "nodal system state",
      "old saturation carbonic phase",
      "previous drainage endpoint",
      "previous imbibition endpoint",
      "pseudo residual saturation aqueous phase",
      "pseudo residual saturation carbonic phase",
      "reduced fluid pressure",
      "relative permeability model parameters",
      "residual saturation aqueous phase",
      "residual saturation carbonic phase",
      "saturation aqueous phase",
      "saturation carbonic phase",
      "shock saturation aqueous phase",
      "tensor total mobility permeability product",
      "total dissolved solids",
      "total mobility permeability product",
      "total system compressibility",
      "total velocity",
      "vertical permeability",
      "viscous flux density area product",
      "volume flux",
      "FV pore volume",
      "default time increment",
      "dip vector",
      "element number",
      "end of injection",
      "face dip vector",
      "facet area",
      "facet flux carbonic phase",
      "facet normal",
      "facet total flux",
      "node number",
      "output times",
      "previous fluid mass source",
      "previous fluid pressure",
      "previous fluid volume source",
      "previous nodal fluid volume source",
      "run duration",
      "sector pore volume",
      "thickness",
      "volume",
      "dissolved CO2",
      "evaporated water",
      "mass CO2",
      "mass H2O",
      "mass NaClaq",
      "mass NaClsd",
      "salinity",
      "acceleration gravity",
      "fault breccia permeability",
      "fault size",
      "fracture permeability",
      "permeability",
      "permeability calibration factor",
      "porosity",
      "rocktype",
      "slip patch area",
      "tensor permeability" } ) };
};

} } // end namespace csmp::variables

#endif // CSMP_VARIABLESET_CO2GEOSEQUESTRATIONFULLMULTIPHYSICS_H
