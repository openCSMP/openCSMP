// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_VARIABLESET_TWOPHASEFLOW_H
#define CSMP_VARIABLESET_TWOPHASEFLOW_H

/**
@file VariableSet_TwoPhaseFlow.h
@brief Variable set VariableSet_TwoPhaseFlow: compile-time keys of the variables in VariableSet_TwoPhaseFlow-variables.txt

Written by PropertyDatabase::WriteVariableSetToHeaderFile() from the variable file VariableSet_TwoPhaseFlow-variables.txt,
which is the single source of truth of this set. DO NOT EDIT: change the variable file and regenerate
(VariableSetHeaders_Test fails while the two differ and writes the regenerated header).
*/

#include "Index.h"
#include "Exception.h"
#include "PropertyDatabase.h"

namespace csmp { namespace variables {

struct VariableSet_TwoPhaseFlow {

  // chemistry
  csmp::INDEX<SCALAR,NODE> key_CO2aq; // dissolved CO2 [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_H2Og; // evaporated water [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_XCO2; // mass fraction CO2 aqueous phase [kg/kg]
  csmp::INDEX<SCALAR,NODE> key_YCO2; // mass fraction CO2 carbonic phase [kg/kg]
  csmp::INDEX<SCALAR,NODE> key_XH2O; // mass fraction H2O aqueous phase [kg/kg]
  csmp::INDEX<SCALAR,NODE> key_YH2O; // mass fraction H2O carbonic phase [kg/kg]
  csmp::INDEX<SCALAR,NODE> key_msalt; // molality salt [mol/kg]
  csmp::INDEX<SCALAR,NODE> key_xCO2; // mole fraction CO2 aqueous phase [mol/mol]
  csmp::INDEX<SCALAR,NODE> key_yCO2; // mole fraction CO2 carbonic phase [mol/mol]
  csmp::INDEX<SCALAR,NODE> key_xH2O; // mole fraction H2O aqueous phase [mol/mol]
  csmp::INDEX<SCALAR,NODE> key_yH2O; // mole fraction H2O carbonic phase [mol/mol]
  csmp::INDEX<SCALAR,NODE> key_xSalt; // mole fraction NaCl aqueous phase [mol/mol]

  // fluid properties
  csmp::INDEX<SCALAR,NODE> key_cH2O; // compressibility aqueous phase [1/Pa]
  csmp::INDEX<SCALAR,NODE> key_cCO2; // compressibility carbonic phase [1/Pa]
  csmp::INDEX<SCALAR,NODE> key_rhoH2O; // density aqueous phase [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_rhoCO2; // density carbonic phase [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_rhom; // density mixture [kg/m3]
  csmp::INDEX<SCALAR,NODE> key_diffH2O; // diffusivity coefficient aqueous phase [m2/s]
  csmp::INDEX<SCALAR,NODE> key_diffCO2; // diffusivity coefficient carbonic phase [m2/s]
  csmp::INDEX<SCALAR,MODEL> key_IFT; // interfacial tension [N/m]
  csmp::INDEX<SCALAR,NODE> key_muH2O; // viscosity aqueous phase [Pa.s]
  csmp::INDEX<SCALAR,NODE> key_muCO2; // viscosity carbonic phase [Pa.s]

  // geophysics
  csmp::INDEX<SCALAR,ELEMENT> key_eC; // electric conductivity [S/m]

  // heat flow
  csmp::INDEX<SCALAR,ELEMENT> key_Qh; // heat source [W/m3]
  csmp::INDEX<SCALAR,MODEL> key_KH2O; // thermal conductivity aqueous phase [W/(m.K)]

  // heat transfer
  csmp::INDEX<SCALAR,ELEMENT> key_Qe; // energy source [W/m3]
  csmp::INDEX<SCALAR,NODE> key_T; // temperature [oC]
  csmp::INDEX<SCALAR,ELEMENT> key_Kr; // thermal conductivity [W/(m.K)]
  csmp::INDEX<SCALAR,MODEL> key_KCO2; // thermal conductivity carbonic phase [W/(m.K)]

  // mechanics
  csmp::INDEX<SCALAR,ELEMENT> key_Bio; // Biot alpha [none]
  csmp::INDEX<SCALAR,ELEMENT> key_BioT; // Biot term [X]
  csmp::INDEX<SCALAR,ELEMENT> key_nu; // Poisson's ratio [X]
  csmp::INDEX<SCALAR,ELEMENT> key_E; // Young's modulus [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_rhob; // bulk density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_coh; // cohesion [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_cR; // compressibility rock [1/Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_Vdef; // deformed volume [m3]
  csmp::INDEX<SCALAR,ELEMENT> key_dil; // dilatation [none]
  csmp::INDEX<VECTOR,NODE> key_displ; // displacement [m]
  csmp::INDEX<SCALAR,ELEMENT> key_rhod; // dry rock density [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_Se; // effective stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_fail; // failure [binary]
  csmp::INDEX<VECTOR,NODE> key_F; // force [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_frica; // friction angle [deg]
  csmp::INDEX<SCALAR,ELEMENT> key_SSmax; // max shear stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_Smean; // mean stress [Pa]
  csmp::INDEX<SCALAR,FACE> key_Sn; // normal stress [Pa]
  csmp::INDEX<SCALAR,NODE> key_op; // overburden pressure [Pa]
  csmp::INDEX<SCALAR,MODEL> key_Sv; // overburden stress [Pa]
  csmp::INDEX<SCALAR,FACE> key_Ss; // shear stress [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig1; // sigma1 [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig2; // sigma2 [Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_sig3; // sigma3 [Pa]
  csmp::INDEX<TENSOR,ELEMENT> key_e; // strain [none]
  csmp::INDEX<VECTOR,ELEMENT> key_e1; // strain1 [none]
  csmp::INDEX<VECTOR,ELEMENT> key_e2; // strain2 [none]
  csmp::INDEX<VECTOR,ELEMENT> key_e3; // strain3 [none]
  csmp::INDEX<TENSOR,ELEMENT> key_S; // stress [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_Sy; // stress-y [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_fail1; // tensile failure [binary]
  csmp::INDEX<SCALAR,ELEMENT> key_dV; // volume change [m3]

  // multiphase flow
  csmp::INDEX<SCALAR,ELEMENT> key_bcp; // brooks corey parameter [none]
  csmp::INDEX<SCALAR,ELEMENT> key_diffpc; // capillary diffusivity [m2/Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_pd; // entry pressure [Pa]
  csmp::INDEX<VECTOR,FACE> key_fgt; // face gravity term [m/s2]
  csmp::INDEX<SCALAR,FACE> key_flt; // face total mobility [1/(Pa.s)]
  csmp::INDEX<SCALAR,NODE> key_pf; // fluid pressure [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_QV; // fluid volume source [m3/(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_fb; // flux balance [m3]
  csmp::INDEX<VECTOR,ELEMENT> key_Fg; // gravity force [kg/(m.s2)]
  csmp::INDEX<VECTOR,ELEMENT> key_gt; // gravity term [check!]
  csmp::INDEX<SCALAR,ELEMENT> key_kh; // horizontal permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_K; // hydraulic conductivity [m/s]
  csmp::INDEX<SCALAR,ELEMENT> key_siH2O; // initial saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_mum; // mixture viscosity [Pa.s]
  csmp::INDEX<SCALAR,ELEMENT> key_laH2O; // mobility aqueous phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_laCO2; // mobility carbonic phase [1/(Pa.s)]
  csmp::INDEX<SCALAR,MODEL> key_t; // model time [s]
  csmp::INDEX<SCALAR,NODE> key_sCO2_1; // new saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_nQV; // nodal fluid volume source [m3/(m3.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_srH2O; // residual saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_srCO2; // residual saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_sH2O; // saturation aqueous phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_sCO2; // saturation carbonic phase [m3/m3]
  csmp::INDEX<SCALAR,NODE> key_TDS; // total dissolved solids [kg/m3]
  csmp::INDEX<SCALAR,ELEMENT> key_lat; // total mobility [1/(Pa.s)]
  csmp::INDEX<SCALAR,ELEMENT> key_ct; // total system compressibility [1/Pa]
  csmp::INDEX<VECTOR,ELEMENT> key_vt; // total velocity [m/s]
  csmp::INDEX<SCALAR,ELEMENT> key_kV; // vertical permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_qf; // volume flux [m3/s]

  // numeric modelling
  csmp::INDEX<SCALAR,NODE> key_fvPV; // FV pore volume [m3]
  csmp::INDEX<SCALAR,NODE> key_cfl; // cfl [none]
  csmp::INDEX<SCALAR,MODEL> key_dt; // default time increment [s]
  csmp::INDEX<VECTOR,ELEMENT> key_dip; // dip vector [none]
  csmp::INDEX<SCALAR,ELEMENT> key_Ne; // element number [none]
  csmp::INDEX<VECTOR,FACE> key_dipf; // face dip vector [none]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA; // facet area [m2]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fAk; // facet area permeability [m4]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_qfCO2; // facet flux carbonic phase [m3/s]
  csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; // facet normal [none]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_kfn; // facet normal permeability [m2]
  csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_qft; // facet total flux [m3/s]
  csmp::INDEX<SCALAR,NODE> key_Nn; // node number [int]
  csmp::INDEX<ARRAY,MODEL> key_t_out; // output times [s]
  csmp::INDEX<SCALAR,NODE> key_pf0; // previous fluid pressure [Pa]
  csmp::INDEX<SCALAR,ELEMENT> key_QV0; // previous fluid volume source [m3(m3.s)]
  csmp::INDEX<SCALAR,NODE> key_nQV0; // previous nodal fluid volume source [m3(m3.s)]
  csmp::INDEX<SCALAR,MODEL> key_TMAX; // run duration [s]
  csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_sPV; // sector pore volume [m3]
  csmp::INDEX<SCALAR,ELEMENT> key_thi; // thickness [m]
  csmp::INDEX<SCALAR,ELEMENT> key_V; // volume [m3]

  // physical constants
  csmp::INDEX<SCALAR,MODEL> key_g; // acceleration gravity [m/s2]

  // property modelling
  csmp::INDEX<SCALAR,ELEMENT> key_kFbr; // fault breccia permeability [m2]
  csmp::INDEX<SCALAR,REGION> key_Fs; // fault size [m]
  csmp::INDEX<SCALAR,ELEMENT> key_kf; // fracture permeability [m2]
  csmp::INDEX<TENSOR,ELEMENT> key_k; // permeability [m2]
  csmp::INDEX<SCALAR,ELEMENT> key_k_cal; // permeability calibration factor [none]
  csmp::INDEX<SCALAR,ELEMENT> key_phi; // porosity [none]
  csmp::INDEX<SCALAR,ELEMENT> key_RRT; // rocktype [int]
  csmp::INDEX<SCALAR,REGION> key_AS; // slip patch area [m2]

  /// keys of the variables in the database of a model; throws if a variable is missing or differs from VariableSet_TwoPhaseFlow-variables.txt
  template<uint32_t dim>
  explicit VariableSet_TwoPhaseFlow( const PropertyDatabase<dim>& db )
    : key_CO2aq( INDEX<SCALAR,NODE>( db.StorageKey("dissolved CO2") ) )
    , key_H2Og( INDEX<SCALAR,NODE>( db.StorageKey("evaporated water") ) )
    , key_XCO2( INDEX<SCALAR,NODE>( db.StorageKey("mass fraction CO2 aqueous phase") ) )
    , key_YCO2( INDEX<SCALAR,NODE>( db.StorageKey("mass fraction CO2 carbonic phase") ) )
    , key_XH2O( INDEX<SCALAR,NODE>( db.StorageKey("mass fraction H2O aqueous phase") ) )
    , key_YH2O( INDEX<SCALAR,NODE>( db.StorageKey("mass fraction H2O carbonic phase") ) )
    , key_msalt( INDEX<SCALAR,NODE>( db.StorageKey("molality salt") ) )
    , key_xCO2( INDEX<SCALAR,NODE>( db.StorageKey("mole fraction CO2 aqueous phase") ) )
    , key_yCO2( INDEX<SCALAR,NODE>( db.StorageKey("mole fraction CO2 carbonic phase") ) )
    , key_xH2O( INDEX<SCALAR,NODE>( db.StorageKey("mole fraction H2O aqueous phase") ) )
    , key_yH2O( INDEX<SCALAR,NODE>( db.StorageKey("mole fraction H2O carbonic phase") ) )
    , key_xSalt( INDEX<SCALAR,NODE>( db.StorageKey("mole fraction NaCl aqueous phase") ) )
    , key_cH2O( INDEX<SCALAR,NODE>( db.StorageKey("compressibility aqueous phase") ) )
    , key_cCO2( INDEX<SCALAR,NODE>( db.StorageKey("compressibility carbonic phase") ) )
    , key_rhoH2O( INDEX<SCALAR,NODE>( db.StorageKey("density aqueous phase") ) )
    , key_rhoCO2( INDEX<SCALAR,NODE>( db.StorageKey("density carbonic phase") ) )
    , key_rhom( INDEX<SCALAR,NODE>( db.StorageKey("density mixture") ) )
    , key_diffH2O( INDEX<SCALAR,NODE>( db.StorageKey("diffusivity coefficient aqueous phase") ) )
    , key_diffCO2( INDEX<SCALAR,NODE>( db.StorageKey("diffusivity coefficient carbonic phase") ) )
    , key_IFT( INDEX<SCALAR,MODEL>( db.StorageKey("interfacial tension") ) )
    , key_muH2O( INDEX<SCALAR,NODE>( db.StorageKey("viscosity aqueous phase") ) )
    , key_muCO2( INDEX<SCALAR,NODE>( db.StorageKey("viscosity carbonic phase") ) )
    , key_eC( INDEX<SCALAR,ELEMENT>( db.StorageKey("electric conductivity") ) )
    , key_Qh( INDEX<SCALAR,ELEMENT>( db.StorageKey("heat source") ) )
    , key_KH2O( INDEX<SCALAR,MODEL>( db.StorageKey("thermal conductivity aqueous phase") ) )
    , key_Qe( INDEX<SCALAR,ELEMENT>( db.StorageKey("energy source") ) )
    , key_T( INDEX<SCALAR,NODE>( db.StorageKey("temperature") ) )
    , key_Kr( INDEX<SCALAR,ELEMENT>( db.StorageKey("thermal conductivity") ) )
    , key_KCO2( INDEX<SCALAR,MODEL>( db.StorageKey("thermal conductivity carbonic phase") ) )
    , key_Bio( INDEX<SCALAR,ELEMENT>( db.StorageKey("Biot alpha") ) )
    , key_BioT( INDEX<SCALAR,ELEMENT>( db.StorageKey("Biot term") ) )
    , key_nu( INDEX<SCALAR,ELEMENT>( db.StorageKey("Poisson's ratio") ) )
    , key_E( INDEX<SCALAR,ELEMENT>( db.StorageKey("Young's modulus") ) )
    , key_rhob( INDEX<SCALAR,ELEMENT>( db.StorageKey("bulk density") ) )
    , key_coh( INDEX<SCALAR,ELEMENT>( db.StorageKey("cohesion") ) )
    , key_cR( INDEX<SCALAR,ELEMENT>( db.StorageKey("compressibility rock") ) )
    , key_Vdef( INDEX<SCALAR,ELEMENT>( db.StorageKey("deformed volume") ) )
    , key_dil( INDEX<SCALAR,ELEMENT>( db.StorageKey("dilatation") ) )
    , key_displ( INDEX<VECTOR,NODE>( db.StorageKey("displacement") ) )
    , key_rhod( INDEX<SCALAR,ELEMENT>( db.StorageKey("dry rock density") ) )
    , key_Se( INDEX<SCALAR,ELEMENT>( db.StorageKey("effective stress") ) )
    , key_fail( INDEX<SCALAR,ELEMENT>( db.StorageKey("failure") ) )
    , key_F( INDEX<VECTOR,NODE>( db.StorageKey("force") ) )
    , key_frica( INDEX<SCALAR,ELEMENT>( db.StorageKey("friction angle") ) )
    , key_SSmax( INDEX<SCALAR,ELEMENT>( db.StorageKey("max shear stress") ) )
    , key_Smean( INDEX<SCALAR,ELEMENT>( db.StorageKey("mean stress") ) )
    , key_Sn( INDEX<SCALAR,FACE>( db.StorageKey("normal stress") ) )
    , key_op( INDEX<SCALAR,NODE>( db.StorageKey("overburden pressure") ) )
    , key_Sv( INDEX<SCALAR,MODEL>( db.StorageKey("overburden stress") ) )
    , key_Ss( INDEX<SCALAR,FACE>( db.StorageKey("shear stress") ) )
    , key_sig1( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma1") ) )
    , key_sig2( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma2") ) )
    , key_sig3( INDEX<VECTOR,ELEMENT>( db.StorageKey("sigma3") ) )
    , key_e( INDEX<TENSOR,ELEMENT>( db.StorageKey("strain") ) )
    , key_e1( INDEX<VECTOR,ELEMENT>( db.StorageKey("strain1") ) )
    , key_e2( INDEX<VECTOR,ELEMENT>( db.StorageKey("strain2") ) )
    , key_e3( INDEX<VECTOR,ELEMENT>( db.StorageKey("strain3") ) )
    , key_S( INDEX<TENSOR,ELEMENT>( db.StorageKey("stress") ) )
    , key_Sy( INDEX<SCALAR,ELEMENT>( db.StorageKey("stress-y") ) )
    , key_fail1( INDEX<SCALAR,ELEMENT>( db.StorageKey("tensile failure") ) )
    , key_dV( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume change") ) )
    , key_bcp( INDEX<SCALAR,ELEMENT>( db.StorageKey("brooks corey parameter") ) )
    , key_diffpc( INDEX<SCALAR,ELEMENT>( db.StorageKey("capillary diffusivity") ) )
    , key_pd( INDEX<SCALAR,ELEMENT>( db.StorageKey("entry pressure") ) )
    , key_fgt( INDEX<VECTOR,FACE>( db.StorageKey("face gravity term") ) )
    , key_flt( INDEX<SCALAR,FACE>( db.StorageKey("face total mobility") ) )
    , key_pf( INDEX<SCALAR,NODE>( db.StorageKey("fluid pressure") ) )
    , key_QV( INDEX<SCALAR,ELEMENT>( db.StorageKey("fluid volume source") ) )
    , key_fb( INDEX<SCALAR,NODE>( db.StorageKey("flux balance") ) )
    , key_Fg( INDEX<VECTOR,ELEMENT>( db.StorageKey("gravity force") ) )
    , key_gt( INDEX<VECTOR,ELEMENT>( db.StorageKey("gravity term") ) )
    , key_kh( INDEX<SCALAR,ELEMENT>( db.StorageKey("horizontal permeability") ) )
    , key_K( INDEX<SCALAR,ELEMENT>( db.StorageKey("hydraulic conductivity") ) )
    , key_siH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("initial saturation aqueous phase") ) )
    , key_mum( INDEX<SCALAR,NODE>( db.StorageKey("mixture viscosity") ) )
    , key_laH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility aqueous phase") ) )
    , key_laCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("mobility carbonic phase") ) )
    , key_t( INDEX<SCALAR,MODEL>( db.StorageKey("model time") ) )
    , key_sCO2_1( INDEX<SCALAR,NODE>( db.StorageKey("new saturation carbonic phase") ) )
    , key_nQV( INDEX<SCALAR,NODE>( db.StorageKey("nodal fluid volume source") ) )
    , key_srH2O( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation aqueous phase") ) )
    , key_srCO2( INDEX<SCALAR,ELEMENT>( db.StorageKey("residual saturation carbonic phase") ) )
    , key_sH2O( INDEX<SCALAR,NODE>( db.StorageKey("saturation aqueous phase") ) )
    , key_sCO2( INDEX<SCALAR,NODE>( db.StorageKey("saturation carbonic phase") ) )
    , key_TDS( INDEX<SCALAR,NODE>( db.StorageKey("total dissolved solids") ) )
    , key_lat( INDEX<SCALAR,ELEMENT>( db.StorageKey("total mobility") ) )
    , key_ct( INDEX<SCALAR,ELEMENT>( db.StorageKey("total system compressibility") ) )
    , key_vt( INDEX<VECTOR,ELEMENT>( db.StorageKey("total velocity") ) )
    , key_kV( INDEX<SCALAR,ELEMENT>( db.StorageKey("vertical permeability") ) )
    , key_qf( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume flux") ) )
    , key_fvPV( INDEX<SCALAR,NODE>( db.StorageKey("FV pore volume") ) )
    , key_cfl( INDEX<SCALAR,NODE>( db.StorageKey("cfl") ) )
    , key_dt( INDEX<SCALAR,MODEL>( db.StorageKey("default time increment") ) )
    , key_dip( INDEX<VECTOR,ELEMENT>( db.StorageKey("dip vector") ) )
    , key_Ne( INDEX<SCALAR,ELEMENT>( db.StorageKey("element number") ) )
    , key_dipf( INDEX<VECTOR,FACE>( db.StorageKey("face dip vector") ) )
    , key_fA( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area") ) )
    , key_fAk( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet area permeability") ) )
    , key_qfCO2( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet flux carbonic phase") ) )
    , key_fn( INDEX<VECTOR,FACET_INTEGRATION_POINT>( db.StorageKey("facet normal") ) )
    , key_kfn( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet normal permeability") ) )
    , key_qft( INDEX<SCALAR,FACET_INTEGRATION_POINT>( db.StorageKey("facet total flux") ) )
    , key_Nn( INDEX<SCALAR,NODE>( db.StorageKey("node number") ) )
    , key_t_out( INDEX<ARRAY,MODEL>( db.StorageKey("output times") ) )
    , key_pf0( INDEX<SCALAR,NODE>( db.StorageKey("previous fluid pressure") ) )
    , key_QV0( INDEX<SCALAR,ELEMENT>( db.StorageKey("previous fluid volume source") ) )
    , key_nQV0( INDEX<SCALAR,NODE>( db.StorageKey("previous nodal fluid volume source") ) )
    , key_TMAX( INDEX<SCALAR,MODEL>( db.StorageKey("run duration") ) )
    , key_sPV( INDEX<SCALAR,SECTOR_INTEGRATION_POINT>( db.StorageKey("sector pore volume") ) )
    , key_thi( INDEX<SCALAR,ELEMENT>( db.StorageKey("thickness") ) )
    , key_V( INDEX<SCALAR,ELEMENT>( db.StorageKey("volume") ) )
    , key_g( INDEX<SCALAR,MODEL>( db.StorageKey("acceleration gravity") ) )
    , key_kFbr( INDEX<SCALAR,ELEMENT>( db.StorageKey("fault breccia permeability") ) )
    , key_Fs( INDEX<SCALAR,REGION>( db.StorageKey("fault size") ) )
    , key_kf( INDEX<SCALAR,ELEMENT>( db.StorageKey("fracture permeability") ) )
    , key_k( INDEX<TENSOR,ELEMENT>( db.StorageKey("permeability") ) )
    , key_k_cal( INDEX<SCALAR,ELEMENT>( db.StorageKey("permeability calibration factor") ) )
    , key_phi( INDEX<SCALAR,ELEMENT>( db.StorageKey("porosity") ) )
    , key_RRT( INDEX<SCALAR,ELEMENT>( db.StorageKey("rocktype") ) )
    , key_AS( INDEX<SCALAR,REGION>( db.StorageKey("slip patch area") ) )
  {
    static_cast<void>( registered_ );  // the set is registered before it is used, even if initialisation is deferred
    if ( key_CO2aq.type != SCALAR || key_CO2aq.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'dissolved CO2' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_H2Og.type != SCALAR || key_H2Og.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'evaporated water' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_XCO2.type != SCALAR || key_XCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mass fraction CO2 aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_YCO2.type != SCALAR || key_YCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mass fraction CO2 carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_XH2O.type != SCALAR || key_XH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mass fraction H2O aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_YH2O.type != SCALAR || key_YH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mass fraction H2O carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_msalt.type != SCALAR || key_msalt.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'molality salt' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_xCO2.type != SCALAR || key_xCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mole fraction CO2 aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_yCO2.type != SCALAR || key_yCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mole fraction CO2 carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_xH2O.type != SCALAR || key_xH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mole fraction H2O aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_yH2O.type != SCALAR || key_yH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mole fraction H2O carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_xSalt.type != SCALAR || key_xSalt.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mole fraction NaCl aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_cH2O.type != SCALAR || key_cH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'compressibility aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_cCO2.type != SCALAR || key_cCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'compressibility carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_rhoH2O.type != SCALAR || key_rhoH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'density aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_rhoCO2.type != SCALAR || key_rhoCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'density carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_rhom.type != SCALAR || key_rhom.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'density mixture' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_diffH2O.type != SCALAR || key_diffH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'diffusivity coefficient aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_diffCO2.type != SCALAR || key_diffCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'diffusivity coefficient carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_IFT.type != SCALAR || key_IFT.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'interfacial tension' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_muH2O.type != SCALAR || key_muH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'viscosity aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_muCO2.type != SCALAR || key_muCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'viscosity carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_eC.type != SCALAR || key_eC.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'electric conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Qh.type != SCALAR || key_Qh.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'heat source' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_KH2O.type != SCALAR || key_KH2O.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'thermal conductivity aqueous phase' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Qe.type != SCALAR || key_Qe.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'energy source' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_T.type != SCALAR || key_T.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'temperature' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Kr.type != SCALAR || key_Kr.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'thermal conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_KCO2.type != SCALAR || key_KCO2.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'thermal conductivity carbonic phase' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Bio.type != SCALAR || key_Bio.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'Biot alpha' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_BioT.type != SCALAR || key_BioT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'Biot term' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_nu.type != SCALAR || key_nu.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'Poisson's ratio' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_E.type != SCALAR || key_E.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'Young's modulus' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_rhob.type != SCALAR || key_rhob.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'bulk density' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_coh.type != SCALAR || key_coh.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'cohesion' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_cR.type != SCALAR || key_cR.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'compressibility rock' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Vdef.type != SCALAR || key_Vdef.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'deformed volume' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_dil.type != SCALAR || key_dil.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'dilatation' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_displ.type != VECTOR || key_displ.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'displacement' must be VECTOR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_rhod.type != SCALAR || key_rhod.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'dry rock density' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Se.type != SCALAR || key_Se.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'effective stress' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fail.type != SCALAR || key_fail.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'failure' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_F.type != VECTOR || key_F.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'force' must be VECTOR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_frica.type != SCALAR || key_frica.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'friction angle' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_SSmax.type != SCALAR || key_SSmax.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'max shear stress' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Smean.type != SCALAR || key_Smean.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mean stress' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Sn.type != SCALAR || key_Sn.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'normal stress' must be SCALAR placed on FACE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_op.type != SCALAR || key_op.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'overburden pressure' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Sv.type != SCALAR || key_Sv.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'overburden stress' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Ss.type != SCALAR || key_Ss.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'shear stress' must be SCALAR placed on FACE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sig1.type != VECTOR || key_sig1.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'sigma1' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sig2.type != VECTOR || key_sig2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'sigma2' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sig3.type != VECTOR || key_sig3.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'sigma3' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_e.type != TENSOR || key_e.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'strain' must be TENSOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_e1.type != VECTOR || key_e1.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'strain1' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_e2.type != VECTOR || key_e2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'strain2' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_e3.type != VECTOR || key_e3.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'strain3' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_S.type != TENSOR || key_S.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'stress' must be TENSOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Sy.type != SCALAR || key_Sy.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'stress-y' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fail1.type != SCALAR || key_fail1.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'tensile failure' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_dV.type != SCALAR || key_dV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'volume change' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_bcp.type != SCALAR || key_bcp.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'brooks corey parameter' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_diffpc.type != SCALAR || key_diffpc.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'capillary diffusivity' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_pd.type != SCALAR || key_pd.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'entry pressure' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fgt.type != VECTOR || key_fgt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'face gravity term' must be VECTOR placed on FACE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_flt.type != SCALAR || key_flt.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'face total mobility' must be SCALAR placed on FACE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_pf.type != SCALAR || key_pf.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'fluid pressure' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_QV.type != SCALAR || key_QV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'fluid volume source' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fb.type != SCALAR || key_fb.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'flux balance' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Fg.type != VECTOR || key_Fg.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'gravity force' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_gt.type != VECTOR || key_gt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'gravity term' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_kh.type != SCALAR || key_kh.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'horizontal permeability' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_K.type != SCALAR || key_K.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'hydraulic conductivity' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_siH2O.type != SCALAR || key_siH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'initial saturation aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_mum.type != SCALAR || key_mum.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mixture viscosity' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_laH2O.type != SCALAR || key_laH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mobility aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_laCO2.type != SCALAR || key_laCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'mobility carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_t.type != SCALAR || key_t.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'model time' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sCO2_1.type != SCALAR || key_sCO2_1.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'new saturation carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_nQV.type != SCALAR || key_nQV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_srH2O.type != SCALAR || key_srH2O.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'residual saturation aqueous phase' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_srCO2.type != SCALAR || key_srCO2.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'residual saturation carbonic phase' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sH2O.type != SCALAR || key_sH2O.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'saturation aqueous phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sCO2.type != SCALAR || key_sCO2.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'saturation carbonic phase' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_TDS.type != SCALAR || key_TDS.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'total dissolved solids' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_lat.type != SCALAR || key_lat.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'total mobility' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_ct.type != SCALAR || key_ct.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'total system compressibility' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_vt.type != VECTOR || key_vt.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'total velocity' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_kV.type != SCALAR || key_kV.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'vertical permeability' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_qf.type != SCALAR || key_qf.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'volume flux' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fvPV.type != SCALAR || key_fvPV.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'FV pore volume' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_cfl.type != SCALAR || key_cfl.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'cfl' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_dt.type != SCALAR || key_dt.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'default time increment' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_dip.type != VECTOR || key_dip.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'dip vector' must be VECTOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Ne.type != SCALAR || key_Ne.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'element number' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_dipf.type != VECTOR || key_dipf.place != FACE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'face dip vector' must be VECTOR placed on FACE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fA.type != SCALAR || key_fA.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet area' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fAk.type != VECTOR || key_fAk.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet area permeability' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_qfCO2.type != SCALAR || key_qfCO2.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet flux carbonic phase' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_fn.type != VECTOR || key_fn.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet normal' must be VECTOR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_kfn.type != SCALAR || key_kfn.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet normal permeability' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_qft.type != SCALAR || key_qft.place != FACET_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'facet total flux' must be SCALAR placed on FACET_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Nn.type != SCALAR || key_Nn.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'node number' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_t_out.type != ARRAY || key_t_out.place != MODEL || key_t_out.dataDepth != 1000U )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'output times' must be ARRAY of length 1000 placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_pf0.type != SCALAR || key_pf0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'previous fluid pressure' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_QV0.type != SCALAR || key_QV0.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'previous fluid volume source' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_nQV0.type != SCALAR || key_nQV0.place != NODE )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'previous nodal fluid volume source' must be SCALAR placed on NODE (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_TMAX.type != SCALAR || key_TMAX.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'run duration' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_sPV.type != SCALAR || key_sPV.place != SECTOR_INTEGRATION_POINT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'sector pore volume' must be SCALAR placed on SECTOR_INTEGRATION_POINT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_thi.type != SCALAR || key_thi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'thickness' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_V.type != SCALAR || key_V.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'volume' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_g.type != SCALAR || key_g.place != MODEL )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'acceleration gravity' must be SCALAR placed on MODEL (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_kFbr.type != SCALAR || key_kFbr.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'fault breccia permeability' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_Fs.type != SCALAR || key_Fs.place != REGION )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'fault size' must be SCALAR placed on REGION (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_kf.type != SCALAR || key_kf.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'fracture permeability' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_k.type != TENSOR || key_k.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'permeability' must be TENSOR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_k_cal.type != SCALAR || key_k_cal.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'permeability calibration factor' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_phi.type != SCALAR || key_phi.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'porosity' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_RRT.type != SCALAR || key_RRT.place != ELEMENT )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'rocktype' must be SCALAR placed on ELEMENT (as in VariableSet_TwoPhaseFlow-variables.txt)" );
    if ( key_AS.type != SCALAR || key_AS.place != REGION )
      throw csmp::Exception( FATAL_ERROR, "VariableSet_TwoPhaseFlow::VariableSet_TwoPhaseFlow:",
        "variable 'slip patch area' must be SCALAR placed on REGION (as in VariableSet_TwoPhaseFlow-variables.txt)" );
  }

  /// registers the names of the variables of this set, so that PropertyDatabase::DeleteProperty() refuses to delete them
  static inline const bool registered_{ csmp::RegisterVariableSet( "VariableSet_TwoPhaseFlow", {
      "dissolved CO2",
      "evaporated water",
      "mass fraction CO2 aqueous phase",
      "mass fraction CO2 carbonic phase",
      "mass fraction H2O aqueous phase",
      "mass fraction H2O carbonic phase",
      "molality salt",
      "mole fraction CO2 aqueous phase",
      "mole fraction CO2 carbonic phase",
      "mole fraction H2O aqueous phase",
      "mole fraction H2O carbonic phase",
      "mole fraction NaCl aqueous phase",
      "compressibility aqueous phase",
      "compressibility carbonic phase",
      "density aqueous phase",
      "density carbonic phase",
      "density mixture",
      "diffusivity coefficient aqueous phase",
      "diffusivity coefficient carbonic phase",
      "interfacial tension",
      "viscosity aqueous phase",
      "viscosity carbonic phase",
      "electric conductivity",
      "heat source",
      "thermal conductivity aqueous phase",
      "energy source",
      "temperature",
      "thermal conductivity",
      "thermal conductivity carbonic phase",
      "Biot alpha",
      "Biot term",
      "Poisson's ratio",
      "Young's modulus",
      "bulk density",
      "cohesion",
      "compressibility rock",
      "deformed volume",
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
      "strain1",
      "strain2",
      "strain3",
      "stress",
      "stress-y",
      "tensile failure",
      "volume change",
      "brooks corey parameter",
      "capillary diffusivity",
      "entry pressure",
      "face gravity term",
      "face total mobility",
      "fluid pressure",
      "fluid volume source",
      "flux balance",
      "gravity force",
      "gravity term",
      "horizontal permeability",
      "hydraulic conductivity",
      "initial saturation aqueous phase",
      "mixture viscosity",
      "mobility aqueous phase",
      "mobility carbonic phase",
      "model time",
      "new saturation carbonic phase",
      "nodal fluid volume source",
      "residual saturation aqueous phase",
      "residual saturation carbonic phase",
      "saturation aqueous phase",
      "saturation carbonic phase",
      "total dissolved solids",
      "total mobility",
      "total system compressibility",
      "total velocity",
      "vertical permeability",
      "volume flux",
      "FV pore volume",
      "cfl",
      "default time increment",
      "dip vector",
      "element number",
      "face dip vector",
      "facet area",
      "facet area permeability",
      "facet flux carbonic phase",
      "facet normal",
      "facet normal permeability",
      "facet total flux",
      "node number",
      "output times",
      "previous fluid pressure",
      "previous fluid volume source",
      "previous nodal fluid volume source",
      "run duration",
      "sector pore volume",
      "thickness",
      "volume",
      "acceleration gravity",
      "fault breccia permeability",
      "fault size",
      "fracture permeability",
      "permeability",
      "permeability calibration factor",
      "porosity",
      "rocktype",
      "slip patch area" } ) };
};

} } // end namespace csmp::variables

#endif // CSMP_VARIABLESET_TWOPHASEFLOW_H
