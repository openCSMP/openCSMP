// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef   H2ONaClThermalEquilibrator_Fluid_Only_H
#define   H2ONaClThermalEquilibrator_Fluid_Only_H

#include <cmath>
#include <iostream>
#include "ErrorHandler.h"

#include "H2ONaClFluidProperties.h"
#include "Fluidproperties.h"

namespace csmp
{
class H2ONaClThermalEquilibrator_Fluid_Only
{
public:
    H2ONaClThermalEquilibrator_Fluid_Only(
                               const double& external_mass_fluid, // [kg]
                               const double& external_wt_current, // [wt% NaCl]
                               const double& external_t_previous, // [C]
                               const double& external_p_current,  // [bar]
                               const double& external_H_current  );

    ~H2ONaClThermalEquilibrator_Fluid_Only();

    Fluidproperties            Liquid();
    Fluidproperties            Vapor();
    Fluidproperties            Bulk();
    Fluidproperties            Salt();

    bool                       ThreePhaseProperties(Fluidproperties& bulk_external,
                                                    Fluidproperties& liquid_external,
                                                    Fluidproperties& vapor_external,
                                                    Fluidproperties& salt_external);

    Fluidproperties            ReportLiquidProperties(const double& t,
                                                      const double& p,
                                                      const double& x,
                                                      const double& h);
    Fluidproperties            ReportVaporProperties( const double& t,
                                                      const double& p,
                                                      const double& x,
                                                      const double& h);
    Fluidproperties            ReportBulkProperties(  const double& t,
                                                      const double& p,
                                                      const double& x,
                                                      const double& h);
    Fluidproperties            ReportSaltProperties(  const double& t,
                                                      const double& p,
                                                      const double& x,
                                                      const double& h);

    double                   Resid();
    int                        n_iterations();
    bool                       Equilibrated();
    bool                       Fatal();

    void                       AttemptToSurviveFluidPropertiesError(bool attempt_to_survive_fluid_properties_error_);


    //private:
protected:
    const double&            mass_fluid;
    const double&            wt_current;
    const double&            t_previous;
    const double&            p_current;
    const double&            H_current;

    //    const bool& lognode;
    bool                       equilibrated;
    bool                       fatal;

    //BenoitLC add
    double               temp_correction;
    bool                   properties_check_fail;
    bool                   attempt_to_survive_fluid_properties_error;
    //---

    const double             convergence_criterion; // fraction of fluid enthalpy
    const double             minimum_dt;

    double                   t_eq;
    double                   x_current_eq;
    double                   h_fluid_eq;
    double                   h_fluid_test;
    double                   tmin;
    double                   tmax;
    double                   resid;
    double                   Hmax;
    double                   Hmin;
    double                   mass_fluid_eq;
    double                   wt_current_eq;
    double                   t_previous_eq;
    double                   p_current_eq;
    double                   H_current_eq;
    double                   H_test;
    double                   tdummy;
    double                   hdummy;

    int                        icrit;
    int                        icrit_max;

    H2ONaClFluidProperties     fluid;

    double                   ComputeTotalEnthalpyAtTemperature( const double& t );
    void                       ErrorCheckHmin(const int& i);
    void                       ErrorCheckHmax(const int& i);
    void                       FluidPropertiesErrorCheck();
    void                       PrintStatusToCerr();
    void                       ErrorConditionsToScreen();
    void                       InitialValues();

    Fluidproperties            liquidprops;
    Fluidproperties            vaporprops;
    Fluidproperties            bulkprops;
    Fluidproperties            saltprops;

    void                       Equilibrate();
    void                       UpdateEquilibratedFluidproperties();
    void                       AssignAllPropertiesViaReport();
    void                       AssignAllPropertiesNormally();

    ErrorHandler&              csmp_error;
};


/**
     @class H2ONaClThermalEquilibrator_Fluid_Only.h "eos/h2o_nacl/H2ONaClThermalEquilibrator_Fluid_Only.h" (preliminary)

     @author Thomas Driesner, ETH Zuerich
     @section H2ONaClThermalEquilibrator_Fluid_Only_h_contact Contact
     thomas.driesner@erdw.ethz.ch

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_motivation Motivation
     H2ONaClThermalEquilibrator_Fluid_Only performs an isobaric thermal equilibration between a mass of rock and a mass of fluid (from the system H2O-NaCl) given a total enthalpy for this system.

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_assumptions Assumptions
     Currently, we assume that we can consistently treat treat the rock's enthalpy as h_rock = cp_rock*t . As only differences are used, this principally wrong formula [rather, it'd be h0+integral(cp_rock(t) dt)], should work here.  It does, however, fail in the case of a t-dependent heat capacity.

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_usage Usage
     Construct an instance of H2ONaClThermalEquilibrator_Fluid_Only with references to the following properties (units are given in square brackets) as constructor arguments:
     - const double& external_mass_rock  [kg]    : the mass of rock that shall be equilibrated with the fluid
     - const double& external_cp_rock    [J/kg/K]: the rock's isobaric heat capacity (assumed to be independent of temperature)
     - const double& external_rho_rock   [kg/m^3]: the rock's mass density
     - const double& external_porosity   [ ]     : (currently not used) the rock's porosity (this is allowed to be different from the actual fluid volume);
     - const double& external_mass_fluid [kg]    : the mass of "fluid" - this is kg H2O + kg NaCl (solid+dissolved); including the solid is essential here as salt may be dissolved during equilibration
     - const double& external_wt_current [ ]     : 100 * [kg NaCl (solid+dissolved)] / [kg NaCl (solid+dissolved) + kg H2O]
     - const double& external_t_previous [C]     : temperature at thermal equilibrium from the previous time step
     - const double& external_p_current  [bar]   : preesure ar which thermal equilibration will be performed
     - const double& external_H_current  [J]     : total enthalpy in system (total enthalpy of rock + total enthalpy of fluid); this is the result of a transport step, including advection and thermal diffusion
     - const double& external_H_previous [J]     : the above at  the previous time step
     - const bool&      fixed_external_t    [ ]     : a bool, mostly for use at fixed temperature boundary condition; if true, no thermal equilibration will be performed, the fluid properties and volume at p_current and t_fix (see next entry) will be calculated
     - const double& t_fix               [C]     : the fixed temperature to be used if fixed_external_t == true
     - const double& external_t_diff     [C]     : rock temperature after the thermal diffusion step and prior to equilibration. By default, if thermal equilibration fails, this will be assumed to be the best proxy to an equilibration result

     H2ONaClThermalEquilibrator_Fluid_Only is typically used by NaClH2OPropertiesVisitor.

     @code
     @endcode

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_dependencies Dependencies

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_issues Known issues

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_todo To do list
     - Constitutive relation for rock enthalpies
     - make t_diff as default in non-equilibration case an option

     @section H2ONaClThermalEquilibrator_Fluid_Only_h_testing Testing
  */


}// csmp
#endif
