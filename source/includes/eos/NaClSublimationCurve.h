// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef NACLSUBLIMATIONCURVE_H
#define NACLSUBLIMATIONCURVE_H

#include "TriplePointNaCl.h"
/*   Changelog
     October 14, 2014, Thomas Driesner: re-ported to CSMP++ including changing units to Pa, reduced functionality to waht is actually needed, adopted CSMP++ coding styles, tested agains CSP version - OK
*/


namespace csmp
{
  /// Vapor pressure on the NaCl sublimation curve
  class NaClSublimationCurve
  {

  public:
    // Constructor etc.
    NaClSublimationCurve(const double& externaltemperature);

    ~NaClSublimationCurve();
    
    double VaporPressure();               // [Pa]
    
  private:
    
    NaClSublimationCurve();
    
    const double& temperature_; ///< reference to temperature [C] in flow code
    double tcurrent_;           ///< temperature [C] for internal use 
    
    TriplePointNaCl tp_nacl;
  };

  /**
     @class NaClSublimationCurve NaClSublimationCurve.h "eos/h2o_nacl/NaClSublimationCurve.h"

     @author Thomas Driesner, ETH Zuerich, thomas.driesner@erdw.ethz.ch

     @section NaClSublimationCurve_h_motivation Motivation

     "NaClSublimationCurve" is legacy code from Thomas Driesner's developments for the H2O-NaCl system, and computes the vapor pressure at sublimation (NaCl vapor / halite phase transition). It can be used standalone if only this information is needed. Otherwise, it is only used in the CSMP++ context for building accurate lookup tables for the H2O-NaCl system, which are significantly faster if the full system properties are needed. 

     Details of the underlying formulation can be found in

     Driesner T. and Heinrich C.A. (2007): The system H2O-NaCl. Part I: Correlation formulae for phase relations in temperature-pressure-molefraction space from 0 to 1000oC, 0 to 5000 bar, and 0 to 1 XNaCl. Geochimica et Cosmochimica Acta 71, 4880-4901.
                                                           
     @section NaClSublimationCurve_h_usage Usage
     Construct an instance of "NaClSublimationCurve" with the temperature (in C) as constructor argument. "NaClSublimationCurve" has an internal mechanism to make sure that it always uses the current value of that temperature as they exist in your code. Public member names should be self-explanatory, I hope.

     @code

     double t(somevalue); // temperature [C] in user's application
     ...
     NaClSublimationCurve naclboil(t); 
     ...
     // here, t may be updated
     ...
     cout << "new NaCl sublimation pressure: " << naclboil.VaporPressure() << "Pa\n"; // compute and output vapor pressure on sublimation curve [Pa] for new temperature

     @endcode

     @section NaClSublimationCurve_h_issues Known issues

     The underlying equations are valid only in a restricted temperature-pressure range; range checking and error handling has not yet been implemented

     @section NaClSublimationCurve_h_testing Testing

     tested against CSP version (ok), which in turn was tested in the period before publication in 2007, prior to writing this documentation, no details are available anymore
  */
  
}//csmp
#endif
