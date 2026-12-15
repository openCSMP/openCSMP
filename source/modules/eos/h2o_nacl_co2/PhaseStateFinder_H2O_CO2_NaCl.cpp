// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "PhaseStateFinder_H2O_CO2_NaCl.h"
#include "HaliteLiquidus.h"
#include "EOS_CO2H2ONaCl_Spycher2004.h"
#include "ConvertConcentrationUnitsNaCl.h"
#include "ErrorHandler.h"

// #define PHASESTATEFINDER_H2O_CO2_NACL_DEBUG

namespace csmp {

PhaseStateFinder_H2O_CO2_NaCl::PhaseStateFinder_H2O_CO2_NaCl( const double& t, const double& p,
                                                              const double& total_mass,
                                                              const double& massfraction_h2o,
                                                              const double& massfraction_co2,
                                                              const double& massfraction_nacl ) :
    t(t),
    p(p),
    total_mass(total_mass),
    bulk_massfraction_h2o(massfraction_h2o),
    bulk_massfraction_co2(massfraction_co2),
    bulk_massfraction_nacl(massfraction_nacl),
    mystate(SYSTEM_STATE::undefined),
    liquidus(t,p)
{
}





SYSTEM_STATE PhaseStateFinder_H2O_CO2_NaCl::Equilibrate()
{
    // 1. Basic conversions for internal use
    // a) mass to mole fractions of bulk composition and check for consistency
    bulk_xh2o   = bulk_massfraction_h2o/molar_mass_h2o;
    bulk_xco2   = bulk_massfraction_co2/molar_mass_co2;
    bulk_xnacl  = bulk_massfraction_nacl/molar_mass_nacl;
    double molenorm = bulk_xh2o + bulk_xco2 + bulk_xnacl;
    bulk_xh2o  /= molenorm;
    bulk_xco2  /= molenorm;
    bulk_xnacl /= molenorm;
    if(fabs(bulk_xh2o+bulk_xco2+bulk_xnacl-1.) > 2.*std::numeric_limits<double>::epsilon())
    {
        std::cerr << "Error PhaseStateFinder_H2O_CO2_NaCl::Equilibrate() :\n";
        std::cerr << "Some of mole fractions of bulk composition differs from 1 beyond numeric precision.\n";
        std::cerr << "Actual difference is " << bulk_xh2o+bulk_xco2+bulk_xnacl-1. << std::endl;
        std::cerr << "Please enter any character to continue or terminate the program : "; char mychar; std::cin >> mychar;
    }
    // b) Cartesian coordinates of bulk composition: x_bulkcomp, y_bulkcomp
    ConvertMolefractionToCartesian(x_bulkcomp, y_bulkcomp, bulk_xh2o, bulk_xco2, bulk_xnacl);


    // 2. Finding the phase state. In this version we simply check each state one after the other
    //    until the correct one has been found. In that case, fluid properties etc. are computed and
    //    the job is done.
    //
    //    Todo for speed-up?:
    //    For fastest state finding, starting with the previous state as guess and
    //    then using the info obtained in EvaluateFractionsInTriangularRegion()
    //    seems a good candidate for the fastest route. For now I did not put
    //    any priority on this.

    bool equilibrated{false};

    // some convenient variables
    double molar_mass_aq, molar_mass_carb;
    double massnorm;
    double moleFractionOfCarbonicPhase;
    double moleFractionOfAqueousPhase;

    // 0. Maybe we should  perform also checks for pure phases H2O, CO2, NaCl for completeness
    // 1. Salt-free system, includes carbonic phase, H2O-CO2, and aqueous phase
//    cout << "Testing salt-free ...\n";
    if( fabs(bulk_xnacl) < 2.*std::numeric_limits<double>::epsilon() ) // my best guess of how to check for "essentially zero" salt
    {
        double xco2  = eos.x_Co2(p,t,0.0);
        double yh2o  = eos.y_H2o(p,t,0.0);
        if(bulk_xh2o <= yh2o) // carbonic phase only, all h2o dissolved in there
        {
            mystate   = SYSTEM_STATE::carb;
            massAqueousPhase_  = 0.0;
            massCarbonicPhase_ = total_mass;
            massHalite_        = 0.0;
            rho_carb_  = eos.Rho_CarbonicPhase(p,t);
            mu_carb_   = eos.mu_CarbonicPhase(p,t);
            beta_carb_ = eos.C_CarbonicPhase(p,t);
            Y_h2o_     = bulk_xh2o*molar_mass_h2o;
            Y_co2_     = bulk_xco2*molar_mass_co2;
            massnorm   = Y_h2o_ + Y_co2_;
            Y_h2o_    /= massnorm;
            Y_co2_     = 1.-Y_h2o_;
            // set all aqueous properties to zero
            X_h2o_     = std::numeric_limits<double>::quiet_NaN();
            X_co2_     = std::numeric_limits<double>::quiet_NaN();
            X_nacl_    = std::numeric_limits<double>::quiet_NaN();
            rho_aq_    = std::numeric_limits<double>::quiet_NaN();
            mu_aq_     = std::numeric_limits<double>::quiet_NaN();
            beta_aq_   = std::numeric_limits<double>::quiet_NaN();
            D_Co2_     = std::numeric_limits<double>::quiet_NaN();
            return mystate;
        }
        else if(bulk_xco2 <= xco2) // aqeuous phase only, all CO2 dissolved
        {
            mystate = SYSTEM_STATE::aq;
            massAqueousPhase_   = total_mass;
            massCarbonicPhase_  = 0.0;
            massHalite_         = 0.0;
            rho_aq_    = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, 0. ),bulk_xco2);
            mu_aq_     = eos.mu_AqueousPhase( p, t, 0. );
            beta_aq_   = eos.C_AqueousPhase(p,t,0.);
            X_h2o_     = bulk_xh2o*molar_mass_h2o;
            X_co2_     = bulk_xco2*molar_mass_co2;
            massnorm   = X_h2o_ + X_co2_;
            X_h2o_    /= massnorm;
            X_co2_     = 1.-X_h2o_;
            X_nacl_    = 0.;
            D_Co2_     = eos.D_Co2( p, t, 0.0 );
            Y_h2o_     = std::numeric_limits<double>::quiet_NaN();
            Y_co2_     = std::numeric_limits<double>::quiet_NaN();
            rho_carb_  = std::numeric_limits<double>::quiet_NaN();
            mu_carb_   = std::numeric_limits<double>::quiet_NaN();
            beta_carb_ = std::numeric_limits<double>::quiet_NaN();
            return mystate;
        }
        else
        {
            mystate = SYSTEM_STATE::aq_carb;
            moleFractionOfCarbonicPhase  = (bulk_xco2-xco2)/(1.-yh2o-xco2);
            moleFractionOfAqueousPhase   = 1.0-moleFractionOfCarbonicPhase;
            molar_mass_carb              = yh2o*molar_mass_h2o+(1.0-yh2o)*molar_mass_co2;
            molar_mass_aq                = xco2*molar_mass_co2 + (1.0-xco2)*molar_mass_h2o;
            massnorm                     = moleFractionOfCarbonicPhase*molar_mass_carb + moleFractionOfAqueousPhase*molar_mass_aq;
            massAqueousPhase_            = moleFractionOfAqueousPhase*molar_mass_aq/massnorm*total_mass;
            massCarbonicPhase_           = total_mass-massAqueousPhase_;
            massHalite_                  = 0.0;
            Y_h2o_                       = yh2o*molar_mass_h2o/molar_mass_carb;
            Y_co2_                       = 1.0-Y_h2o_;
            X_co2_                       = xco2*molar_mass_co2/molar_mass_aq;
            X_h2o_                       = 1.0-X_co2_;
            X_nacl_                      = 0.0;
            rho_aq_                      = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, 0. ),xco2);
            mu_aq_                       = eos.mu_AqueousPhase( p, t, 0. );
            beta_aq_                     = eos.C_AqueousPhase(p,t,0.);
            rho_carb_                    = eos.Rho_CarbonicPhase(p,t);
            mu_carb_                     = eos.mu_CarbonicPhase(p,t);
            beta_carb_                   = eos.C_CarbonicPhase(p,t);
            D_Co2_                       = eos.D_Co2( p, t, 0.0 );
            return mystate;
        }
    }

    // Now the four triangular regions; I avoided looping just for my own clarity
    // This code can clearly be simplified
    // NOTICE THAT THE FOURTH (aq_carb) IS DIFFERENT AS THERE ARE ONLY TWO (NOT THREE) PHASES AND
    // THEIR COMPOSITIONS ARE A FUNCTION OF THE BULK COMPOSITION
//    cout << "Testing aq_salt ...\n";
    mystate = SYSTEM_STATE::aq_salt;
    SetCornerPointsTriangularRegions(mystate);
    equilibrated = EvaluateFractionsInTriangularRegion();
    if(equilibrated)
    {
#if defined(DEBUG) && defined(PHASESTATEFINDER_H2O_CO2_NACL_DEBUG)
        cerr << "PhaseStateFinder_H2O_CO2_NaCl::Equilibrate: Point is in aq_salt\n";
#endif
        // First, compute composition of aqueous phase, which is the weighted sum/average of corners a+b
        molenorm                    = weight_phase_a + weight_phase_b;
        double xnacl                = (weight_phase_a*xsat + weight_phase_b*corner_xnacl[1])/molenorm;
        double xh2o                 = (weight_phase_a*(1.0-xsat) + weight_phase_b*corner_xh2o[1])/molenorm;
        double xco2                 = 1.0-xnacl-xh2o;
        molar_mass_aq               = xco2*molar_mass_co2 + xh2o*molar_mass_h2o + xnacl*molar_mass_nacl;
        X_h2o_                      = xh2o*molar_mass_h2o/molar_mass_aq;
        X_co2_                      = xco2*molar_mass_co2/molar_mass_aq;
        X_nacl_                     = xnacl*molar_mass_nacl/molar_mass_aq;
        const double mnacl2         = xnacl*55.508/xh2o;
        rho_aq_                     = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, mnacl2 ),xco2);
        mu_aq_                      = eos.mu_AqueousPhase( p, t, mnacl2 );
        beta_aq_                    = eos.C_AqueousPhase(p,t,mnacl2);
        D_Co2_                      = eos.D_Co2( p, t, mnacl2 );
        massnorm                    = molenorm*molar_mass_aq + weight_phase_c*molar_mass_nacl;
        massAqueousPhase_           = molenorm*molar_mass_aq/massnorm*total_mass;
        massCarbonicPhase_          = 0.0;
        massHalite_                 = total_mass-massAqueousPhase_;
        Y_h2o_     = std::numeric_limits<double>::quiet_NaN();
        Y_co2_     = std::numeric_limits<double>::quiet_NaN();
        rho_carb_  = std::numeric_limits<double>::quiet_NaN();
        mu_carb_   = std::numeric_limits<double>::quiet_NaN();
        beta_carb_ = std::numeric_limits<double>::quiet_NaN();
        return mystate;
    }

    else mystate = SYSTEM_STATE::aq_carb_salt;
//    cout << "Testing aq_carb_salt ...\n";
    SetCornerPointsTriangularRegions(mystate);
    equilibrated = EvaluateFractionsInTriangularRegion();
    if(equilibrated)
    {
#if defined(DEBUG) && defined(PHASESTATEFINDER_H2O_CO2_NACL_DEBUG)
        cerr << "PhaseStateFinder_H2O_CO2_NaCl::Equilibrate: Point is in aq_carb_salt\n";
#endif
        MoleToMassfractionAtTriangularCorners();
        X_h2o_             = corner_massfraction_h2o[a];
        X_co2_             = corner_massfraction_co2[a];
        X_nacl_            = corner_massfraction_nacl[a];
        Y_h2o_             = corner_massfraction_h2o[b];
        Y_co2_             = corner_massfraction_co2[b];
        molar_mass_aq      = corner_xh2o[a]*molar_mass_h2o + corner_xco2[a]*molar_mass_co2 + corner_xnacl[a]*molar_mass_nacl;
        molar_mass_carb    = corner_xh2o[b]*molar_mass_h2o + corner_xco2[b]*molar_mass_co2;
        massnorm           = weight_phase_a*molar_mass_aq + weight_phase_b*molar_mass_carb +weight_phase_c*molar_mass_nacl;
        massAqueousPhase_  = weight_phase_a*molar_mass_aq/massnorm*total_mass;
        massCarbonicPhase_ = weight_phase_b*molar_mass_carb/massnorm*total_mass;
        massHalite_        = total_mass - massAqueousPhase_ - massCarbonicPhase_;
        const double mnacl2 = corner_xnacl[a]*55.508/corner_xh2o[a]; // get molality in aqueous phase
        rho_aq_            = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, mnacl2 ),corner_xco2[a]);
        mu_aq_             = eos.mu_AqueousPhase( p, t, mnacl2 );
        beta_aq_           = eos.C_AqueousPhase(p,t,mnacl2 );
        D_Co2_             = eos.D_Co2( p, t, mnacl2 );
        rho_carb_          = eos.Rho_CarbonicPhase(p,t);
        mu_carb_           = eos.mu_CarbonicPhase(p,t);
        beta_carb_         = eos.C_CarbonicPhase(p,t);
        return mystate;
    }

    else mystate = SYSTEM_STATE::carb_salt;
//    cout << "Testing carb_salt ...\n";
    SetCornerPointsTriangularRegions(mystate);
    equilibrated = EvaluateFractionsInTriangularRegion();
    if(equilibrated)
    {
#if defined(DEBUG) && defined(PHASESTATEFINDER_H2O_CO2_NACL_DEBUG)
        cerr << "PhaseStateFinder_H2O_CO2_NaCl::Equilibrate: Point is in carb_salt\n";
#endif
        // First, compute composition of carbonic phase, which is the weighted sum/average of corners a+b
        molenorm                    = weight_phase_a + weight_phase_b;
        double xh2o                 = (weight_phase_a*corner_xh2o[a] + weight_phase_b*corner_xh2o[b])/molenorm;
        double xco2                 =  1.0-xh2o;
        molar_mass_carb             =  xco2*molar_mass_co2 + xh2o*molar_mass_h2o;
        Y_h2o_                      =  xh2o*molar_mass_h2o/molar_mass_carb;
        Y_co2_                      =  xco2*molar_mass_co2/molar_mass_carb;
        massnorm                    = molenorm*molar_mass_carb + weight_phase_c*molar_mass_nacl;
        massAqueousPhase_           = 0.0;
        massCarbonicPhase_          = molenorm*molar_mass_carb/massnorm*total_mass;
        massHalite_                 = total_mass-massCarbonicPhase_;
        rho_carb_                   = eos.Rho_CarbonicPhase(p,t);
        mu_carb_                    = eos.mu_CarbonicPhase(p,t);
        beta_carb_                  = eos.C_CarbonicPhase(p,t);
        X_h2o_     = std::numeric_limits<double>::quiet_NaN();
        X_co2_     = std::numeric_limits<double>::quiet_NaN();
        X_nacl_    = std::numeric_limits<double>::quiet_NaN();
        rho_aq_    = std::numeric_limits<double>::quiet_NaN();
        mu_aq_     = std::numeric_limits<double>::quiet_NaN();
        beta_aq_   = std::numeric_limits<double>::quiet_NaN();
        D_Co2_     = std::numeric_limits<double>::quiet_NaN();
        return mystate;
    }

    else mystate = SYSTEM_STATE::aq_carb;
//    cout << "Testing aq_carb ...\n";
    SetCornerPointsTriangularRegions(mystate);
    equilibrated = EvaluateFractionsInTriangularRegion(); // This is ok but we are not yet done if equilibrated
    if(equilibrated)
    {
#if defined(DEBUG) && defined(PHASESTATEFINDER_H2O_CO2_NACL_DEBUG)
        cerr << "PhaseStateFinder_H2O_CO2_NaCl::Equilibrate: Point is in aq_carb\n";
#endif
        EvaluateSaltyAqCarb(); // does all updates
        return mystate;
    }

    else // this is NOT foolproof!!! There should be a true test if we are in aqueous condition  ...
    {
        mystate = SYSTEM_STATE::aq;
        massAqueousPhase_  = total_mass;
        massCarbonicPhase_ = 0.0;
        massHalite_        = 0.0;
        double xh2o        = bulk_xh2o;
        double xco2        = bulk_xco2;
        double xnacl       = bulk_xnacl;
        const double mnacl2 = xnacl*55.508/xh2o;
        rho_aq_            = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, mnacl2 ),xco2);
        mu_aq_             = eos.mu_AqueousPhase( p, t, mnacl2 );
        beta_aq_           = eos.C_AqueousPhase(p,t,mnacl2 );
        X_h2o_             = bulk_massfraction_h2o;
        X_co2_             = bulk_massfraction_co2;
        X_nacl_            = bulk_massfraction_nacl;
        D_Co2_     = eos.D_Co2( p, t, mnacl2 );
        Y_h2o_     = std::numeric_limits<double>::quiet_NaN();
        Y_co2_     = std::numeric_limits<double>::quiet_NaN();
        rho_carb_  = std::numeric_limits<double>::quiet_NaN();
        mu_carb_   = std::numeric_limits<double>::quiet_NaN();
        beta_carb_ = std::numeric_limits<double>::quiet_NaN();
        return mystate;
    }
}

void PhaseStateFinder_H2O_CO2_NaCl::EvaluateSaltyAqCarb()
{
    xsat = liquidus.MoleFractionNaCl();
    msat = XNaCl2Molal(xsat);

    // define cartesian coordinates of aqueous saturation point (xaqsat,yaqsat)
    double mco2 = eos.m_Co2(p,t,msat);
    double xco2 = mco2/(55.508+2.0*msat+mco2); // CAUTION: the factor 2 is a fix for Spycher's convention. I hope it is correct
    double xh2o = 55.508/(55.508+msat+mco2); // here that factor is NOT needed ...!
    double xnacl = 1.-xh2o-xco2;
    double xaqsat,yaqsat;
    ConvertMolefractionToCartesian(xaqsat, yaqsat, xh2o, xco2, xnacl);
    // scaling factor to convert between xnacl and cartesian y coordinate: y = xnacl*scale
    double scale = nacl_y; double scale2 = scale*scale;
    // define more points
    double xco2_carb_0 = 1.0-eos.y_H2o(p,t,0.); double xco2_carb_0_2 = xco2_carb_0*xco2_carb_0;
    double xco2_aq_0 = eos.x_Co2(p,t,0.);
    const double B = -1.73966; // a fit, valid for all t and p
    const double A = (xaqsat-xco2_aq_0)/(yaqsat); double A2 = A*A; // specific for t and p
    // next one is a Maple evaluation, can certainly be simplified
    double y2 = y_bulkcomp; double x2 = x_bulkcomp;
    double y2_2 = y2*y2; double x2_2 =x2*x2;
    double B2y2 = B*B*y2*y2;
    double twoBscaley2 = 2.*B*scale*y2;
    double twoBscaley2xcarb = twoBscaley2*xco2_carb_0;
    double Ay2         = A*y2;
    double xnacl_aq1 = (-0.5)/(scale*B*(xco2_carb_0-1.));
    xnacl_aq1       *=    ( A*scale*y2 +B*(- y2*xco2_carb_0 + y2) + scale*(- x2 + xco2_carb_0)
                            - sqrt( A2*scale2*y2_2 + Ay2*(-twoBscaley2*xco2_carb_0 + twoBscaley2)
                                    + B2y2*(xco2_carb_0_2-2*xco2_carb_0+1.)
                                    + scale2*(- 2.*Ay2*x2 + 2.*Ay2*xco2_carb_0 + x2_2 - 2.*x2*xco2_carb_0 + xco2_carb_0_2 )
                                    + twoBscaley2xcarb*(x2 - 2.*xco2_aq_0 + xco2_carb_0)
                                    + twoBscaley2*(2.*xco2_aq_0-xco2_carb_0 - x2)
                                    )
                            );

    // Convert result to cartesian coordinates for aqueous phase
    // backup variables: x2, y2 could be used instead, this looks cleaner
    double backup_x2 = x_bulkcomp;
    double backup_y2 = y_bulkcomp;
    x_bulkcomp = xco2_aq_0+A*(xnacl_aq1*scale);
    y_bulkcomp = xnacl_aq1*scale;
    double x1(x_bulkcomp);
    // Now convert to mole fractions of aqueous phase
    SetCornerPointsTriangularRegions( SYSTEM_STATE::full );
    EvaluateFractionsInTriangularRegion();
    corner_xh2o[0]  = weight_phase_a;
    corner_xco2[0]  = weight_phase_b;
    corner_xnacl[0] = weight_phase_c;
    x_bulkcomp = backup_x2;
    y_bulkcomp = backup_y2;

    // Now mole fractions of carbonic phase;
    corner_xco2[1] = xco2_carb_0*(1.+B*xnacl_aq1)-B*xnacl_aq1;
    corner_xh2o[1] = 1.0-corner_xco2[1];

    // Now get weights of phases
    double weightaq   = (corner_xco2[1]-x_bulkcomp)/(corner_xco2[1]-x1);
    double weightcarb = (1.0-weightaq);

    double molar_mass_aq, molar_mass_carb;
    double massnorm;

    molar_mass_aq      = corner_xh2o[0]*molar_mass_h2o + corner_xco2[0]*molar_mass_co2 + corner_xnacl[0]*molar_mass_nacl;
    molar_mass_carb    = corner_xh2o[1]*molar_mass_h2o + corner_xco2[1]*molar_mass_co2;
    massnorm           = weightaq*molar_mass_aq + weightcarb*molar_mass_carb;
    massCarbonicPhase_ = weightcarb*molar_mass_carb/massnorm*total_mass;
    massAqueousPhase_  = weightaq*molar_mass_aq/massnorm*total_mass;
    massHalite_        = 0.0;
    //const double mnacl = corner_xnacl[0]*55.508/corner_xh2o[0];
    X_h2o_             = corner_xh2o[0]*molar_mass_h2o/molar_mass_aq;
    Y_h2o_             = corner_xh2o[1]*molar_mass_h2o/molar_mass_carb;
    X_co2_             = corner_xco2[0]*molar_mass_co2/molar_mass_aq;
    Y_co2_             = corner_xco2[1]*molar_mass_co2/molar_mass_carb;
    X_nacl_            = corner_xnacl[0]*molar_mass_nacl/molar_mass_aq;
    rho_aq_            = eos.densityAqueousPhase(eos.volumePartialMolarCo2(t),eos.densityBrine( p, t, mnacl ),corner_xco2[0]);
    mu_aq_             = eos.mu_AqueousPhase( p, t, mnacl);
    beta_aq_           = eos.C_AqueousPhase(p,t,mnacl);
    rho_carb_          = eos.Rho_CarbonicPhase(p,t);
    mu_carb_           = eos.mu_CarbonicPhase(p,t);
    beta_carb_         = eos.C_CarbonicPhase(p,t);
    D_Co2_     = eos.D_Co2( p, t, mnacl );
    return;
}

void PhaseStateFinder_H2O_CO2_NaCl::MoleToMassfractionAtTriangularCorners()
{
    for(int i = 0; i < 3; ++i)
    {
        corner_massfraction_h2o[i]   = corner_xh2o[i]*molar_mass_h2o;
        corner_massfraction_co2[i]   = corner_xco2[i]*molar_mass_co2;
        corner_massfraction_nacl[i]  = corner_xnacl[i]*molar_mass_nacl;
        const double massnorm        = corner_massfraction_h2o[i] + corner_massfraction_co2[i] + corner_massfraction_nacl[i];
        corner_massfraction_h2o[i]  /= massnorm;
        corner_massfraction_co2[i]  /= massnorm;
        corner_massfraction_nacl[i] /= massnorm;
    }
}


void PhaseStateFinder_H2O_CO2_NaCl::ConvertMolefractionTriangularCornersToCartesian(corner mycorner)
{
    ConvertMolefractionToCartesian(x[mycorner], y[mycorner], corner_xh2o[mycorner], corner_xco2[mycorner], corner_xnacl[mycorner]);
}


void PhaseStateFinder_H2O_CO2_NaCl::ConvertMolefractionToCartesian( double& param_x, double& param_y, double xh2o, double xco2, double xnacl)
{
    param_x = xh2o*h2o_x + xco2*co2_x + xnacl*nacl_x;
    param_y = xh2o*h2o_y + xco2*co2_y + xnacl*nacl_y;
}

void PhaseStateFinder_H2O_CO2_NaCl::InputComposition()
{
    std::cout << "Please enter mole fractions at point of interest (xnacl will be computed from xh2o and xco2):\n";
    std::cout << "xh2o = "; std::cin >> bulk_xh2o;
    std::cout << "xco2 = "; std::cin >> bulk_xco2;
    bulk_xnacl = 1.0-bulk_xh2o-bulk_xco2;
    ConvertMolefractionToCartesian(x_bulkcomp, y_bulkcomp, bulk_xh2o, bulk_xco2, bulk_xnacl);
}



void PhaseStateFinder_H2O_CO2_NaCl::InputXcompYcomp()
{
    std::cout << "x = "; std::cin >> x_bulkcomp;
    std::cout << "y = "; std::cin >> y_bulkcomp;
}



bool PhaseStateFinder_H2O_CO2_NaCl::EvaluateFractionsInTriangularRegion()
{
    weight_phase_b = -(x[0]*(y[2]-y_bulkcomp) + x[2]*(-y[0]+y_bulkcomp) + x_bulkcomp*(y[0]-y[2]));
    weight_phase_b /= (x[0]*(y[1]-y[2]) + x[1]*(-y[0]+y[2])+x[2]*(y[0]-y[1]));

    weight_phase_a = -(weight_phase_b*y[1]+y[2]*(-weight_phase_b+1.)-y_bulkcomp)/(y[0]-y[2]);
    weight_phase_c = 1.0 - weight_phase_b - weight_phase_a;
    /* epsilon seems too strict?
    if(weight_phase_b >= -std::numeric_limits<double>::epsilon() &&
       weight_phase_a >= -std::numeric_limits<double>::epsilon() &&
       weight_phase_c >= -std::numeric_limits<double>::epsilon() ) return true;
    */   
    if(weight_phase_b >= -1.0e-6 &&
       weight_phase_a >= -1.0e-6 &&
       weight_phase_c >= -1.0e-6 ) return true;       
    
    // if one of the weights is negative, the point is outside the triangle
    // it should be possible to identify then the next region to search!
    return false;
}



void PhaseStateFinder_H2O_CO2_NaCl::SetCornerPointsTriangularRegions( SYSTEM_STATE state ) // tested 1.1.19, TD
{
    xsat = liquidus.MoleFractionNaCl();
    msat = XNaCl2Molal(xsat);
    double mco2,yh2o;

    switch(state)
    {
    case SYSTEM_STATE::aq_salt :
        corner_xh2o[0]=1.0-xsat; corner_xco2[0]=0.0; corner_xnacl[0]=xsat;
        ConvertMolefractionTriangularCornersToCartesian(a);
        mco2 = eos.m_Co2(p,t,msat);
        corner_xco2[1] = mco2/(55.508+2.0*msat+mco2); // CAUTION: the factor 2 is a fix for Spycher's convention. I hope it is correct
        corner_xh2o[1] = 55.508/(55.508+msat+mco2);
        corner_xnacl[1] = 1.-corner_xh2o[1]-corner_xco2[1];
        ConvertMolefractionTriangularCornersToCartesian(b);
        corner_xh2o[2] = 0.; corner_xco2[2]=0.; corner_xnacl[2]=1.;
        x[2] = nacl_x; y[2] = nacl_y;
        break;
    case SYSTEM_STATE::carb_salt :
        yh2o = corner_xh2o[0]=eos.y_H2o(p,t,msat); corner_xco2[0]=1.0-yh2o; corner_xnacl[0]=0.;
        ConvertMolefractionTriangularCornersToCartesian(a);
        corner_xh2o[1]=0.; corner_xco2[1]=1.; corner_xnacl[1]=0.;
        corner_xh2o[2]=0.; corner_xco2[2]=0.; corner_xnacl[2]=1.;
        x[1] = co2_x; y[1] = co2_y;
        x[2] = nacl_x; y[2] = nacl_y;
        break;
    case SYSTEM_STATE::aq_carb_salt :
        mco2 = eos.m_Co2(p,t,msat);
        corner_xco2[0] = mco2/(55.508+2.0*msat+mco2); // CAUTION: the factor 2 is a fix for Spycher's convention. I hope it is correct
        corner_xh2o[0] = 55.508/(55.508+msat+mco2);
        corner_xnacl[0] = 1.-corner_xco2[0]-corner_xh2o[0];
        ConvertMolefractionTriangularCornersToCartesian(a);
        corner_xh2o[1] = eos.y_H2o(p,t,msat);
        corner_xco2[1] = 1.0-corner_xh2o[1];
        corner_xnacl[1]= 0.0;
        ConvertMolefractionTriangularCornersToCartesian(b);
        corner_xh2o[2]=0.;
        corner_xco2[2]=0.;
        corner_xnacl[2]=1.;
        x[2] = nacl_x; y[2] = nacl_y;
        break;
    case SYSTEM_STATE::aq_carb :
        corner_xco2[0]  = eos.x_Co2(p,t,0.0);
        corner_xh2o[0]  = 1.0 - corner_xco2[0];
        corner_xnacl[0] = 0.0;
        ConvertMolefractionTriangularCornersToCartesian(a);
        corner_xh2o[1] = eos.y_H2o(p,t,msat);
        corner_xco2[1] = 1.0-corner_xh2o[1];
        corner_xnacl[1]= 0.0;
        ConvertMolefractionTriangularCornersToCartesian(b);
        mco2 = eos.m_Co2(p,t,msat);
        corner_xco2[2]  = mco2/(55.508+2.0*msat+mco2); // CAUTION: the factor 2 is a fix for Spycher's convention. I hope it is correct
        corner_xh2o[2]  = 55.508/(55.508+msat+mco2);
        corner_xnacl[2] = 1.-corner_xco2[2]-corner_xh2o[2];
        ConvertMolefractionTriangularCornersToCartesian(c);
        break;
    case SYSTEM_STATE::full:
        corner_xh2o[0]=1.; corner_xco2[0]=0.; corner_xnacl[0]=0.;
        corner_xh2o[1]=0.; corner_xco2[1]=1.; corner_xnacl[1]=0.;
        corner_xh2o[2]=0.; corner_xco2[2]=0.; corner_xnacl[2]=1.;
        x[0] = h2o_x; y[0] = h2o_y;
        x[1] = co2_x; y[1] = co2_y;
        x[2] = nacl_x; y[2] = nacl_y;
        break;
    default:
        std::cerr << "ERROR: PhaseStateFinder_H2O_CO2_NaCl::SetCornerPointsTriangularRegions(state mystate):\n";
        std::cerr << "parameter mystate must be aq_salt (=3), carb_salt (=5), or aq_carb_salt (=6)\n";
        std::cerr << "state provided was " << parseState(mystate) << std::endl;
    }
    return;
}



void PhaseStateFinder_H2O_CO2_NaCl::DisplayFractions( SYSTEM_STATE state )
{
    SetCornerPointsTriangularRegions(state);
    double xh2o,xco2,xnacl;
    std::cout << "xh2o : "; std::cin >> xh2o;
    std::cout << "xco2 : "; std::cin >> xco2;
    xnacl = 1.0-xh2o-xco2;
    std::cout << "xnacl: " << xnacl << std::endl;
    ConvertMolefractionToCartesian(x_bulkcomp, y_bulkcomp, xh2o, xco2, xnacl);
    EvaluateFractionsInTriangularRegion();
}



/**
    Reports the system state as a string.
    State refers to how many phases co-exist and what they are composed of.
    See phase diagram from Thomas.
 
    @attention the aqueous phase can contain various amounts of dissolved salt.
*/
std::string parseState( SYSTEM_STATE phase_state )
 {
    if ( phase_state == SYSTEM_STATE::aq ) return "aqueous phase only";
    if ( phase_state == SYSTEM_STATE::carb ) return "carbonic phase only";
    if ( phase_state == SYSTEM_STATE::salt ) return "solid salt only";
    if ( phase_state == SYSTEM_STATE::aq_salt ) return "aqueous + salt phase";
    if ( phase_state == SYSTEM_STATE::aq_carb ) return "aqueous + carbonic phase";
    if ( phase_state == SYSTEM_STATE::carb_salt ) return "carbonic + salt phase";
    if ( phase_state == SYSTEM_STATE::aq_carb_salt ) return "aqueous + carbonic + salt phase";
    if ( phase_state == SYSTEM_STATE::full ) return "full system";
    if ( phase_state == SYSTEM_STATE::undefined ) return "undefined";

    return "parseState (H2O-CO2-NaCl system): failed to apply any conversion of system state to string.";
 }






/** Out()

    const double& t;
    const double& p;
    const double& total_mass;
    const double& bulk_massfraction_h2o;
    const double& bulk_massfraction_co2;
    const double& bulk_massfraction_nacl;

    const double PI;
    const double h2o_x;
    const double h2o_y;
    const double co2_x;
    const double co2_y;
    const double nacl_x;
    const double nacl_y;
    const double molar_mass_h2o;
    const double molar_mass_co2;
    const double molar_mass_nacl;
    const double moles_in_kg_h2o;

    double weight_phase_a,weight_phase_b,weight_phase_c; // weights (mole-based) of phases on corner points in triangular regions
    double bulk_xh2o,bulk_xco2,bulk_xnacl;               // mole fractions of bulk composition
    double bulk_mnacl;                                   // molality of NaCl for the bulk composition
    double x_bulkcomp,y_bulkcomp;                        // cartesian coordinates of bulk composition
    double x[3],y[3];                                    // corner points of triangular regions within phase diagram
    double m;
    double xsat, msat, mnacl;

    // SKM FIX - there were 2 versions of total mass. This one is disambiguated by underscore for class member
    //double total_mass;

    double massCarbonicPhase_;
    double rho_carb_;
    double mu_carb_;
    double beta_carb_;
    double Y_h2o_;
    double Y_co2_;

    double massAqueousPhase_;
    double rho_aq_;
    double mu_aq_;
    double beta_aq_;
    double X_h2o_;
    double X_co2_;
    double X_nacl_;
    double D_Co2_;

    double massHalite_;

*/
void PhaseStateFinder_H2O_CO2_NaCl::Out( bool print_private_state ) const
 {
    std::cout <<"\nPhaseStateFinder_H2O_CO2_NaCl::Out: current values:";
     // Access to results, always run Equilibrate before
    std::cout <<"\n\tmass of carbonic phase (kg): "<<  massCarbonicPhase();
    std::cout <<"\n\tdensity (kg/m3):             "<<  rho_carb();
    std::cout <<"\n\tviscosity (Pa.s):            "<<  mu_carb();
    std::cout <<"\n\tcompressibility (1/Pa):      "<<  beta_carb();
    std::cout <<"\n\tmass fraction CO2:           "<<  Y_co2();
    std::cout <<"\n\tmass fraction H2O:           "<<  Y_h2o();

    std::cout <<"\n\tmass of aqueous phase (kg):  "<<  massAqueousPhase();
    std::cout <<"\n\tdensity (kg/m3):             "<<  rho_aq();
    std::cout <<"\n\tviscosity (Pa.s):            "<<  mu_aq();
    std::cout <<"\n\tcompressibility (1/Pa):      "<<  beta_aq();
    std::cout <<"\n\tmass fraction H2O:           "<<  X_h2o();
    std::cout <<"\n\tmass fraction CO2:           "<<  X_co2();
    std::cout <<"\n\tmass fraction NaCl:          "<<  X_nacl();
    std::cout <<"\n\tdiffusivity of CO2 (m2/s):   "<<  D_Co2();

    std::cout <<"\n\tmass of halite (salt) (kg):  "<<  massHalite();
 
    if ( print_private_state )
     std::cerr <<"\nPhaseStateFinder_H2O_CO2_NaCl::Out: private state cannot be printed yet.\n";
    
} // end Out


} // end csmp
