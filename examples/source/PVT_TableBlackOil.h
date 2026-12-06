// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_PVT_TABLE_BLACK_OIL_H
#define CSMP_PVT_TABLE_BLACK_OIL_H

/*
   Use of PVT tables exported from Petroleum Experts (*.ptb, read by csmp::FluidPropertyLookupTable, SI units)
   for undersaturated black-oil properties:

   - blackOilCorrelationInputsFromPVTTable(): initialises the input properties of the black-oil correlations
     (csmp::BO_PropertyCalculator) from a PVT table;
   - PVT_TableBO_PropertyCalculator: provides the tabulated properties through the same interface as the
     correlations (csmp::BO_PropertyCalculatorInterface), e.g. for csmp::BO_LookupVisitor.

   Both apply to undersaturated oil, i.e. to pressures above the bubble point, where no separate gas phase exists.
   Example of use: PressureDependentBlackOilProperties_Example.

   Required layout of the PVT table (as read by csmp::FluidPropertyLookupTable::LoadTableFromFile(), which checks
   none of this, so that a table with a different layout is read wrongly without warning):
   - black-oil export of the PVT software of Petroleum Experts in field units (psia, F, cP, lb/ft3, 1/psi),
     with a single table ("NUMBER OF TABLES" 1) for a single temperature
   - the table header (table number, number of rows, temperature in F, bubble-point pressure in psia) on line 55
     of the file, followed by one line per pressure, in increasing pressure order
   - the columns in the order PRES GOR OFVF OVIS ODEN OCOM GFVF GVIS ZFAC GDEN, as in 'BlackOilProject.ptb'
     (compare the header of your file with that of 'BlackOilProject.ptb')
   csmp::FluidPropertyLookupTable converts the values to SI units (Pa, Pa s, kg/m3, 1/Pa); GOR and FVF are unchanged.
*/

#include "FluidPropertyLookupTable.h"
#include "UndersaturatedBOCorrelations.h"
#include "Exception.h"

#include <array>
#include <cmath>
#include <iostream>
#include <string>

namespace csmp {

/// column indices of csmp::FluidPropertyLookupTable::BOLookup (see FluidPropertyLookupTable.cpp)
enum PVT_TableColumn : size_t { PVT_PRESSURE = 0, PVT_GOR = 1, PVT_OIL_FVF = 2, PVT_OIL_VISCOSITY = 3,
                                PVT_OIL_DENSITY = 4, PVT_OIL_COMPRESSIBILITY = 5 };


/**
    Initialises the input properties of the black-oil correlations (csmp::BO_PropertyCalculator; field units)
    from a PVT table:

    - bubble-point pressure from the table header and, at the bubble point, the tabulated solution gas-oil ratio Rsb,
      oil formation volume factor Bob and oil viscosity
    - API gravity and gas gravity such that Standing's correlations used by csmp::BO_PropertyCalculator reproduce
      the tabulated Rs(Pb) = Rsb and oil density at the bubble point (solved by Newton iteration)
    - separator at the reference conditions of the Vasquez-Beggs correlation (100 psig = 114.7 psia, 60 F), for which
      no gas gravity correction applies; change P_sep and T_sep if the separator conditions are known

    @param table PVT table (csmp::FluidPropertyLookupTable stores its values in SI units)
    @return input properties for csmp::BO_PropertyCalculator; use table.Temperature() as temperature

    Units of the returned csmp::BO_InputProperties (field units, as required by the correlations):
    Pb [psia], Rsb [scf/STB], Bob [bbl/STB], my_ob [cP], gamma_API [degrees API], gamma_o and gamma_g [-],
    P_sep [psia], T_sep [F]. csmp::BO_PropertyCalculator::Update() itself takes the pressure in Pa and the
    temperature in degrees C and returns SI units.
*/
inline BO_InputProperties blackOilCorrelationInputsFromPVTTable( FluidPropertyLookupTable& table )
{
    constexpr double psi_to_Pa{ 6894.757 }, lbft3_to_kgm3{ 16.0185 };
    const double Pb_SI = table.BubblePointPressure();
    const double T_F   = table.Temperature() * 1.8 + 32.;

    BO_InputProperties b{};
    b.Pb    = Pb_SI / psi_to_Pa;                                     // psia
    b.Rsb   = table.IntFluidProp( Pb_SI, PVT_GOR );                  // scf/STB
    b.Bob   = table.IntFluidProp( Pb_SI, PVT_OIL_FVF );              // bbl/STB
    b.my_ob = table.IntFluidProp( Pb_SI, PVT_OIL_VISCOSITY ) * 1.e3; // Pa s -> cP
    const double rho_ob = table.IntFluidProp( Pb_SI, PVT_OIL_DENSITY ) / lbft3_to_kgm3; // lb/ft3

    // residuals: Standing's Rs(Pb)/Rsb - 1 and Standing's oil density at Pb / tabulated density - 1
    auto residuals = [&]( double API, double gamma_g ) {
        const double gamma_o = 141.5 / ( API + 131.5 );
        const double Rs_b = gamma_g * std::pow( ( 0.055 * b.Pb + 1.4 ) * std::pow( 10., 0.0125 * API )
                                                * std::pow( 10., -0.00091 * T_F ), 1.205 );
        const double rho  = ( 62.4 * gamma_o + 0.0136 * gamma_g * b.Rsb ) / b.Bob;
        return std::array<double,2>{ Rs_b / b.Rsb - 1., rho / rho_ob - 1. };
    };
    double API{ 35. }, gamma_g{ 0.8 };
    for ( int it = 0; it < 50; ++it ) {
         const auto r  = residuals( API, gamma_g );
         if ( std::fabs(r[0]) + std::fabs(r[1]) < 1.e-12 ) break;
         const double h1 = 1.e-6 * API, h2 = 1.e-6 * gamma_g;
         const auto ra = residuals( API + h1, gamma_g ), rg = residuals( API, gamma_g + h2 );
         const double J11 = ( ra[0] - r[0] ) / h1, J12 = ( rg[0] - r[0] ) / h2,
                      J21 = ( ra[1] - r[1] ) / h1, J22 = ( rg[1] - r[1] ) / h2;
         const double det = J11 * J22 - J12 * J21;
         if ( std::fabs(det) < 1.e-300 ) break;
         API     -= (  J22 * r[0] - J12 * r[1] ) / det;
         gamma_g -= ( -J21 * r[0] + J11 * r[1] ) / det;
      }
    const auto r = residuals( API, gamma_g );
    if ( !( API > 0. && gamma_g > 0. ) || std::fabs(r[0]) + std::fabs(r[1]) > 1.e-6 )
      throw csmp::Exception( ERROR, "blackOilCorrelationInputsFromPVTTable",
                             "API and gas gravity matching the PVT table at the bubble point could not be determined." );

    b.gamma_API = API;
    b.gamma_g   = gamma_g;
    b.gamma_o   = 141.5 / ( API + 131.5 );
    b.P_sep     = 114.7;   // psia
    b.T_sep     = 60.;     // F
    b.gamma_gc  = 0.;      // computed by the Vasquez-Beggs correlation from the separator conditions
    return b;
}


/**
    Black-oil properties of undersaturated oil interpolated in a PVT table (csmp::FluidPropertyLookupTable),
    provided through the interface of the black-oil correlations, e.g. for csmp::BO_LookupVisitor.

    The table is for the single temperature in its header; the temperature argument of Update() is not used.
    Above the highest tabulated pressure the table is extrapolated linearly.
*/
class PVT_TableBO_PropertyCalculator final : public BO_PropertyCalculatorInterface {
public:
    explicit PVT_TableBO_PropertyCalculator( FluidPropertyLookupTable& table )
      : table_( table ), Pb_( table.BubblePointPressure() ) {}

    /// @param P oil pressure in Pa, @param T temperature in degrees C (not used, see class description)
    void Update( double P, double /* T */ ) override {
        if ( !( P > Pb_ ) )
          throw csmp::Exception( ERROR, "PVT_TableBO_PropertyCalculator::Update",
                                 "pressure " + std::to_string(P) + " Pa is not above the bubble-point pressure "
                                 + std::to_string(Pb_) + " Pa: a separate gas phase exists." );
        density_         = table_.IntFluidProp( P, PVT_OIL_DENSITY );
        viscosity_       = table_.IntFluidProp( P, PVT_OIL_VISCOSITY );
        compressibility_ = table_.IntFluidProp( P, PVT_OIL_COMPRESSIBILITY );
    }
    double getUndersaturatedOilDensity() const override         { return density_; }          // kg/m3
    double getUndersaturatedOilCompressibility() const override { return compressibility_; }  // 1/Pa
    double getUndersaturatedOilViscosity() const override       { return viscosity_; }        // Pa s
    void   Out() const override {
        std::cout << density_ << " " << compressibility_ << " " << viscosity_ << std::endl;
    }

private:
    FluidPropertyLookupTable& table_;
    const double Pb_;
    double density_{ 0. }, viscosity_{ 0. }, compressibility_{ 0. };
};

} // namespace csmp

#endif // CSMP_PVT_TABLE_BLACK_OIL_H
