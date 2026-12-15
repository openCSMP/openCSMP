// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  PressureDependentBlackOilProperties_Example.h
//
//  Created by Lukas Mosser on 7/7/14.
//

#ifndef CSMP_PRESSURE_DEPENDENT_BLACKOIL_PROPERTIES_EXAMPLE_H
#define CSMP_PRESSURE_DEPENDENT_BLACKOIL_PROPERTIES_EXAMPLE_H

#include "Example.h"

namespace csmp {

/** @brief Hydrostatic pressure and density of undersaturated oil in a 1D oil column, with black-oil properties from a
    PVT table and from correlations initialised from it

@section PressureDependentBlackOilProperties_Example_h_purpose Purpose

Shows how accurately the black-oil correlations of CSMP++ (csmp::BO_PropertyCalculator), initialised from a laboratory
PVT table, reproduce the properties of that table (csmp::PVT_TableBO_PropertyCalculator) above the bubble point, i.e.
when the pressure is so high that no separate gas phase exists. For a significant range of pressure, the comparison is
made in a 2 km tall oil column: the hydrostatic pressure and the oil density are computed as a function of depth once
with each source of oil properties, so that their deviations can be seen directly. Users can apply the same steps to
the PVT table of their own reservoir fluid.

@section PressureDependentBlackOilProperties_Example_h_physics Physics and numerical method

Steady single-phase Darcy flow of undersaturated oil with gravity, without sources:

    ∇·( k/μ(p) ( ∇p − ρ(p) g ) ) = 0

with the oil pressure p [Pa], the permeability k [m²], the oil viscosity μ [Pa·s], the oil density ρ [kg/m³] and the
acceleration of gravity g. The datum pressure is fixed at the TOP of the column and no oil flows across its BOTTOM, so
that the solution is the hydrostatic pressure, dp/dz = ρ(p) g with the depth z. The permeability (uniform) and the
viscosity do not change this solution, but they are part of the equation.

Because ρ and μ depend on the unknown pressure, the equation is quasi-linear. It is solved by Picard iteration: solve
for p with the properties of the previous iterate, update the properties for the new p (csmp::BO_LookupVisitor at
the nodes, interpolated to the elements), and repeat until the largest pressure change is below 10⁻³ Pa (about 5 to
7 iterations). The equation is discretised by 400 linear bar elements (5 m); the element density is the mean of its
nodal densities, so the finite-element pressure equals the trapezoidal integral of ρ g dz. The small system is solved
directly (csmp::EigenSolver, sparse LU): the residual tolerance of an iterative solver leaves pressure errors of a
few Pa, below which the Picard iteration would not converge.

The column is isothermal at the datum temperature: the PVT analysis was carried out at a single temperature, the
reservoir temperature at the datum (the temperature of the table), and both sources of oil properties are compared at
this temperature.

@section PressureDependentBlackOilProperties_Example_h_model Model

- 1D model along x, which points upwards: BOTTOM (deepest point, flagged CNR1) at x = 0, TOP (shallowest point,
  flagged CNR2) at x = 2000 m. The nodal variable 'depth' gives the depth below the surface.
- Datum at the TOP: depth 2300 m, pressure 23 MPa (above the bubble point of 22.3 MPa); datum temperature 125.6 °C
  (258 F, from the table). These values and the column height are set at the beginning of Run().
- The pressure at the BOTTOM (about 34.6 MPa) must stay within the PVT table (up to 37.2 MPa), which is otherwise
  extrapolated linearly.

@section blackoil Black-oil terms used

- Bubble-point pressure Pb: pressure below which gas comes out of solution. Above Pb the oil is "undersaturated",
  i.e. a single liquid phase with all its gas dissolved. All properties in this example apply above Pb only;
  below Pb (separate gas phase) a csmp::Exception is thrown.
- Solution gas-oil ratio Rs [scf/STB]: gas dissolved per stock-tank barrel of oil; constant (= Rsb) above Pb.
- Oil formation volume factor Bo [bbl/STB]: reservoir volume of oil (with its dissolved gas) per stock-tank barrel;
  Bob is its value at Pb.
- API gravity: oil density measure at stock-tank conditions, API = 141.5/γ_o − 131.5 (γ_o = specific
  gravity of the oil relative to water); gas gravity γ_g: gas density relative to air.
- Separator pressure and temperature: conditions at which gas and oil were separated; they enter the Vasquez-Beggs
  correction of the gas gravity.
- Datum: reference depth of a reservoir, at which the datum pressure and temperature are given.

@section inputs Input files

- 'BlackOilProject.ptb' (in variables_and_configuration_files/): PVT table exported from the PVT software of
  Petroleum Experts, read by csmp::FluidPropertyLookupTable, which converts it from field units to SI units.
  For pressures from 500 to 5400 psia at a single temperature (258 F) it tabulates Rs, Bo, oil viscosity, oil density,
  oil compressibility and gas properties. Its header provides the bubble-point pressure (3233.47 psia = 22.3 MPa).
- 'PressureDependentBlackOilProperties_Example-variables.txt': definitions of the variables used (name, unit, range).
- No mesh files: the 1D mesh is built in the code. The example asks no questions.

@section steps Steps of the example

1. Set the datum and the size of the column; create the output directory with copies of the input files.
2. Build the 1D mesh and model; store the depth of each node.
3. Read the PVT table and set up two equivalent sources of oil properties (csmp::BO_PropertyCalculatorInterface):
   - csmp::PVT_TableBO_PropertyCalculator: the table itself, interpolated linearly in pressure;
   - csmp::BO_PropertyCalculator: correlations whose inputs are initialised from the table by
     csmp::blackOilCorrelationInputsFromPVTTable() (see PVT_TableBlackOil.h); the inputs found are printed.
4. Write the comparison of both at the tabulated pressures above Pb to 'BlackOil_correlations_vs_PVT_table.csv'.
5. Assign the permeability, the datum temperature, the initial guess (datum pressure everywhere) and the datum
   pressure at the TOP.
6. Compute the hydrostatic pressure by Picard iteration with the PVT table, then with the correlations (starting from
   the first result); store both profiles and their differences (correlations − table).
7. Print the pressures and densities at the TOP and BOTTOM, and write the single VTU file.

@section outputs Outputs and how to view them

All outputs are written to example_outputs/PressureDependentBlackOilProperties_Example/:

- 'OilColumn_Model_(REGION).vtu': nodal variables 'depth', 'fluid pressure PVT table', 'fluid pressure correlations',
  'fluid pressure difference', 'density oil PVT table', 'density oil correlations', 'density oil difference',
  'viscosity oil PVT table' and 'viscosity oil correlations'. In ParaView, apply the filter "Plot Data" and choose
  'depth' as the X array to plot the profiles as a function of depth.
- 'BlackOil_correlations_vs_PVT_table.csv': oil density, viscosity and compressibility of the table and of the
  correlations at the tabulated pressures above Pb. Plot it with examples/tools/plot_BlackOil_correlations_vs_PVT_table.py
  (run it in the output directory; requires numpy and matplotlib).

@section results Expected results

|                       | depth [m] | pressure, table [MPa] | pressure, correlations [MPa] | oil density, table [kg/m³] | oil density, correlations [kg/m³] |
|-----------------------|-----------|-----------------------|------------------------------|----------------------------|-----------------------------------|
| TOP (datum)           | 2300      | 23.000                | 23.000                       | 579.5                      | 579.2                             |
| BOTTOM                | 4300      | 34.610                | 34.559                       | 602.8                      | 598.0                             |

The oil density of the correlations (Standing) is within 1 % of the table, but it increases less with pressure,
because the Vasquez-Beggs oil compressibility is about 17 to 20 % lower than that of the table. Over the 2 km column
the pressure computed with the correlations is therefore 51 kPa lower at the BOTTOM. The oil viscosity of the
correlations (Abdul-Majeed) is practically constant at the bubble-point value; it does not affect the hydrostatic
pressure. The example runs in about a second.

@section PressureDependentBlackOilProperties_Example_h_limitations Limitations

- Isothermal: the PVT table is for one temperature only (a compositional model is needed for non-isothermal conditions).
- Undersaturated oil only (pressure above Pb everywhere); single oil phase. The water properties of
  csmp::BO_LookupVisitor are stored but not used.
- Static oil column: the oil compressibility, which governs the rate of pressure diffusion in a transient
  simulation, enters only through the change of the density with pressure.
- Format of the PVT table: see PVT_TableBlackOil.h (the reader expects a fixed layout).

@section own_table Using your own PVT table

1. Export the PVT table from the PVT software of Petroleum Experts (black-oil export, field units) with the same
   layout as 'BlackOilProject.ptb' (see PVT_TableBlackOil.h) and copy it to variables_and_configuration_files/.
2. Change the file name in Run() (variable pvt_table_file) and in the list of files copied to the output directory.
3. Set the datum depth and pressure (above the bubble point of your fluid, printed when the example starts) and the
   column height such that the pressure at the BOTTOM stays within the table.
4. Run the example and compare the profiles and the CSV file to decide whether the correlations are adequate.

@section references References

- M.B. Standing (1947): A pressure-volume-temperature correlation for mixtures of California oils and gases.
  Drilling and Production Practice, API. (solution gas-oil ratio and oil density)
- M.E. Vasquez, H.D. Beggs (1980): Correlations for fluid physical property prediction. J. Petroleum Technology 32(6).
  (oil compressibility and formation volume factor above Pb)
- G.H. Abdul-Majeed, N.N. Kattan, N.H. Salman (1990): New correlation for estimating the viscosity of undersaturated
  crude oils. J. Canadian Petroleum Technology 29(3).
- T. Ahmed: Reservoir Engineering Handbook, Gulf Professional Publishing (chapter on PVT properties of crude oils).
*/
class PressureDependentBlackOilProperties_Example : public Example
  {
  public:
    virtual void Run();
    virtual void Specifications();
  };

} // csmp


#endif // CSMP_PRESSURE_DEPENDENT_BLACKOIL_PROPERTIES_EXAMPLE_H
