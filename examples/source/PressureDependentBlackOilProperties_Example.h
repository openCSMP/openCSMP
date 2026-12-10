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

/** @brief Transient oil flow with pressure-dependent black-oil properties from a PVT table or from correlations

@section PressureDependentBlackOilProperties_Example_h_purpose Purpose

Shows how pressure-dependent oil properties (density, viscosity, compressibility) from a laboratory PVT analysis
enter a reservoir flow simulation in CSMP++, and how the black-oil correlations of CSMP++ can be initialised from
such a PVT table. Users can apply the same steps to the PVT table of their own reservoir fluid.

@section PressureDependentBlackOilProperties_Example_h_physics Physics and numerical method

The example solves transient, isothermal, single-phase flow of undersaturated oil (Darcy flow) on a 2D model:

    c(p) ∂p/∂t − ∇·( k/μ(p) ∇p ) = q

with the fluid pressure p [Pa], the oil compressibility c [Pa⁻¹], the permeability k [m²], the oil viscosity μ [Pa·s]
and the volumetric source q (zero here). Because c and mu depend on the pressure, the equation is non-linear. In each
time step it is therefore solved repeatedly (Picard iteration): solve for p with the current properties, update the
properties for the new p, and repeat until the pressure changes by less than 10⁻⁵ Pa (L2 norm over all nodes).
The time loop ends when the pressure change during a time step falls below 100 Pa, i.e. at steady state.
The equation is discretised by linear finite elements in space (lumped mass matrices) and backward Euler in time.

The model is the 100 m × 80 m box built from the pixel file 'tutorial1_input' (uniform triangular mesh; the
dimensions are typed in when the example asks for them). Porosity φ = 0.1 and permeability k = 10⁻¹⁵ m² are uniform.
Initially the pressure is 25 MPa everywhere; then 35 MPa is kept on the LEFT and 25 MPa on the RIGHT boundary,
so that a pressure front moves from left to right until a steady, linear pressure profile is reached
(time step: Δt = 2 hours). The oil properties are updated at the nodes by csmp::BO_LookupVisitor.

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

@section inputs Input files

- 'BlackOilProject.ptb' (in variables_and_configuration_files/): PVT table exported from the PVT software of
  Petroleum Experts, read by csmp::FluidPropertyLookupTable, which converts it from field units to SI units.
  For pressures from 500 to 5400 psia at a single temperature (258 F) it tabulates Rs, Bo, oil viscosity, oil density,
  oil compressibility and gas properties. Its header provides the bubble-point pressure (3233.47 psia = 22.3 MPa).
- 'PressureDependentBlackOilProperties_Example-variables.txt': definitions of the variables used (name, unit, range).
- 'tutorial1_input' (in input_meshes/): pixel file from which the triangular mesh is built.

@section steps Steps of the example

1. Build the mesh and model; create the output directory with copies of the input files.
2. Read the PVT table and set up two equivalent sources of oil properties (csmp::BO_PropertyCalculatorInterface):
   - csmp::BO_PropertyCalculator: correlations whose inputs are initialised from the table by
     csmp::blackOilCorrelationInputsFromPVTTable() (see PVT_TableBlackOil.h); the inputs found are printed.
   - csmp::PVT_TableBO_PropertyCalculator: the table itself, interpolated linearly in pressure.
3. Write the comparison of both above the bubble point to 'BlackOil_correlations_vs_PVT_table.csv'.
4. Ask which of the two shall provide the oil properties of the simulation (see below).
5. Assign material properties, initial and boundary conditions; compute the initial oil properties.
6. Run the time loop with Picard iterations until steady state; write VTU output after each time step.

@section choice PVT table or correlations?

- Use the table directly (answer y) when it is the measured PVT data of the fluid to be simulated and the pressures of
  the simulation lie within the tabulated range: the simulation then reproduces the laboratory data exactly.
- Use the correlations initialised from the table (answer n) when the properties are needed outside the tabulated
  range, when only a few PVT data are available, or to see how much a simulation based on correlations differs.

@section outputs Outputs and how to view them

All outputs are written to example_outputs/PressureDependentBlackOilProperties_Example/:

- 'BlackOil_correlations_vs_PVT_table.csv': oil density, viscosity and compressibility of the table and of the
  correlations at the tabulated pressures above Pb. Plot it with examples/tools/plot_BlackOil_correlations_vs_PVT_table.py
  (run it in the output directory; requires numpy and matplotlib).
- 'Model_*.vtu' (initial state) and 'TransientModel_*.vtu' (one file per time step, the number is the time in
  seconds): open them in ParaView. Interesting variables: 'fluid pressure', 'density oil', 'viscosity oil',
  'compressibility' and 'conductivity' (= k/μ).

@section results Expected results

The correlations initialised from 'BlackOilProject.ptb' agree with the table above Pb as follows (see the plot):
- oil density (Standing): within 1 %
- oil compressibility (Vasquez-Beggs): about 17 to 20 % lower than the table
- oil viscosity (Abdul-Majeed): practically constant at the bubble-point value, i.e. up to 16 % lower than the
  table at 37 MPa
In the simulation (25 to 35 MPa) the oil density ranges from about 583 to 603 kg/m³, the viscosity from about
0.093 to 0.109 mPa·s and the compressibility from about 2.2·10⁻⁹ to 3.8·10⁻⁹ Pa⁻¹, depending on the choice above.
The run takes several hundred time steps (414 with the correlations, 546 with the table).

@section PressureDependentBlackOilProperties_Example_h_limitations Limitations

- Isothermal: the PVT table is for one temperature only (a compositional model is needed for non-isothermal conditions).
- Undersaturated oil only (pressure above Pb everywhere); single-phase oil flow. The water properties of
  csmp::BO_LookupVisitor are computed but not used in the pressure equation.
- Uniform porosity and permeability; the rock compressibility is neglected (the compressibility of the pressure
  equation is the oil compressibility).
- Format of the PVT table: see PVT_TableBlackOil.h (the reader expects a fixed layout).

@section own_table Using your own PVT table

1. Export the PVT table from the PVT software of Petroleum Experts (black-oil export, field units) with the same
   layout as 'BlackOilProject.ptb' (see PVT_TableBlackOil.h) and copy it to variables_and_configuration_files/.
2. Change the file name in Run() (variable pvt_table_file) and in the list of files copied to the output directory.
3. Choose initial and boundary pressures above the bubble point of your fluid (printed when the example starts).
4. Run the example, check the printed correlation inputs and the comparison plot, then choose table or correlations.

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
