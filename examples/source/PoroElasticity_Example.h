// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/*
 *  PoroElasticity_Example.h
 *  opencsmp
 *
 *  Demonstrates coupled poromechanics (Biot consolidation) using the
 *  block-structured PDE_Integrator framework.
 */

#ifndef CSMP_PORO_ELASTICITY_EXAMPLE_H
#define CSMP_PORO_ELASTICITY_EXAMPLE_H

#include "Example.h"

namespace csmp {

/**
    @brief Biot poromechanics example — coupled displacement and fluid pressure.

    Demonstrates the assembly and solution of a block-structured coupled
    finite element system for quasi-static Biot consolidation in 2D plane
    strain, using the openCSMP PDE_Integrator framework.

    @par Governing equations

    The coupled Biot system in weak form leads to the block matrix problem:

        | K    Q  | { u }   { f_u }
        |         |       =
        | Qᵀ   S  | { p }   { f_p }

    where:
    - K  is the mechanical stiffness matrix (displacement-displacement)
    - Q  is the Biot coupling matrix (displacement-pressure)
    - Qᵀ is the transpose coupling matrix (pressure-displacement)
    - S  is the storage / compressibility matrix (pressure-pressure)
    - u  is the nodal displacement vector
    - p  is the nodal fluid pressure vector
    - f_u is the mechanical force vector (body forces, tractions)
    - f_p is the fluid source vector

    @par CSMP operators used

    | Operator | Block | Integral |
    |----------|-------|---------|
    | `NumIntegral_BT_D_B_dV` | K | ∫ Bᵀ D(E,ν) B dV |
    | `NumIntegral_NT_lhsop_N_dV` | S | ∫ Nᵀ (1/M) N dV |
    | `NumJacobianIntegral_BT_m_N_dV` | Q | −α ∫ Bᵀ m N dV |
    | `NumJacobianIntegral_N_mT_B_dV` | Qᵀ | −α ∫ Nᵀ mᵀ B dV |
    | `NumIntegral_PT_op_dV` | f_u | ∫ Pᵀ f dV |
    | `NumIntegral_PT_op_dS` | f_u | ∫ Pᵀ t dS (boundary traction) |
    | `NumIntegral_NT_rhsop_N_dV` | f_p | ∫ Nᵀ q N dV |

    @par Model setup

    The example loads the CSMP native model 'Jura-slope1' (2D plane-strain cross
    section of a slope, y = elevation) with the variables file
    'CSMP_field_scale_mechanics_variables.txt' and configures it from
    'Jura-slope1-configuration.txt' (shared with SlopeMechanics_Example). Global
    material properties (overridden for the main geological units):

    - Young's modulus E = 2.5·10¹⁰ Pa (unit values 1.0·10¹⁰ … 2.5·10¹⁰ Pa)
    - Poisson's ratio ν = 0.23 (unit values 0.23 … 0.35)
    - Biot coefficient α = 0.05
    - inverse Biot modulus 1/M approximated by the storativity, 10⁻⁹ Pa⁻¹
      (unit values 3.65·10⁻¹¹ … 10⁻⁸ Pa⁻¹)

    Load and boundary conditions:
    - sudden snowfall of 150 cm fresh snow (100 kg/m³): w = ρ g h ≈ 1471 Pa per
      horizontal area, applied as traction t = (0, −w n_y) on the faces of the
      surface boundary IRREGULAR with n_y > 0 (NumIntegral_PT_op_dS)
    - fluid pressure prescribed (atmospheric, i.e. no pressure change) at IRREGULAR and LEFT
    - displacement: BOTTOM fixed vertically, RIGHT fixed horizontally
    - no body force and no fluid source; no flow term, so the computed pressure is
      the instantaneous (undrained) pore-pressure change, which is then added to
      the initial (atmospheric) pressure

    @par Dirichlet elimination

    Essential boundary conditions are applied by elimination of the constrained
    DOFs from the global system assembled by PDE_Integrator.

    @par Output

    Results are written to VTU format via VTU_Interface
    ('PoroElasticity_snow_load_Model_(REGION).vtu/.vtm' and '..._feips.vtu').
    Output variables:
    - displacement vector [m]
    - fluid pressure [Pa]
    - stress tensor [Pa]
    - strain tensor [-]
    - mean stress [Pa]
    - principal stresses σ₁, σ₂ [Pa] and principal strains ε₁, ε₂ [-]

    @par References

    - Biot, M.A. (1941). General theory of three-dimensional consolidation.
      Journal of Applied Physics, 12(2), 155-164.
    - Zienkiewicz & Taylor, The Finite Element Method, Vol. 1, Ch. 11.
    - Smith & Griffiths, Programming the Finite Element Method, Ch. 9.
*/
class PoroElasticity_Example : public Example {
  public:
    void Specifications();
    void Run();
};

} // namespace csmp

#endif /* CSMP_PORO_ELASTICITY_EXAMPLE_H */

