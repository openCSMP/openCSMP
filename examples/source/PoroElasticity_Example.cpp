// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

/*
 *  PoroElasticity_Example.cpp
 *  opencsmp
 *
 *  Biot poromechanics — coupled displacement and fluid pressure.
 *  Demonstrates block-structured assembly using PDE_Integrator.
 */

#include "PoroElasticity_Example.h"

#include "Region.h"
#include "Model.h"
#include "Boundary.h"
#include "PDE_Integrator.h"
#include "VTU_Interface.h"

// FE operators — mechanical block
#include "NumIntegral_BT_D_B_dV.h"
#include "NumIntegral_PT_op_dV.h"
#include "NumIntegral_PT_op_dS.h"

// FE operators — fluid block
#include "NumIntegral_NT_lhsop_N_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"

// FE operators — Biot coupling (Jacobian cross-terms)
#include "NumJacobianIntegral_BT_m_N_dV.h"
#include "NumJacobianIntegral_N_mT_B_dV.h"

// post-processing
#include "StressesAndStrains.h"

// mesh, model I/O and configuration
#include "ANSYS_Model2D.h"
#include "InputDataManager.h"
#include "ComputationalSettings.h"

// utilities
#include "CSMP_definitions.h"
#include "CSMP_highLevelUtilities.h"
#include "LinearSolver.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#include "SAMG_Solver.h"
#endif

using namespace std;

namespace csmp {

// ----------------------------------------------------------------------------
//  Specifications
// ----------------------------------------------------------------------------

/**
  @section What this Example Demonstrates

  @subsection 1. Mandel-Cryer Effect

  When a load is applied suddenly to a saturated porous medium, the pore pressure initially rises above the applied stress before dissipating.
  This counterintuitive behaviour — pore pressure exceeding the applied load — is a hallmark of coupled poromechanics and cannot be captured by uncoupled (Terzaghi) consolidation theory.

  To demonstrate this the user would:

  - Apply a vertical compressive stress on the TOP boundary as a Neumann traction
  - Fix the bottom boundary (roller)
  - Set the lateral boundaries to zero flux (no drainage)
  - Observe that interior pore pressure initially exceeds the applied stress

  @subsection 2. Undrained Loading — the snow load computed by this example

  When loading is fast relative to the drainage timescale (undrained conditions), the pore pressure response approaches:
  
  Δp = B · Δσ_mean
  
  where B is the Skempton coefficient:
  
  B = α M / (K_dr + α² M)

  For α = 1 and a skeleton that is compliant relative to the pore fluid (K_dr ≪ M, i.e. K_dr/M ≪ 1), B → 1 and the pore
  pressure increment equals the mean stress increment — approaching lithostatic pressure under full overburden loading.

  Run() computes this for a sudden snowfall of 150 cm (fresh snow, 100 kg/m³, i.e. w = ρ g h ≈ 1471 Pa per horizontal area)
  on the slope 'Jura-slope1', parameterised by 'Jura-slope1-configuration.txt' (as in SlopeMechanics_Example):
  - the surface boundary IRREGULAR consists of Face objects whose unit normal n points out of the model; snow lies on
    the faces with n_y > 0 (neither vertical nor overhanging) and loads them with the traction t = (0, −w n_y), i.e. the
    weight of the snow above the horizontal projection of each face;
  - the traction is integrated by NumIntegral_PT_op_dS (Neumann stress on the faces); the system is solved with
    PDE_Integrator::IntegrateOver( model, region ), which includes such boundary integrals;
  - the system has no flow term, so that the computed pressure is the instantaneous (undrained) pore-pressure change;
    it is zero where the configuration prescribes the fluid pressure (atmospheric at IRREGULAR and LEFT).
  With the low Biot alpha of the configuration (0.05) the pore pressure rises by a few Pa in most of the slope and by
  several tens of Pa in units of low storativity (reef dolomite).
  
  @subsection 3. Consolidation — Drainage Over Time
  
  By adding the transient storage term (following the PressureDiffusion_Example pattern) and opening a drainage boundary,
  you can observe:

  - Initial undrained state: p ≈ B · σ_v everywhere
  - Progressive drainage from the open boundary
  - Final drained state: p = 0 (or hydrostatic), full stress carried by skeleton
  
  The timescale of consolidation is controlled by the hydraulic diffusivity:
  
    c_v = k / (μ (1/M + α²/K_dr))

  @subsection 4. Stress Partitioning Between Skeleton and Fluid
  
  By varying the Biot coefficient α between 0 (no coupling) and 1 (full coupling) the user can observe how the load is partitioned
   0	    No coupling — pore pressure unaffected by loading
  0.5	Partial coupling — moderate pore pressure rise
  1.0	Full coupling — maximum pore pressure response.
  
  @subsection 5. Failure Assessment
 
  Combined with the MohrCoulombFailure_Visitor, the user can assess whether the elevated pore pressure triggers shear or tensile failure:
  
  @code
  // after solving the coupled system
  MohrCoulombFailure_Visitor<2U> failure( model, ELEMENT_INTEGRATION_POINT );
  model.Region( "Model" ).Accept( failure );
  @endcode
  
  High pore pressure reduces the effective confining stress, moving the Mohr circle toward the failure envelope. This is directly relevant to:

  - Induced seismicity from fluid injection
  - Slope instability after rainfall
  - Wellbore stability during drilling
  
 */
void PoroElasticity_Example::Specifications()
{
    SetTitle( "Biot poromechanics — coupled displacement and fluid pressure" );
    SetDifficulty( 4 );
    SetCategory( "Simulation of Physical Processes" );
    AddAuthor( "SKM" );
    AddDescription( "undrained pore-pressure response of a slope (Jura-slope1, plane strain) to a sudden 150 cm snowfall" );
    AddDescription( "snow load (fresh snow, 100 kg/m3) on the faces of the surface boundary IRREGULAR that are neither vertical nor overhanging" );
    AddDescription( "block-structured coupled FE assembly of displacement (vector) and fluid pressure (scalar) via PDE_Integrator" );
    AddDescription( "Source: PoroElasticity_Example.cpp" );
    AddRequirement( "native model 'Jura-slope1' and its parameterisation 'Jura-slope1-configuration.txt'" );
    AddRequirement( "variables file: CSMP_field_scale_mechanics_variables.txt" );
}


// ----------------------------------------------------------------------------
//  Run
// ----------------------------------------------------------------------------

/**
    @brief Assembles and solves the coupled Biot poromechanics system.

    The governing block system is:

        | K    Q  | { u }   { f_u }
        |         |       =
        | Qᵀ   S  | { p }   { f_p }

    Assembly proceeds element by element. Each element contributes to one
    or more blocks depending on which solution variables it carries. The
    PDE_Integrator framework handles the block structure automatically via
    the basic and test operand keys supplied to each operator.

    @par Block assembly via PDE_Integrator

    The key insight is that the PDE_Integrator assembles into the correct
    block of the global matrix based on the (basic, test) operand pair:

    | (basic, test)              | Block assembled |
    |----------------------------|----------------|
    | (displacement, displacement) | K — stiffness |
    | (fluid pressure, fluid pressure) | S — storage |
    | (fluid pressure, displacement) | Q — coupling |
    | (displacement, fluid pressure) | Qᵀ — coupling |

    @par Biot coupling sign convention

    The coupling matrices Q and Qᵀ use `SubtractAccumulate()` because
    the Biot effective stress principle gives:

        σ' = σ − α p I

    so pore pressure reduces the effective compressive stress. The negative
    sign is absorbed into the accumulation mode of the operator.

    @par DOF ordering

    Displacement DOFs are interleaved: for node n, DOFs are [2n, 2n+1]
    for [u_x, u_y]. Pressure DOFs follow after all displacement DOFs in
    the global system. The PDE_Integrator handles this ordering internally
    via the DOF index maps built during EstablishMatrixSetup.
*/
void PoroElasticity_Example::Run()
{
    // =========================================================================
    //  Load case: sudden snowfall of 150 cm on the slope surface
    // =========================================================================

    constexpr double snow_depth   = 1.5;      // m
    constexpr double snow_density = 100.;     // kg/m³, fresh snow
    constexpr double g            = 9.80665;  // m/s2
    const double     snow_load    = snow_density * g * snow_depth;  // w = ρ g h, Pa per horizontal area (≈ 1471 Pa)

    // =========================================================================
    //  Model, variables and material properties
    // =========================================================================

    //  Model 'Jura-slope1' (2D cross section of a slope, y = elevation) and its parameterisation in
    //  'Jura-slope1-configuration.txt' (shared with SlopeMechanics_Example): Young's modulus, Poisson's ratio,
    //  Biot alpha, storativity etc., globally and for the main geological units, and the boundary conditions
    //  (fluid pressure: atmospheric at the surface IRREGULAR and at LEFT; displacement: BOTTOM fixed vertically,
    //  RIGHT fixed horizontally). The variables are defined in 'CSMP_field_scale_mechanics_variables.txt'.
    string model_name;
    cout << "\nEnter mesh name (or ENTER for default 'Jura-slope1'): ";
    cin.ignore();
    getline( cin, model_name );
    if ( model_name.empty() ) model_name = "Jura-slope1";

    const string variable_file = "CSMP_field_scale_mechanics_variables.txt";
    const string config_file   = model_name;    // <model name>-configuration.txt
    const string file_name     = GetExampleFileName( __FILE__ );
    CreateWorkingDirectoryAndCopyInputModelFiles( file_name, model_name, variable_file, config_file );

    Model<2U> model( model_name, variable_file );
    printModelDimensions( model, true );

    InputDataManager<2U>   model_configuration;
    ComputationalSettings  settings;
    model_configuration.ConfigureFromFile( model, config_file.c_str(),
                                           false,  // region name from parameter range
                                           true,   // default property values
                                           true,   // regional property values
                                           true,   // boundary conditions for box-shaped model
                                           true,   // essential conditions for regions
                                           true,   // boundary conditions for arbitrary-shaped model
                                           settings );

    // inverse Biot modulus 1/M: approximated by the storativity of the configuration (stiff skeleton)
    model.CopyReplace( "storativity", "Biot modulus" );

    // the response to the snow load alone is computed (linear problem): no body force, no fluid source,
    // starting from zero displacement; the fluid pressure starts from the configured atmospheric pressure
    model.InputPropertyValue( "gravity term",        makeVector( PLAIN,PLAIN, 0.,0. ) );
    model.InputPropertyValue( "fluid volume source", makeScalar( PLAIN, 0. ) );
    model.InputPropertyValue( "mean stress",         makeScalar( PLAIN, 0. ) );
    // The coupled system computes the change of the pore pressure caused by the load (it has no history term):
    // the fluid pressure is therefore set to zero before solving, keeping the Dirichlet status of the nodes where the
    // configuration prescribes it (i.e. no pressure change there), and the initial pressure is added again afterwards.
    const csmp::Index p_key( model.Database().StorageKey( "fluid pressure" ) );
    const double      p_initial = (*model.Region("Model").NodesBegin())->Read( p_key );   // atmospheric (configuration)
    for ( auto nit = model.Region("Model").NodesBegin(); nit != model.Region("Model").NodesEnd(); ++nit )
      (*nit)->Store( p_key, makeScalar( (*nit)->Status( p_key ), 0. ) );

    printRangeOfVariable( model, "Youngs modulus" );
    printRangeOfVariable( model, "Poissons ratio" );
    printRangeOfVariable( model, "Biot alpha"     );
    printRangeOfVariable( model, "Biot modulus"   );
    printRangeOfVariable( model, "fluid pressure" );

    // =========================================================================
    //  Snow load on the slope surface IRREGULAR
    // =========================================================================

    //  Boundary IRREGULAR (the topography) consists of Face objects whose unit normal points out of the model.
    //  Snow settles where the surface faces upwards (normal component n_y > 0), not on vertical (n_y = 0) or
    //  overhanging (n_y < 0) faces. The snow load w per horizontal area acts vertically; per unit length of an
    //  inclined face it is w · cos(dip) = w · n_y, so that each face carries the snow above its horizontal projection.
    {
      const csmp::Index neumann_key( model.Database().StorageKey( "Neumann stress" ) );
      Boundary<2U>& surface = model.Boundary( "IRREGULAR" );
      size_t loaded{ 0 }, not_loaded{ 0 };
      double loaded_length{ 0. }, horizontal_projection{ 0. };
      for ( auto fit = surface.CellsBegin(); fit != surface.CellsEnd(); ++fit ) {
           const Point<2U> n = (*fit)->UnitNormal();
           if ( n[1] > 1.e-6 ) {
                (*fit)->Store( neumann_key, makeVector( NEUMANN,NEUMANN, 0., -snow_load * n[1] ) );
                ++loaded;
                loaded_length         += (*fit)->Area();
                horizontal_projection += (*fit)->Area() * n[1];
             }
           else ++not_loaded;
        }
      cout << "\nSnow load " << snow_load << " Pa (" << snow_depth << " m of snow, " << snow_density
           << " kg/m3) on " << loaded << " faces of IRREGULAR (length " << loaded_length << " m, horizontal projection "
           << horizontal_projection << " m); " << not_loaded << " vertical or overhanging faces carry no snow." << endl;
    }

    // =========================================================================
    //  Solver
    // =========================================================================

#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Settings samg_settings;
    samg_settings.Set_napproach( 2 );
    SAMG_Solver solver( &samg_settings );
    PDE_Integrator<2U,Element> poromechanics( solver );
#else
    CSMP_DEFAULT_LINEAR_SOLVER solver;
    PDE_Integrator<2U,Element> poromechanics( solver );
#endif

    // =========================================================================
    //  FE operators
    // =========================================================================

    // --- Mechanical stiffness K: ∫ Bᵀ D(E,ν) B dV ---
    // Assembles the plane-strain elastic stiffness matrix.
    // (basic=displacement, test=displacement) → K block
    NumIntegral_BT_D_B_dV<2U> lhs_K( model.Database(),
                                       "Youngs modulus",
                                       "Poissons ratio",
                                       "displacement",
                                       "displacement" );
    poromechanics.Add( &lhs_K );

    // --- Storage matrix S: ∫ Nᵀ (1/M) N dV ---
    // (basic=fluid pressure, test=fluid pressure) → S block
    NumIntegral_NT_lhsop_N_dV<2U> lhs_S( model.Database(),
                                           "Biot modulus",
                                           "fluid pressure",
                                           "fluid pressure" );
    lhs_S.LumpedFormulation( true );
    poromechanics.Add( &lhs_S );

    // --- Biot coupling Q: −α ∫ Bᵀ m N dV ---
    // m = [1,1,0]ᵀ extracts volumetric strain from the strain vector.
    // SubtractAccumulate: pore pressure reduces effective compressive stress σ' = σ − α p I.
    // (basic=fluid pressure, test=displacement) → Q block
    NumJacobianIntegral_BT_m_N_dV<2U> lhs_Q( model.Database(),
                                               "Biot alpha",
                                               "fluid pressure",
                                               "displacement" );
    lhs_Q.SubtractAccumulate();
    poromechanics.Add( &lhs_Q );

    // --- Biot coupling Qᵀ: −α ∫ Nᵀ mᵀ B dV ---
    // (basic=displacement, test=fluid pressure) → Qᵀ block
    NumJacobianIntegral_N_mT_B_dV<2U> lhs_QT( model.Database(),
                                                "Biot alpha",
                                                "displacement",
                                                "fluid pressure" );
    lhs_QT.SubtractAccumulate();
    poromechanics.Add( &lhs_QT );

    // --- Mechanical body force f_u: ∫ Pᵀ f dV --- (zero here, see above)
    NumIntegral_PT_op_dV<2U> rhs_fu( model.Database(),
                                      "gravity term",
                                      "displacement" );
    poromechanics.Add( &rhs_fu );

    // --- Boundary traction f_t: ∫ Pᵀ t dS over the faces with NEUMANN status (the snow-covered surface) ---
    NumIntegral_PT_op_dS<2U> rhs_ft( model.Database(),
                                      "Neumann stress",
                                      "displacement" );
    poromechanics.AddBoundaryIntegral( &rhs_ft );

    // --- Fluid source f_p: ∫ Nᵀ q N dV --- (zero here)
    NumIntegral_NT_rhsop_N_dV<2U> rhs_fp( model.Database(),
                                            "fluid volume source",
                                            "fluid pressure" );
    poromechanics.Add( &rhs_fp );

    // =========================================================================
    //  Post-processing: stress and strain invariants
    // =========================================================================

    // StressesAndStrains<2U>( model, E, nu, displacement, plane_strain, principal_vectors ): stress and strain tensors,
    // principal stresses/strains (sigma1 = σ₁, sigma2 = σ₂, strain1 = ε₁, strain2 = ε₂), mean stress and dilatation at the integration points
    constexpr bool plane_strain      { true };   // no displacement perpendicular to the 2D cross section
    constexpr bool principal_vectors { true };   // also compute principal stresses/strains and the mean stress
    StressesAndStrains<2U> postpro( model,
                                    "Youngs modulus",
                                    "Poissons ratio",
                                    "displacement",
                                    plane_strain,
                                    principal_vectors );
    poromechanics.AddPostProcess( &postpro );

    // =========================================================================
    //  Solve: undrained response to the sudden snow load
    // =========================================================================

    // The system contains no flow term (no fluid can move during the sudden loading): the pressure equation
    // (1/M) p − α ∇·u = q is the undrained constitutive relation, so that the computed pressure change is the
    // instantaneous (undrained) pore-pressure increase; the pressure stays atmospheric where it is prescribed.
    // IntegrateOver( model, region ) also accumulates the boundary integrals (the snow load on IRREGULAR).
    poromechanics.IntegrateOver( model, model.Region( "Model" ) );

    // =========================================================================
    //  Results
    // =========================================================================

    // pore-pressure change caused by the snow load; afterwards the initial pressure is added to obtain the pore pressure
    {
      double dp_min{ numeric_limits<double>::max() }, dp_max{ -numeric_limits<double>::max() };
      for ( auto nit = model.Region("Model").NodesBegin(); nit != model.Region("Model").NodesEnd(); ++nit ) {
           const double dp = (*nit)->Read( p_key );
           dp_min = min( dp_min, dp );
           dp_max = max( dp_max, dp );
           (*nit)->Store( p_key, makeScalar( (*nit)->Status( p_key ), p_initial + dp ) );
        }
      cout << "\nPore-pressure change caused by the snow load: " << dp_min << " to " << dp_max << " Pa" << endl;
    }
    printRangeOfVariable( model, "displacement"   );
    printRangeOfVariable( model, "fluid pressure" );
    printRangeOfVariable( model, "mean stress"    );

    // estimate with Skempton's coefficient B = α / (α² + K_dr/M) for the global rock properties of the configuration:
    // under a uniform load w, plane-strain mean stress change Δσ_mean ≈ (1+ν)/3 · w (laterally confined), Δp ≈ B Δσ_mean
    {
      const double E_rock = 2.5e10, nu_rock = 0.23, alpha_rock = 0.05, invM_rock = 1.0e-9;
      const double K_dr   = E_rock / ( 3. * ( 1. - 2. * nu_rock ) );
      const double B      = alpha_rock / ( alpha_rock * alpha_rock + K_dr * invM_rock );
      cout << "\nEstimate for the global rock properties: Skempton B = " << B
           << ", undrained pore-pressure increase below a uniform snow cover ~ " << B * ( 1. + nu_rock ) / 3. * snow_load
           << " Pa (small because of the low Biot alpha of " << alpha_rock << ");\n  units with a low storativity "
              "(e.g. REEF_DOLOMITE, 1/M = 3.65e-11 1/Pa: B ~ 0.1) respond with pore-pressure increases of several tens of Pa" << endl;
    }

    // =========================================================================
    //  VTU output
    // =========================================================================

    VTU_Interface<2U> vtu( model, "PoroElasticity" );
    vtu.OmitZeroInFileName( true );

    const set<string> output_variables {
        "displacement",    // nodal displacement vector [m]
        "fluid pressure",  // nodal fluid pressure [Pa]
        "stress",          // stress tensor at integration points [Pa]
        "strain",          // strain tensor at integration points [-]
        "mean stress",     // isotropic stress [Pa]
        "sigma1",          // maximum principal stress [Pa]
        "sigma2",          // minimum principal stress [Pa]
        "strain1",         // maximum principal strain [-]
        "strain2"          // minimum principal strain [-]
    };
    vtu.OutputDataToVTU( "PoroElasticity_snow_load", output_variables, "Model", 0 );

    cout << "\nPoroElasticity_Example: complete.\n";

    filesystem::current_path( "../../example_inputs/" );

} // end Run

} // csmp
