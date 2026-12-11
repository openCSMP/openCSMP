// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "StokesDiscrepancyMeasureQuadratic_Example.h"

#include "Region.h"
#include "PDE_Integrator.h"
#include "ANSYS_Model3D.h"
#include "PropertyHandle.h"
#include "NumIntegral_dNT_dN_dV.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "VelocityAndVolumeFlux.h"
#include "LinearSolver.h"
#include "ANSYS_Interface.h"
#include "ModelTopology.h"
#include "ExtractVectorVariableLength.h"
#include "VSetConverter.h"
#include "VTK_Interface.h"
#include "InputDataManager.h"

using namespace std;

namespace csmp {

void StokesDiscrepancyMeasureQuadratic_Example::Specifications()
{
    SetTitle( "Stokes discrepancy measure quadratic" );
    SetDifficulty( 2 );
    SetCategory( "Numerical Methods" );
    AddAuthor( "SKM" );
    AddDescription( "source in: StokesDiscrepancyMeasureQuadratic_Example.cpp" );
    AddDescription( "Estimates the Taylor-series truncation error of the Darcy "
                    "approximation relative to Stokes flow. Variant of 'Stokes discrepancy measure' "
                    "that stores the parabolic function ψ at the element integration points "
                    "(intended for quadratic, 10-node tetrahedra). Note: the default model "
                    "one_sphere_0.45_tetra consists of linear tetrahedra; the element order "
                    "is that of the input model." );
    AddRequirement( "one_sphere_0.45_tetra (CSMP native format files), "
                    "one_sphere_0.45_tetra-configuration.txt (p = 5·10⁶ Pa at BACK, 10⁵ Pa at FRONT), "
                    "pore_flow_quadratic-variables.txt (variable file)" );
}




/**
    @file StokesDiscrepancyMeasureQuadratic_Example.cpp

    @brief Estimates the Taylor-series truncation error arising from the
           quadratic finite-element (QFEM) approximation of Stokes flow
           in pore space.

    @section StokesDiscrepancyMeasureQuadratic_Example_cpp_background Background

    This example is the quadratic-element counterpart of
    StokesDiscrepancyMeasure_Example.  It is intended for isoparametric quadratic
    tetrahedra (10-node), which provide a higher-order approximation of both
    the parabolic function ψ and the fluid pressure p. The element order is
    taken from the input model: the default model 'one_sphere_0.45_tetra'
    consists of linear tetrahedra (no conversion to quadratic elements is done),
    so with it the results are essentially those of StokesDiscrepancyMeasure_Example.

    The Taylor-series truncation error measure E quantifies the discrepancy
    between the Darcy approximation (∇·(ψ∇p) = 0) and the full
    Stokes solution:

    @code
        E = ‖ 2 (∇ψ·∇)∇p  +  ψ ∇(∇²p) ‖
            ─────────────────────────────
                       ‖ ∇p ‖
    @endcode

    where:
      - ψ     is the parabolic function (solution of ∇²ψ = −1
              with ψ = 0 on pore walls); its local maximum scales with the
              square of the local pore size (e.g. h²/8 for a slot of aperture h,
              R²/4 for a circular tube of radius R).
      - p     is the fluid pressure (solution of ∇·(ψ∇p) = 0).
      - The numerator is the synthetic second-derivative (Hessian) term
              that represents the Taylor-series truncation error of the
              Darcy approximation relative to the full Stokes operator.
      - E = 0 everywhere would mean the Darcy approximation is exact.

    @section qfem Quadratic FEM Specifics

    The parabolic function ψ is interpolated to and stored at every element
    integration point ("cpoint parabolic function", `ELEMENT_INTEGRATION_POINT`)
    rather than at element barycentres, exploiting the higher-order quadrature
    available with QFEM. The pressure solve uses `NumIntegral_dNT_lhsop_dN_dV`
    with the integration-point parabolic function as the permeability operator.
    In term2, ψ is evaluated at the element barycentre (where ∇(∇²p) lives).

    @section StokesDiscrepancyMeasureQuadratic_Example_cpp_algorithm Algorithm

    1. Solve ∇²ψ = −1 with ψ = 0 on pore walls (all perimeter nodes except the
       interior nodes of FRONT and BACK) to obtain the nodal parabolic function.
    2. Interpolate ψ to every element integration point; compute ∇ψ and |∇ψ|.
    3. Solve ∇·(ψ∇p) = 0 with the Dirichlet pressures of the configuration file
       (5·10⁶ Pa at BACK, 10⁵ Pa at FRONT).
    4. Compute the Hessian of p as ∇(∇p) via two successive
       gradient operations with cell-to-node extrapolation.
    5. Assemble the truncation error vector:
           term1 = 2 H(p)·∇ψ
           term2 = ψ ∇(∇²p)      with ∇²p = trace H(p), ψ at the barycentre
           E_vec = term1 + term2
    6. Normalise by ‖∇p‖ to obtain the scalar measure E.

    Output (VTK): parabolic-function1.vtk, fluid-pressure1.vtk, fluid-pressure-gradient1.vtk,
    hessian1.vtk, laplacian-pressure1.vtk, grad-laplacian-pressure1.vtk,
    Stokes-discrepancy-vector1.vtk, Stokes-discrepancy-measure1.vtk.

    @section StokesDiscrepancyMeasureQuadratic_Example_cpp_requirements Requirements

    - one_sphere_0.45_tetra  (CSMP native format files + one_sphere_0.45_tetra-configuration.txt)
    - pore_flow_quadratic-variables.txt  (variable definition file)

    @author S.K. Matthai
*/
void StokesDiscrepancyMeasureQuadratic_Example::Run()
{
    constexpr uint32_t dim{ 3U };

    // -----------------------------------------------------------------------
    // Model setup
    // -----------------------------------------------------------------------
    string model_name( "one_sphere_0.45_tetra" );
    cout << "\nPlease enter the name of the input model, "
         << "or press ENTER to use the default 'one_sphere_0.45_tetra': \n";
    cin.ignore();
    string user_input;
    getline( cin, user_input );
    if ( !user_input.empty() ) model_name = user_input;

    const string file_name     = GetExampleFileName( __FILE__ );
    const string variable_file = "pore_flow_quadratic-variables.txt";
    const string config_file   = model_name;

    CreateWorkingDirectoryAndCopyInputModelFiles( file_name, model_name,
                                                  variable_file, config_file );

    Model<dim>  model( model_name, variable_file );
    printModelDimensions( model, true );

    InputDataManager<dim>  model_configuration;
    model_configuration.ConfigureFromFile( model, model_name.c_str(),
                                           false, true, true, true, false );

    VTK_Interface<dim>  vtk_output;

    const string  channel_region( "Model" );
    Region<dim>&  gref( model.Region( channel_region.c_str() ) );


    // -----------------------------------------------------------------------
    // 1. Parabolic function ψ: solve ∇²ψ = −1, ψ = 0 on walls
    //
    //    The local maximum of ψ scales with the square of the local pore size
    //    (h²/8 for a slot of aperture h). With QFEM (10-node tetrahedra), the
    //    quadratic basis functions resolve a parabolic profile exactly on
    //    straight-sided elements; linear elements only approximate it.
    // -----------------------------------------------------------------------
    PropertyHandle<dim>  src( model, "source term",        SCALAR, ELEMENT ); src = 1.;
    PropertyHandle<dim>  pbf( model, "parabolic function", SCALAR, NODE    );

    printRangeOfVariable( model, "source term" );

#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Settings settings;
    settings.Set_nxtyp(0);
    settings.Set_ncgtyp(5);
    settings.Set_ndefault(40);
    SAMG_Solver                  solver( &settings );
#else
    CSMP_DEFAULT_LINEAR_SOLVER   solver;
#endif
    PDE_Integrator<dim,Element>  parabolic_profile( solver );

    NumIntegral_dNT_dN_dV<dim>      laplacian( model.Database(),
                                               "parabolic function",
                                               "parabolic function" );
    NumIntegral_NT_rhsop_N_dV<dim>  rhs( model.Database(),
                                         "source term",
                                         "parabolic function" );
    parabolic_profile.Add( &laplacian );
    parabolic_profile.Add( &rhs );

    // Dirichlet: ψ = 0 on pore walls (all perimeter nodes)
    gref.InputPropertyValue( "parabolic function", makeScalar(DIRICH, 0.), PERIMETER );

    // Release Dirichlet at inlet (BACK) and outlet (FRONT) so that ψ
    // is free to take non-zero values there — we cannot use the standard
    // boundary functions here because we must not release the condition
    // at the edges of those faces, only at the interior face nodes.
    for ( auto nit = gref.PerimeterNodesBegin(); nit != gref.NodesEnd(); ++nit )
        if ( (*nit)->AtBoundary() == FRONT || (*nit)->AtBoundary() == BACK )
            (*nit)->Status( pbf.Key(), PLAIN );

    parabolic_profile.IntegrateOver( model, gref );
    printRangeOfVariable( model, channel_region.c_str(), "parabolic function" );
    vtk_output.OutputDataToVTK( model, "parabolic-function", "parabolic function", 1 );


    // -----------------------------------------------------------------------
    // 2. Gradient of the parabolic function
    //
    //    QFEM difference: ψ is stored at element integration points
    //    (ELEMENT_INTEGRATION_POINT) rather than at barycentres, exploiting
    //    the higher-order quadrature available with quadratic elements.
    // -----------------------------------------------------------------------
    PropertyHandle<dim>  lapbc( model, "cpoint parabolic function",
                                SCALAR, ELEMENT_INTEGRATION_POINT );
    {
        // ψ interpolated from the nodes to each integration point of the element
        ScalarVariable sc;
        for ( auto& eit : gref.CellVector() )
            for ( uint32_t ip{0U}; ip < eit->IntegrationPoints(); ++ip ) {
                eit->PropertyValueAtIntegrationPoint( pbf.Key(), ip, sc );
                eit->Store( ip, lapbc.Key(), sc );
            }
    }
    printRangeOfVariable( model, channel_region.c_str(), "cpoint parabolic function" );

    PropertyHandle<dim>  grad( model, "grad parabolic function", VECTOR, ELEMENT );
    model.CopyGradientOfProperty_A_To_B( "parabolic function",
                                         "grad parabolic function" );
    printRangeOfVariable( model, channel_region.c_str(), "grad parabolic function" );

    PropertyHandle<dim>  magn( model, "magnitude grad parabolic function",
                               SCALAR, ELEMENT );
    ExtractVectorVariableLength<dim>  grad_magnitude( model.Database(),
                                                      "grad parabolic function",
                                                      "magnitude grad parabolic function" );
    gref.Apply( grad_magnitude );
    printRangeOfVariable( model, channel_region.c_str(),
                          "magnitude grad parabolic function" );


    // -----------------------------------------------------------------------
    // 3. Fluid pressure: solve ∇·(ψ∇p) = 0
    //
    //    ψ at integration points acts as the spatially varying permeability
    //    (Poiseuille weight) for the QFEM pressure solve.
    // -----------------------------------------------------------------------
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Solver                  samg_solver( &settings );
    PDE_Integrator<dim,Element>  steady_state_pressure( samg_solver );
#else
    PDE_Integrator<dim,Element>  steady_state_pressure( solver );
#endif

    NumIntegral_dNT_lhsop_dN_dV<dim>  flow_resistance( model.Database(),
                                                        "cpoint parabolic function",
                                                        "fluid pressure",
                                                        "fluid pressure" );
    NumIntegral_NT_rhsop_N_dV<dim>    fsrc( model.Database(),
                                            "fluid volume source",
                                            "fluid pressure" );
    steady_state_pressure.Add( &flow_resistance );
    steady_state_pressure.Add( &fsrc );

    model.InputPropertyValue( "fluid volume source", makeScalar(PLAIN, 0.) );
    steady_state_pressure.IntegrateOver( model, gref );
    printRangeOfVariable( model, channel_region.c_str(), "fluid pressure" );
    vtk_output.OutputDataToVTK( model, "fluid-pressure", "fluid pressure", 1 );


    // -----------------------------------------------------------------------
    // 4. Hessian of fluid pressure: H(p) = ∇(∇p)
    //
    //    Two successive gradient operations with cell-to-node extrapolation
    //    yield the second-derivative (Hessian) tensor at element centres.
    //    This is the key quantity for the truncation error estimate.
    // -----------------------------------------------------------------------
    model.CopyGradientOfProperty_A_To_B( "fluid pressure",
                                         "fluid pressure gradient" );
    model.ExtrapolateCellToNodeProperty( "fluid pressure gradient",
                                         "nodal fluid pressure gradient" );
    model.CopyGradientOfProperty_A_To_B( "nodal fluid pressure gradient",
                                         "fluid pressure gradient2" );
    model.ExtrapolateCellToNodeProperty( "fluid pressure gradient2",
                                         "nodal fluid pressure gradient2" );

    vtk_output.OutputDataToVTK( model, "fluid-pressure-gradient",
                                "fluid pressure gradient", 1 );
    vtk_output.OutputDataToVTK( model, "hessian",
                                "fluid pressure gradient2", 1 );


    // -----------------------------------------------------------------------
    // 5. Taylor-series truncation error measure E
    //
    //    Following Lateef's thesis, the discrepancy between the Darcy
    //    approximation and the full Stokes solution is:
    //
    //        E = ‖term1 + term2‖ / ‖∇p‖
    //
    //    where:
    //        term1 = 2 H(p)·∇ψ          [Hessian contracted with ∇ψ]
    //        term2 = ψ ∇(∇²p)           [ψ times gradient of pressure Laplacian]
    //
    //    E = 0 everywhere would indicate that the Darcy approximation is exact.
    //    Large values of E identify regions where higher-order Stokes terms
    //    are significant and the Darcy model introduces truncation error.
    // -----------------------------------------------------------------------

    PropertyHandle<dim>  hessian( model, "fluid pressure gradient2", TENSOR, ELEMENT );
    PropertyHandle<dim>  term1(   model, "term1",                    VECTOR, ELEMENT );

    // --- term1 = 2 H(p)·∇ψ ---
    {
        TensorVariable<dim>  ts;
        VectorVariable<dim>  vc;
        for ( auto& eit : gref.CellVector() ) {
            eit->Read( hessian.Key(), ts );
            eit->Read( grad.Key(),    vc );
            eit->Store( term1.Key(), ts * vc * 2.0 );
        }
    }

    // --- ∇²p = trace of H(p) ---
    PropertyHandle<dim>  lap_p( model, "laplacian of pressure", SCALAR, ELEMENT );
    {
        TensorVariable<dim>  ts;
        ScalarVariable       sc;
        for ( auto& eit : gref.CellVector() ) {
            eit->Read( hessian.Key(), ts );
            // Laplacian = sum of diagonal (trace of Hessian)
            double trace = 0.;
            for ( uint32_t i{0U}; i < dim; ++i ) trace += ts(i,i);
            sc = makeScalar( PLAIN, trace );
            eit->Store( lap_p.Key(), sc );
        }
    }
    printRangeOfVariable( model, channel_region.c_str(), "laplacian of pressure" );
    vtk_output.OutputDataToVTK( model, "laplacian-pressure",
                                "laplacian of pressure", 1 );

    // --- term2 = ψ ∇(∇²p) ---
    PropertyHandle<dim>  nlap_pf( model, "nodal laplacian of pressure", SCALAR, NODE );
    model.ExtrapolateCellToNodeProperty( "laplacian of pressure",
                                         "nodal laplacian of pressure" );

    PropertyHandle<dim>  term2( model, "gradient of laplacian of pressure",
                                VECTOR, ELEMENT );
    model.CopyGradientOfProperty_A_To_B( "nodal laplacian of pressure",
                                         "gradient of laplacian of pressure" );
    printRangeOfVariable( model, channel_region.c_str(),
                          "gradient of laplacian of pressure" );
    vtk_output.OutputDataToVTK( model, "grad-laplacian-pressure",
                                "gradient of laplacian of pressure", 1 );

    {
        ScalarVariable       sc;
        VectorVariable<dim>  vc;
        for ( auto& eit : gref.CellVector() ) {
            eit->PropertyValueAtBaryCenter( pbf.Key(), sc );   // ψ at the barycentre, like ∇(∇²p)
            eit->Read( term2.Key(), vc );   // ∇(∇²p)
            vc *= sc;
            // term2 now holds ψ ∇(∇²p) — overwrites intermediate gradient
            eit->Store( term2.Key(), vc );
        }
    }

    // --- Numerator: term1 + term2 ---
    term1 += term2;

    // --- Normalise by ‖∇p‖ to obtain scalar measure E ---
    PropertyHandle<dim>  gradp(  model, "fluid pressure gradient",    VECTOR, ELEMENT );
    PropertyHandle<dim>  E_vec(  model, "Stokes Discrepancy vector",  VECTOR, ELEMENT );
    PropertyHandle<dim>  E_mag(  model, "Stokes Discrepancy Measure", SCALAR, ELEMENT );

    {
        ScalarVariable       sc, em;
        VectorVariable<dim>  vc;
        for ( auto& eit : gref.CellVector() ) {
            eit->Read( gradp.Key(), vc );
            const double grad_p_length = vc.Length();

            eit->Read( term1.Key(), vc );
            eit->Store( E_vec.Key(), vc );

            // Guard against division by zero at stagnation points
            if ( grad_p_length > numeric_limits<double>::epsilon() )
                em = makeScalar( PLAIN, vc.Length() / grad_p_length );
            else
                em = makeScalar( PLAIN, 0. );

            eit->Store( E_mag.Key(), em );
        }
    }

    printRangeOfVariable( model, channel_region.c_str(),
                          "Stokes Discrepancy Measure" );
    vtk_output.OutputDataToVTK( model, "Stokes-discrepancy-vector",
                                "Stokes Discrepancy vector", 1 );
    vtk_output.OutputDataToVTK( model, "Stokes-discrepancy-measure",
                                "Stokes Discrepancy Measure", 1 );

    // Restore working directory
    error_code ec;
    filesystem::current_path( "../../example_inputs/", ec );
    if ( ec )
        cerr << "\nStokesDiscrepancyMeasureQuadratic_Example: could not restore "
             << "working directory: " << ec.message() << "\n";

} // Run()

} // csmp

