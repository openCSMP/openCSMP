// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only


#include "MeshConvergence_Example.h"
#include "exampleHelpers.h"

#include "Model.h"
#include "Region.h"
#include "PropertyHandle.h"
#include "VTK_Interface.h"
#include "meshManagementUtilities.h"

// Mesh construction
#include "VSet.h"
#include "VSetConverter.h"
#include "vsetMakers.h"          // create_2_Triangle_VSet()
#include "ModelTopology.h"

// PDE operators
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "PointSource_rhsop.h"
#include "LinearSolver.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Solver.h"
#endif

#include <string>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <limits>

using namespace std;

namespace csmp {

// ============================================================================
// Specifications
// ============================================================================

void MeshConvergence_Example::Specifications()
{
    SetTitle( "Mesh convergence study (interactive)" );
    SetDifficulty( 2 );
    SetCategory( "CSMP for Beginners" );
    AddAuthor( "SKM" );
    AddDescription( "source in: MeshConvergence_Example.cpp" );
    AddDescription( "Demonstrates FEM mesh convergence using the method of "
                    "manufactured solutions. Solves the Poisson equation "
                    "−∇²p = f on the unit square with the exact solution "
                    "p = sin(πx)·sin(πy), measuring the (nodal RMS) L2 error "
                    "at each refinement level for linear and quadratic triangles." );
    AddDescription( "Interactive: press ENTER to advance, enter the number of refinement levels (4-7, recommended 6)." );
    AddDescription( "Expected rates: ≈2 for linear (P1) and ≥3 for quadratic (P2) triangles; f enters through the consistent "
                    "load vector ∫ Nⱼ f dV, evaluated at the integration points." );
    AddRequirement( "CSMP-1phase-variables.txt in variables_and_configuration_files (variable definition file); "
                    "no mesh file needed, the mesh is built programmatically" );
}


// ============================================================================
// Local helpers
// ============================================================================

namespace {

/// Exact solution: p(x,y) = sin(πx)·sin(πy)
inline double p_exact( double x, double y )
{
    return sin(M_PI*x) * sin(M_PI*y);
}

/// Source term: f = −∇²p_exact = 2π²·sin(πx)·sin(πy)
inline double source_term( double x, double y )
{
    return 2. * M_PI * M_PI * sin(M_PI*x) * sin(M_PI*y);
}


/**
    Computes the consistent nodal load vector of the manufactured source term,

        Fⱼ = ∫ Nⱼ f(x,y) dV  ,

    by evaluating f exactly at the integration points of every element (also the
    midside nodes of quadratic triangles receive their share), and stores Fⱼ in the
    nodal variable "nodal fluid volume source". It is added to the right-hand side
    with PointSource_rhsop.

    @note An element-placed source evaluated at the barycentre (piecewise constant)
          limits the convergence rate to ≈2 also for quadratic triangles.
*/
void assign_source_term( Model<2U>& model )
{
    const csmp::Index f_key =
        model.Database().StorageKey("nodal fluid volume source");
    Region<2U>& gref( model.Region("Model") );

    for ( const auto& nit : gref.NodeVector() )
        nit->Store( f_key, makeScalar(PLAIN, 0.) );

    for ( auto& eit : gref.CellVector() ) {
        const uint32_t n_nodes{ eit->Nodes() };
        for ( uint32_t i{0U}; i < eit->IntegrationPoints(); ++i ) {
            eit->N_AtIntegrationPoint( i, eit->FE()->NRST );
            // global coordinates of the integration point: x = Σ Nⱼ xⱼ
            double x{0.}, y{0.};
            for ( uint32_t j{0U}; j < n_nodes; ++j ) {
                x += eit->FE()->NRST[j] * eit->N(j)->x();
                y += eit->FE()->NRST[j] * eit->N(j)->y();
              }
            const double f_dV = source_term( x, y ) * eit->det_J_AtIntegrationPoint(i)
                                                    * eit->WeightAtIntegrationPoint(i);
            for ( uint32_t j{0U}; j < n_nodes; ++j ) {
                Node<2U>* node = eit->N(j);
                node->Store( f_key, makeScalar(PLAIN, node->Read(f_key) + eit->FE()->NRST[j] * f_dV) );
              }
          }
      }
}


/**
    Applies Dirichlet BCs: p = p_exact on all four boundaries.
    For the manufactured solution with p_exact = sin(πx)·sin(πy),
    p = 0 on all sides of the unit square.
*/
void apply_boundary_conditions( Model<2U>& model )
{
    // p_exact = sin(πx)·sin(πy) = 0 on all sides of the unit square.
    // Cannot use CSMP Boundary objects because there are none in the original model.
    // (no lower-dimensional Face elements in the mesh).
    // Instead, flag all perimeter nodes as Dirichlet directly.

    const csmp::Index p_key = model.Database().StorageKey("fluid pressure");
    Region<2U>& gref( model.Region("Model") );

    // All perimeter nodes get p = 0 (Dirichlet)
    // p_exact = 0 on all four sides of the unit square
    for ( auto nit = gref.PerimeterNodesBegin(); nit != gref.NodesEnd(); ++nit )
        (*nit)->Store( p_key, makeScalar(DIRICH, 0.) );
}


/**
    Computes the (discrete, nodal RMS) L2 error norm:
        ‖p_h − p_exact‖ = √( Σ_nodes (p_h − p_exact)² / N )

    Also stores the error at each node in 'pressure error' variable
    for VTK visualisation.

    @return L2 error norm
*/
double compute_L2_error( Model<2U>& model )
{
    const csmp::Index p_key   = model.Database().StorageKey("fluid pressure");
    const csmp::Index err_key = model.Database().StorageKey("pressure error");

    double sum_sq{ 0. };
    size_t n_nodes{ 0U };

    for ( const auto& nit : model.Region("Model").NodeVector() ) {
        const double p_h   = nit->Read( p_key );
        const double p_ref = p_exact( nit->x(), nit->y() );
        const double err   = p_h - p_ref;

        // Store pointwise error for visualisation
        nit->Store( err_key, makeScalar(PLAIN, err) );

        sum_sq  += err * err;
        ++n_nodes;
    }

    return sqrt( sum_sq / static_cast<double>(n_nodes) );
}


/**
    Solves the Poisson equation −∇²p = f on the given model
    with homogeneous Dirichlet boundary conditions.
    Returns the L2 error norm.
*/
double solve_and_measure( Model<2U>& model )
{
    // Assign coordinates, source term, and BCs
    assign_source_term( model );
    apply_boundary_conditions( model );

    // Build and run the PDE integrator
    EigenSolver                 solver; // needs direct solver with flexible convergence criteria
    PDE_Integrator<2U,Element>  poisson( solver );

    // conductivity = 1 (Laplacian; NumIntegral_dNT_dN_dV uses a unit coefficient anyway)
    model.InputPropertyValue( "conductivity", makeScalar(PLAIN, 1.) );

    NumIntegral_dNT_dN_dV<2U>      lhs( model.Database(),
                                        "fluid pressure", "fluid pressure" );
    // consistent load vector Fⱼ = ∫ Nⱼ f dV, precomputed in assign_source_term()
    PointSource_rhsop<2U>  rhs( model.Database(),
                                "nodal fluid volume source",
                                "fluid pressure" );
    rhs.MultiplyWithTimeIncrement( false );
    poisson.Add( &lhs );
    poisson.Add( &rhs );

    poisson.IntegrateOver( model, model.Region("Model") );

    return compute_L2_error( model );
}


/**
    Prints one row of the convergence table.
*/
void print_convergence_row( size_t level,
                            size_t nodes,
                            size_t elements,
                            double h,
                            double L2_error,
                            double rate )
{
    const ios_base::fmtflags old_flags{ cout.flags() };
    cout << "  " << left
         << setw(8)  << level
         << setw(10) << nodes
         << setw(12) << elements
         << setw(12) << dbl_str(h,5)
         << setw(16) << sci_str(L2_error,4);
    if ( rate > 0. )
        cout << setw(10) << dbl_str(rate,3);
    else
        cout << setw(10) << "---";
    cout << "\n";
    cout.flags( old_flags );
}


/// Stores one row of convergence data for deferred printing
struct ConvergenceResult {
    size_t level;
    size_t nodes;
    size_t elements;
    double h;
    double L2;
    double rate;
};

} // anonymous namespace


// ============================================================================
// Run
// ============================================================================

/**
    @file MeshConvergence_Example.cpp

    @brief CSMP for Beginners -- Example 7: Mesh Convergence Study

    @section MeshConvergence_Example_cpp_purpose Purpose

    This interactive example demonstrates FEM mesh convergence using
    the Method of Manufactured Solutions (MMS). We solve the Poisson
    equation on a unit square with a known exact solution, then measure
    how the error decreases as the mesh is refined.

    @section MeshConvergence_Example_cpp_physics Physics

    We solve:
        −∇²p = −∇·(∇p) = f    in [0,1] × [0,1]

    with the manufactured exact solution:
        p_exact(x,y) = sin(πx)·sin(πy)

    The source term is derived by substitution:
        f(x,y) = 2π²·sin(πx)·sin(πy)

    and enters through the consistent load vector Fⱼ = ∫ Nⱼ f dV, with f evaluated
    exactly at the integration points of each element.

    Boundary conditions:
        p = 0 on all four sides (Dirichlet)

    @section convergence Expected Convergence Rates

    For the nodal L2 error norm ‖p_h − p_exact‖ (RMS over all nodes) the
    example expects (and checks for):
        Linear triangles  (P1): O(h²)  -- rate ≈2
        Quadratic triangles (P2): O(h³) -- rate ≥3 (L2 theory; up to 4 at the
                                  nodes of uniform meshes, nodal superconvergence)
    (An element-wise constant source term would limit both rates to ≈2.)

    @section MeshConvergence_Example_cpp_method Method of Manufactured Solutions

    The MMS works as follows:
      1. Choose any smooth function p_exact(x,y)
      2. Compute f = −∇²p_exact analytically
      3. Solve the PDE with this f as the source term
      4. Compare the numerical solution with p_exact
      5. The error should converge at the expected rate

    This is the standard way to verify FEM implementations.

    @section meshes Mesh Refinement Strategy

    Starting from a 2-triangle unit square (create_2_Triangle_VSet),
    each refinement level applies VSet::Refine() which:
      - splits each triangle into 4 sub-triangles
      - adds midside nodes on each edge
      - halves the element size h

    After convergence with linear triangles, the mesh is converted
    to quadratic triangles using the VSetConverter's method
    ConvertLinearToQuadraticTriangles()
    and the convergence study is repeated (P1: levels 1…n, n = 4-7 entered by the user,
    recommended 6; P2: levels 0…min(n,5)).

    Output (VTK): p1_pressure, p1_error, p1_source at levels 1 and n;
    p2_pressure, p2_error at levels 0 and min(n,5) (e.g. p1_pressure1.vtk, p2_error0.vtk).

    @section MeshConvergence_Example_cpp_requirements Requirements

    - CSMP-1phase-variables.txt  (variable definition file)
    - No mesh file needed -- mesh built programmatically

    @author S.K. Matthai
*/
void MeshConvergence_Example::Run()
{
    const ios_base::fmtflags old_flags{ cout.flags() };

    // -----------------------------------------------------------------------
    // Welcome screen
    // -----------------------------------------------------------------------
    blank();
    divider();
    cout << "\n"
         << "  CSMP for Beginners -- Example 7\n"
         << "  Mesh Convergence Study\n\n"
         << "  We solve the Poisson equation with a known exact solution\n"
         << "  and measure how the error decreases as the mesh is refined.\n\n"
         << "  Equation:       −∇²p = f\n"
         << "  Exact solution: p(x,y) = sin(πx)·sin(πy)\n"
         << "  Source term:    f(x,y) = 2π²·sin(πx)·sin(πy)\n"
         << "  Domain:         unit square [0,1] × [0,1]\n"
         << "  BCs:            p = 0 on all four sides\n\n"
         << "  Steps:\n"
         << "    1.  The method of manufactured solutions\n"
         << "    2.  The unit square mesh and refinement strategy\n"
         << "    3.  Expected convergence rates\n"
         << "    4.  Linear triangle convergence study\n"
         << "    5.  Quadratic triangle convergence study\n"
         << "    6.  Comparison and interpretation\n";
    divider();
    pause( "  [ Press ENTER to begin ]" );

    const string model_name    = "";
    const string variable_file = "CSMP-1phase-variables.txt";
    // get "MeshConvergence_Example"
    const string file_name     = GetExampleFileName( __FILE__ );
    CreateWorkingDirectoryAndCopyInputModelFiles( file_name, model_name, variable_file );


    // ========================================================================
    // Step 1: The method of manufactured solutions
    // ========================================================================
    heading( 1, 6, "The method of manufactured solutions" );

    explain(
"The Method of Manufactured Solutions (MMS) is the standard way\n"
"to verify a FEM implementation.\n"
"\n"
"The idea:\n"
"  1. Choose any smooth function p_exact(x,y)\n"
"  2. Compute f = −∇²p_exact analytically\n"
"  3. Solve the PDE with this f as the source term\n"
"  4. Compare the numerical solution with p_exact\n"
"  5. The error should converge at the expected rate\n"
"\n"
"We choose:\n"
"    p_exact(x,y) = sin(πx)·sin(πy)\n"
"\n"
"Then:\n"
"    −∇²p_exact = 2π²·sin(πx)·sin(πy) = f\n"
"\n"
"On the unit square, p_exact = 0 on all four sides,\n"
"so the Dirichlet BC is simply p = 0 everywhere on the boundary."
    );
    pause();

    subheading( "Why this exact solution?" );
    explain(
"sin(πx)·sin(πy) is ideal because:\n"
"  - It is smooth (infinitely differentiable)\n"
"  - It is zero on all sides of the unit square\n"
"  - Its Laplacian is proportional to itself (eigenfunction)\n"
"  - It has a single interior maximum at (0.5, 0.5)\n"
"  - It is the fundamental mode of the Laplacian on [0,1]²\n"
"\n"
"For smooth solutions, FEM theory predicts:\n"
"  Linear triangles (P1):    L2 error = O(h²)\n"
"  Quadratic triangles (P2): L2 error = O(h³)\n"
"  (at the nodes of uniform meshes P2 can even reach O(h⁴))\n"
"\n"
"where h is the characteristic element size."
    );
    pause();

    subheading( "Live verification of the source term" );
    {
        // Print exact solution and source term at a few points
        cout << "  p_exact and source term at selected points:\n\n";
        cout << "  " << left
             << setw(8) << "x"
             << setw(8) << "y"
             << setw(18) << "p_exact(x,y)"
             << setw(18) << "f(x,y)" << "\n";
        divider('-');

        const double pts[][2] = {
            {0.0, 0.0}, {0.5, 0.0}, {1.0, 0.0},
            {0.0, 0.5}, {0.5, 0.5}, {1.0, 0.5},
            {0.0, 1.0}, {0.5, 1.0}, {1.0, 1.0}
        };
        for ( const auto& pt : pts ) {
            const double x = pt[0], y = pt[1];
            cout << "  " << left
                 << setw(8) << dbl_str(x,1)
                 << setw(8) << dbl_str(y,1)
                 << setw(18) << dbl_str(p_exact(x,y),6)
                 << setw(18) << dbl_str(source_term(x,y),6) << "\n";
        }
        divider('-');
        output( "p_exact = 0 on all boundaries (x=0, x=1, y=0, y=1) ✓" );
        output( "Maximum p_exact = " + dbl_str(p_exact(0.5,0.5),6)
                + " at (0.5, 0.5)" );
        output( "f = 2π²·p_exact  (eigenfunction of Laplacian)" );
    }
    pause();

    keypoint(
"MMS: choose p_exact, compute f = −∇²p_exact, solve, compare.\n"
"The error must converge at the rate predicted by FEM theory\n"
"(for the discretised data). If it does not, there is a bug.\n"
"sin(πx)·sin(πy) is the ideal test function for the unit square."
    );
    pause();


    // ========================================================================
    // Step 2: The unit square mesh and refinement strategy
    // ========================================================================
    heading( 2, 6, "The unit square mesh and refinement strategy" );

    explain(
"We start from the simplest possible mesh: two triangles on the\n"
"unit square (create_2_Triangle_VSet).\n"
"\n"
"    3-----------2\n"
"    |  \\  T1   |\n"
"    |    \\     |\n"
"    |  T0  \\   |\n"
"    0-----------1\n"
"\n"
"Each refinement level applies VSet::Refine() which:\n"
"  - Splits each triangle into 4 sub-triangles\n"
"  - Adds a midside node on each edge\n"
"  - Halves the element size h\n"
"\n"
"After N refinements:\n"
"  Elements = 2·4ᴺ\n"
"  h = 1 / √(Elements/2) = 1 / 2ᴺ  (as printed in the tables)"
    );
    pause();

    subheading( "VSet::Refine() -- how it works" );
    code(
"// Starting mesh: 2 triangles, 4 nodes\n"
"VSet<2U>  vset;\n"
"create_2_Triangle_VSet( vset );\n"
"\n"
"// Refinement level 1: 8 triangles, 9 nodes\n"
"// parent_cell_indices[new_idx] = old_parent_idx\n"
"vector<size_t> parent_cell_indices = vset.Refine();\n"
"\n"
"// Refinement level 2: 32 triangles, 25 nodes\n"
"parent_cell_indices = vset.Refine();\n"
"\n"
"// Each call halves h and quadruples the element count.\n"
"// Rebuild ModelTopology using parent_cell_indices."
    );
    pause();

    subheading( "Mesh sizes at each refinement level" );
    {
        cout << "  " << left
             << setw(10) << "Level"
             << setw(12) << "Elements"
             << setw(10) << "Nodes"
             << setw(12) << "h (approx)" << "\n";
        divider('-');

        size_t elements = 2;
        size_t nodes    = 4;
        for ( size_t level = 0; level <= 6; ++level ) {
            const double h = 1. / sqrt( static_cast<double>(elements) / 2. );
            cout << "  " << left
                 << setw(10) << level
                 << setw(12) << elements
                 << setw(10) << nodes
                 << setw(12) << dbl_str(h,5) << "\n";
            elements *= 4;
            // nodes of the next level: (2^(level+1) + 1)² for a structured grid
            const size_t n = static_cast<size_t>(pow(2.,level+1)) + 1;
            nodes = n * n;
        }
        divider('-');
    }
    pause();

keypoint(
"vset.Refine() splits each triangle into 4 sub-triangles.\n"
"Each refinement halves h and quadruples the element count.\n"
"The ModelTopology must be rebuilt after each refinement\n"
"using parent_cell_indices returned by vset.Refine():\n"
"  parent_cell_indices[new_idx] = old_parent_idx"
);
    pause();


    // ========================================================================
    // Step 3: Expected convergence rates
    // ========================================================================
    heading( 3, 6, "Expected convergence rates" );

    explain(
"FEM theory predicts the following convergence rates for the\n"
"nodal L2 error norm ‖p_h − p_exact‖ (RMS over the nodes):\n"
"\n"
"  Linear triangles (P1):\n"
"    L2 error = C·h²\n"
"    Halving h reduces the error by a factor of 4\n"
"    Convergence rate = 2\n"
"\n"
"  Quadratic triangles (P2):\n"
"    L2 error = C·h³\n"
"    Halving h reduces the error by a factor of 8\n"
"    Convergence rate = 3 (nodal errors on uniform meshes: up to 4)\n"
"\n"
"NOTE: the source term must be represented at least with the order of\n"
"the elements. Here f enters through the consistent load vector\n"
"∫ Nⱼ f dV (f evaluated at the integration points); an element-wise\n"
"constant f would limit both rates to 2.\n"
"\n"
"The convergence rate is measured as:\n"
"    rate = log(eᵢ / eᵢ₊₁) / log(hᵢ / hᵢ₊₁)\n"
"         = log(eᵢ / eᵢ₊₁) / log(2)   (since h halves)\n"
"\n"
"A rate close to the theoretical value confirms the implementation\n"
"is correct and the mesh is in the asymptotic regime."
    );
    pause();

    subheading( "Log-log convergence plot" );
    explain(
"On a log-log plot of error vs h:\n"
"  - A straight line confirms power-law convergence\n"
"  - The slope of the line = convergence rate\n"
"  - P1 slope = 2,  P2 slope = 3 (to 4)\n"
"\n"
"In ParaView, plot the 'pressure error' variable to see where\n"
"the error is largest (near the maximum of sin(πx)·sin(πy))."
    );
    pause();

    keypoint(
"P1 triangles: rate ≈2  (error reduces 4× when h halves)\n"
"P2 triangles: rate ≥3  (error reduces 8× or more when h halves)\n"
"Rate < expected: implementation error or mesh too coarse\n"
"Rate > expected: superconvergence (possible for special meshes)"
    );
    pause();


        // ====================================================================
        // Step 4: Linear triangle convergence study
        // ====================================================================
        heading( 4, 6, "Linear triangle convergence study" );

        explain(
"We now run the convergence study for linear (P1) triangles.\n"
"Starting from the 2-triangle mesh, we refine several times and\n"
"measure the L2 error at each level.\n"
"\n"
"Expected result: convergence rate ~2 for all levels."
        );
        pause();

        // variables for reuse in Step 5
        size_t n_levels{ 6 };

        subheading( "How many refinement levels?" );
        {
            cout << "\n  Enter number of refinement levels (4-7, recommended 6): ";
            cout.flush();
            cin >> n_levels;
            n_levels = max( size_t(4), min( size_t(7), n_levels ) );
            output( "Running " + to_string(n_levels) + " refinement levels." );
            pause();

            // ------------------------------------------------------------------
            // Build initial 2-triangle mesh
            // ------------------------------------------------------------------
            output( "Building initial 2-triangle mesh..." );

            VSet<2U>       vset_current;
            create_2_Triangle_VSet( vset_current );

            // Build initial topology: one region containing both elements
            ModelTopology  topo_current( true );  // isoparametric
            {
                set<string>    fem_types;
                fem_types.insert( "ISOPARAMETRIC_LINEAR_TRIANGLE" );
                vector<size_t>  elms;
                for ( size_t i{0}; i < vset_current.Elements(); ++i )
                    elms.push_back(i);
                topo_current.AddDomain( "Model", fem_types, elms );
            }

            output( "Initial mesh: " + to_string(vset_current.Elements())
                    + " elements, " + to_string(vset_current.Vertices())
                    + " nodes." );

            // ------------------------------------------------------------------
            // Convergence table header
            // ------------------------------------------------------------------
            blank();
            divider('-');
            cout << "  LINEAR TRIANGLE (P1) CONVERGENCE\n";
            divider('-');
            cout << "  " << left
                 << setw(8)  << "Level"
                 << setw(10) << "Nodes"
                 << setw(12) << "Elements"
                 << setw(12) << "h"
                 << setw(16) << "L2 error"
                 << setw(10) << "Rate" << "\n";
            divider('-');

            vector<double>  h_values;
            vector<double>  L2_errors;
            VTK_Interface<2U>  vtk;

            // ------------------------------------------------------------------
            // Start at level 1: the 2-triangle mesh (level 0) has only 4 corner
            // nodes which all become Dirichlet constraints, leaving zero free DOFs.
            // One refinement gives 8 triangles and 9 nodes (5 interior) which is
            // the coarsest mesh with meaningful degrees of freedom.
            // ------------------------------------------------------------------

            // Perform the first refinement before the loop
            {
                output( "Pre-refining to level 1 (coarsest usable mesh)..." );
                cout.flush();

                const vector<size_t>  parent_cell_indices =
                    vset_current.Refine();

                ModelTopology  topo_refined( true );
                topo_refined.ModelName( topo_current.ModelName().c_str() );

                for ( auto sdom  = topo_current.DomainsBegin();
                           sdom != topo_current.DomainsEnd(); ++sdom )
                {
                    vector<size_t>  new_cell_ids;
                    new_cell_ids.reserve( (*sdom).second.second.size() * 4 );

                    for ( const size_t old_cid : (*sdom).second.second )
                        for ( size_t new_idx{0};
                              new_idx < parent_cell_indices.size(); ++new_idx )
                            if ( parent_cell_indices[new_idx] == old_cid )
                                new_cell_ids.push_back( new_idx );

                    assert( (*sdom).second.first.size() == 1 );
                    topo_refined.AddDomain( (*sdom).first.c_str(),
                                            (*sdom).second.first,
                                            new_cell_ids );
                }

                topo_refined.CheckCellNumbering();
                topo_current = topo_refined;

                output( "Level 1: " + to_string(vset_current.Elements())
                        + " elements, " + to_string(vset_current.Vertices())
                        + " nodes." );
            }

            vector<ConvergenceResult>  p1_results;
            p1_results.reserve( n_levels );

            for ( size_t level = 1; level <= n_levels; ++level )
            {
                // ----------------------------------------------------------
                // Build model
                // ----------------------------------------------------------
                VSet<2U>       vset_model( vset_current );
                ModelTopology  topo_model( topo_current );

                VSetConverter().ConvertElementTypesToOnesUsingLocalCoordinateSystem( vset_model );

                Model<2U>  model( topo_model, vset_model, variable_file.c_str(), true );
                model.CreateProperty( "pressure error", "perr", "Pa" );

                // Solve and measure
                const double L2 = solve_and_measure( model );
                const double h  = 1. / sqrt( static_cast<double>(
                                     model.Mesh().Elements()) / 2. );

                h_values.push_back( h );
                L2_errors.push_back( L2 );

                const double rate = ( level > 1 )
                    ? log( L2_errors[L2_errors.size()-2] / L2_errors.back() )
                    / log( h_values[h_values.size()-2]   / h_values.back()  )
                    : -1.;

                // Store result for deferred printing
                p1_results.push_back({ level,
                                       model.Mesh().Nodes(),
                                       model.Mesh().Elements(),
                                       h, L2, rate });

                // VTK output for first and last level
                if ( level == 1 || level == n_levels ) {
                    vtk.OutputDataToVTK( model, "p1_pressure",
                                         "fluid pressure",
                                         static_cast<long>(level) );
                    vtk.OutputDataToVTK( model, "p1_error",
                                         "pressure error",
                                         static_cast<long>(level) );
                    vtk.OutputDataToVTK( model, "p1_source",
                                         "nodal fluid volume source",
                                         static_cast<long>(level) );
                }

                // Refine for next level
                if ( level < n_levels )
                {
                    const vector<size_t>  parent_cell_indices =
                        vset_current.Refine();

                    ModelTopology  topo_refined( true );
                    topo_refined.ModelName( topo_current.ModelName().c_str() );

                    for ( auto sdom  = topo_current.DomainsBegin();
                               sdom != topo_current.DomainsEnd(); ++sdom )
                    {
                        vector<size_t>  new_cell_ids;
                        new_cell_ids.reserve(
                            (*sdom).second.second.size() * 4 );

                        for ( const size_t old_cid : (*sdom).second.second )
                            for ( size_t new_idx{0};
                                  new_idx < parent_cell_indices.size();
                                  ++new_idx )
                                if ( parent_cell_indices[new_idx] == old_cid )
                                    new_cell_ids.push_back( new_idx );

                        assert( (*sdom).second.first.size() == 1 );
                        topo_refined.AddDomain( (*sdom).first.c_str(),
                                                (*sdom).second.first,
                                                new_cell_ids );
                    }

                    topo_refined.CheckCellNumbering();
                    topo_current = topo_refined;
                }

            } // end for level

            // ------------------------------------------------------------------
            // Print the complete convergence table AFTER all solves are done
            // ------------------------------------------------------------------
            blank();
            divider('-');
            cout << "  LINEAR TRIANGLE (P1) CONVERGENCE\n";
            divider('-');
            cout << "  " << left
                 << setw(8)  << "Level"
                 << setw(10) << "Nodes"
                 << setw(12) << "Elements"
                 << setw(12) << "h"
                 << setw(16) << "L2 error"
                 << setw(10) << "Rate" << "\n";
            divider('-');

            for ( const auto& r : p1_results )
                print_convergence_row( r.level, r.nodes, r.elements,
                                       r.h, r.L2, r.rate );

            divider('-');

            // Check convergence rate
            if ( p1_results.size() >= 2 ) {
                const double last_rate = p1_results.back().rate;
                blank();
                output( "Final P1 convergence rate: "
                        + dbl_str(last_rate,3) );
                if ( last_rate >= 1.8 && last_rate <= 2.2 )
                    output( "PASS: rate ~2 as expected for P1 triangles." );
                else
                    output( "WARNING: rate deviates from expected value of 2." );
            }

            // VTK summary
            blank();
            output( "VTK files written:" );
            output( "  p1_pressure1.vtk  (coarsest mesh)" );
            output( "  p1_pressure" + to_string(n_levels)
                    + ".vtk  (finest mesh)" );
            output( "  p1_error1.vtk     (pointwise error, coarsest)" );
            output( "  p1_error" + to_string(n_levels)
                    + ".vtk     (pointwise error, finest)" );
            output( "  p1_source1.vtk, p1_source" + to_string(n_levels)
                    + ".vtk  (nodal load vector of f)" );
            blank();

        } // end n_levels scope
        pause();

        keypoint(
"P1 triangles converge at rate ≈2 for smooth solutions.\n"
"vset.Refine() returns parent_cell_indices[new_idx] = old_parent_idx.\n"
"The topology is rebuilt by finding all new cells per old domain.\n"
"topo.CheckCellNumbering() verifies the rebuilt topology is consistent.\n"
"VTK output shows the error peaks at (0.5, 0.5) -- the solution maximum."
        );
        pause();


// ====================================================================
// Step 5: Quadratic triangle convergence study
// ====================================================================
heading( 5, 6, "Quadratic triangle convergence study" );

        explain(
"We now repeat the convergence study with quadratic (P2) triangles.\n"
"\n"
"Starting from the same refined linear mesh, we convert each\n"
"mesh to quadratic triangles using VSetConverter's:\n"
"    ConvertLinearToQuadraticTriangles( vset )\n"
"\n"
"This adds midside nodes to each triangle edge, converting\n"
"ISOPARAMETRIC_LINEAR_TRIANGLE to ISOPARAMETRIC_QUADRATIC_TRIANGLE.\n"
"\n"
"Expected result: convergence rate ≥3 (L2 theory: 3; nodal\n"
"superconvergence on these uniform meshes can give up to 4).\n"
"\n"
"Note: we use at most 5 refinement levels for P2 (levels 0…min(n,5))\n"
"because each P2 mesh has about 4× as many nodes as the P1 mesh."
        );
        pause();

        subheading( "ConvertLinearToQuadraticTriangles" );
        code(
"// Convert linear triangles to quadratic using VSetConverter's:\n"
"ConvertLinearToQuadraticTriangles( vset );\n"
"\n"
"// This:\n"
"//   - adds a midside node on each edge\n"
"//   - changes element type from LINEAR_TRIANGLE to QUADRATIC_TRIANGLE\n"
"//   - doubles the number of nodes approximately\n"
"//   - does NOT change the number of elements\n"
"\n"
"// The quadratic elements use the same mesh topology\n"
"// but with higher-order interpolation."
        );
        pause();

subheading( "Running P2 convergence study..." );
{
    const size_t n_levels_p2 = min( n_levels, size_t(5) );

    // Rebuild from scratch for P2
    VSet<2U>       vset_p2_current;
    create_2_Triangle_VSet( vset_p2_current );

    ModelTopology  topo_p2_current( true );
    {
        set<string>    fem_types;
        fem_types.insert( "ISOPARAMETRIC_LINEAR_TRIANGLE" );
        vector<size_t>  elms;
        for ( size_t i{0}; i < vset_p2_current.Elements(); ++i )
            elms.push_back(i);
        topo_p2_current.AddDomain( "Model", fem_types, elms );
    }

    vector<double>  h_p2;
    vector<double>  L2_p2;
    VTK_Interface<2U>  vtk;

    vector<ConvergenceResult>  p2_results;
    p2_results.reserve( n_levels_p2 );

    for ( size_t level = 0; level <= n_levels_p2; ++level )
      {
        // Step 1: convert VSet to quadratic
        // This adds midside nodes AND updates element types in the VSet.
        VSet<2U>  vset_q( vset_p2_current );
        VSetConverter().ConvertLinearToQuadraticTriangles( vset_q );

        // Step 2: build quadratic topology from the linear topology.
        // The cell indices are unchanged (same elements, just more nodes).
        // We only need to update the element type strings.
        //
        // Note: ConvertLinearToQuadraticTriangles() already updated
        // the element types in vset_q. Here we update the ModelTopology
        // to match, because Model<2U> is constructed from BOTH.
        ModelTopology  topo_q( true );
        topo_q.ModelName( topo_p2_current.ModelName().c_str() );

        const bool isoparametric = topo_p2_current.IsoparametricFiniteElements();

        for ( auto it  = topo_p2_current.DomainsBegin();
                   it != topo_p2_current.DomainsEnd(); ++it )
        {
            assert( (*it).second.first.size() == 1 );
            const string  linear_etype = *(*it).second.first.begin();

            // Convert linear element type string to quadratic
            const auto q_type = getQuadraticType(
                isoparametric,
                static_cast<int8_t>( parseFiniteElementType(linear_etype) ) );

            const set<string>  q_fem_types{ parseFiniteElementType(q_type) };

            // Cell indices are unchanged -- same elements, just more nodes per element
            topo_q.AddDomain( (*it).first.c_str(),
                              q_fem_types,
                              (*it).second.second );
        }

        // Sanity check
        if ( !topo_q.QuadraticElementMesh() )
            output( "WARNING: quadratic topology not recognised." );

        // Convert to isoparametric local coordinate system
        VSetConverter().ConvertElementTypesToOnesUsingLocalCoordinateSystem( vset_q );

        Model<2U>  model_q( topo_q, vset_q, variable_file.c_str(), true );
        model_q.CreateProperty( "pressure error", "perr", "Pa" );

        const double L2 = solve_and_measure( model_q );
        const double h  = 1. / sqrt( static_cast<double>( model_q.Mesh().Elements()) / 2. );

        h_p2.push_back( h );
        L2_p2.push_back( L2 );

        const double rate = ( level > 0 )
            ? log( L2_p2[L2_p2.size()-2] / L2_p2.back() )
            / log( h_p2[h_p2.size()-2]   / h_p2.back()  )
            : -1.;

        // Store for deferred printing
        p2_results.push_back({ level,
                               model_q.Mesh().Nodes(),
                               model_q.Mesh().Elements(),
                               h, L2, rate });

        if ( level == 0 || level == n_levels_p2 ) {
            vtk.OutputDataToVTK( model_q, "p2_pressure", "fluid pressure", static_cast<long>(level) );
            vtk.OutputDataToVTK( model_q, "p2_error", "pressure error", static_cast<long>(level) );
        }

        // ------------------------------------------------------------------
        // Refine the LINEAR mesh for next level
        // (we always refine the linear mesh, then convert to quadratic)
        // ------------------------------------------------------------------
        if ( level < n_levels_p2 )
        {
            output( "Refining linear mesh to level " + to_string(level+1) + "..." );
            cout.flush();

            const vector<size_t>  parent_cell_indices = vset_p2_current.Refine();

            // Rebuild linear topology using parent cell mapping
            ModelTopology  topo_refined( true );
            topo_refined.ModelName( topo_p2_current.ModelName().c_str() );

            for ( auto sdom  = topo_p2_current.DomainsBegin();
                       sdom != topo_p2_current.DomainsEnd(); ++sdom )
            {
                vector<size_t>  new_cell_ids;
                new_cell_ids.reserve( (*sdom).second.second.size() * 4 );

                for ( const size_t old_cid : (*sdom).second.second )
                    for ( size_t new_idx{0};
                          new_idx < parent_cell_indices.size(); ++new_idx )
                        if ( parent_cell_indices[new_idx] == old_cid )
                            new_cell_ids.push_back( new_idx );

                assert( (*sdom).second.first.size() == 1 );
                topo_refined.AddDomain( (*sdom).first.c_str(),
                                        (*sdom).second.first,
                                        new_cell_ids );
            }

            topo_refined.CheckCellNumbering();
            topo_p2_current = topo_refined;

            output( "Level " + to_string(level+1) + ": "
                    + to_string(vset_p2_current.Elements()) + " elements." );
        }
    }
    divider('-');

    // Print P2 table after all solves
    blank();
    divider('-');
    cout << "  QUADRATIC TRIANGLE (P2) CONVERGENCE\n";
    divider('-');
    cout << "  " << left
         << setw(8)  << "Level"
         << setw(10) << "Nodes"
         << setw(12) << "Elements"
         << setw(12) << "h"
         << setw(16) << "L2 error"
         << setw(10) << "Rate" << "\n";
    divider('-');

    for ( const auto& r : p2_results )
        print_convergence_row( r.level, r.nodes, r.elements,
                               r.h, r.L2, r.rate );

    divider('-');

    if ( p2_results.size() >= 2 ) {
        const double last_rate = p2_results.back().rate;
        blank();
        output( "Final P2 convergence rate: "
                + dbl_str(last_rate,3) );
        // L2 theory for P2: rate 3; up to 4 at the nodes of uniform meshes (superconvergence)
        if ( last_rate >= 2.7 && last_rate <= 4.5 )
            output( "PASS: rate ≥ 3 as expected for P2 triangles." );
        else
            output( "WARNING: rate deviates from the expected value of 3 (to 4)." );
    }
 }
pause();



    // ========================================================================
    // Step 6: Comparison and interpretation
    // ========================================================================
    heading( 6, 6, "Comparison and interpretation" );

    explain(
"The convergence study demonstrates two fundamental FEM concepts:\n"
"\n"
"1. CONVERGENCE: the numerical solution approaches the exact solution\n"
"   as the mesh is refined. This is guaranteed for well-posed problems\n"
"   and consistent, stable FEM formulations.\n"
"\n"
"2. CONVERGENCE RATE: the rate at which the error decreases.\n"
"   This depends on the polynomial order of the elements:\n"
"     P1 (linear):    rate ≈2  -- error ∝ h²\n"
"     P2 (quadratic): rate ≥3  -- error ∝ h³ (or better)\n"
"\n"
"Practical implication:\n"
"  To reduce the error from ≈10⁻¹ to < 10⁻⁴ (factor 1000):\n"
"    P1 (rate 2): h must shrink ≈32×  (5 halvings)\n"
"    P2 (rate 3): h must shrink  10×  (≈3.3 halvings)\n"
"\n"
"P2 elements are more expensive per element but far more efficient\n"
"per unit of accuracy for smooth problems."
    );
    pause();

    subheading( "Efficiency comparison" );
    {
        // Compute approximate cost comparison
        // Assume error_P1 ≈ C1·h², error_P2 ≈ C2·h³ (L2 rates)
        // For same error ε:
        //   P1: h_P1 = √(ε/C1)     --> N_P1 ∝ 1/h_P1²
        //   P2: h_P2 = ∛(ε/C2)     --> N_P2 ∝ 1/h_P2²

        cout << "  Cost to achieve L2 error < ε (assuming rates 2 for P1 and 3 for P2):\n\n";
        cout << "  " << left
             << setw(14) << "Target error"
             << setw(20) << "P1 elements needed"
             << setw(20) << "P2 elements needed"
             << setw(12) << "P2/P1 ratio" << "\n";
        divider('-');

        // Use approximate constants from the convergence study
        // C1 ~ 0.1 (typical for P1 on unit square)
        // C2 ~ 0.01 (typical for P2 on unit square)
        constexpr double C1 = 0.1;
        constexpr double C2 = 0.01;

        const double targets[] = { 1e-2, 1e-3, 1e-4, 1e-5, 1e-6 };
        for ( double eps : targets ) {
            const double h_p1 = sqrt( eps / C1 );
            const double h_p2 = cbrt( eps / C2 );
            const double N_p1 = 2. / (h_p1 * h_p1);  // 2 triangles per h²
            const double N_p2 = 2. / (h_p2 * h_p2);
            const double ratio = N_p2 / N_p1;

            cout << "  " << left
                 << setw(14) << sci_str(eps,0)
                 << setw(20) << to_string(static_cast<size_t>(N_p1))
                 << setw(20) << to_string(static_cast<size_t>(N_p2))
                 << setw(12) << dbl_str(ratio,3) << "\n";
        }
        divider('-');
        output( "P2 requires far fewer elements for the same accuracy." );
        output( "The advantage grows as the target error decreases." );
    }
    pause();

    subheading( "When does high-order NOT help?" );
    explain(
"P2 elements are NOT always better than P1:\n"
"\n"
"  1. NON-SMOOTH SOLUTIONS: if p has discontinuities or sharp gradients\n"
"     (e.g. at material interfaces), the convergence rate drops to ~1\n"
"     for both P1 and P2. Mesh refinement near the singularity\n"
"     (adaptive refinement) is more effective than high order.\n"
"\n"
"  2. HETEROGENEOUS PERMEABILITY: if k(x,y) is discontinuous,\n"
"     the solution gradient is discontinuous at material interfaces.\n"
"     P2 elements do not help here -- use mesh refinement instead.\n"
"\n"
"  3. VERY COARSE MESHES: on the coarsest meshes, P2 may not yet\n"
"     be in the asymptotic regime. The rate may be lower than 3.\n"
"\n"
"For the Jura-slope1 model used in other examples, P1 elements are appropriate\n"
"because the permeability is discontinuous at formation boundaries."
    );
    pause();

    subheading( "Reading the VTK output in ParaView" );
    explain(
"Open the VTK files in ParaView:\n"
"\n"
"  p1_pressure1.vtk    -- P1 solution on coarsest mesh (level 1)\n"
"  p1_pressureN.vtk    -- P1 solution on finest mesh (level N)\n"
"  p1_error1.vtk       -- pointwise error on coarsest mesh\n"
"  p1_errorN.vtk       -- pointwise error on finest mesh\n"
"  p1_source1/N.vtk    -- nodal load vector ∫ Nⱼ f dV\n"
"  p2_pressure0.vtk    -- P2 solution on coarsest mesh (level 0)\n"
"  p2_error0.vtk       -- P2 pointwise error on coarsest mesh\n"
"  p2_pressureM.vtk, p2_errorM.vtk -- P2 on finest mesh, M = min(N,5)\n"
"\n"
"What to look for:\n"
"  1. The pressure field should look like sin(πx)·sin(πy)\n"
"     -- a smooth dome with maximum at (0.5, 0.5)\n"
"  2. The error field should also peak at (0.5, 0.5)\n"
"     -- where the solution curvature is largest\n"
"  3. The P2 error on the coarsest mesh should be comparable\n"
"     to the P1 error on a much finer mesh\n"
"  4. Use 'Plot Over Line' to extract a 1D profile and compare\n"
"     the numerical and exact solutions directly"
    );
    pause();

    keypoint(
"Mesh convergence confirms the FEM implementation is correct.\n"
"P1 rate ≈2, P2 rate ≥3 for smooth solutions on the unit square.\n"
"P2 is more efficient per unit of accuracy for smooth problems.\n"
"For non-smooth problems (discontinuous k), use mesh refinement.\n"
"The MMS is the standard verification tool for FEM codes."
    );
    pause();


    // ========================================================================
    // Closing screen
    // ========================================================================
    blank();
    divider();
    cout << "\n"
         << "  You have completed Example 7: Mesh Convergence Study\n\n"
         << "  Steps covered:\n\n"
         << "    1.  The method of manufactured solutions\n"
         << "    2.  The unit square mesh and refinement strategy\n"
         << "    3.  Expected convergence rates\n"
         << "    4.  Linear triangle (P1) convergence study\n"
         << "    5.  Quadratic triangle (P2) convergence study\n"
         << "    6.  Comparison and interpretation\n\n"
         << "  Key concepts:\n\n"
         << "    - MMS: choose p_exact, compute f, solve, compare\n"
         << "    - VSet::Refine(): splits each triangle into 4\n"
         << "    - ConvertLinearToQuadraticTriangles(): adds midside nodes\n"
         << "    - P1 convergence rate ≈2  (error ∝ h²)\n"
         << "    - P2 convergence rate ≥3  (error ∝ h³ or better)\n"
         << "    - L2 error norm: √( Σ (p_h − p_exact)² / N )\n"
         << "    - Convergence rate = log(eᵢ/eᵢ₊₁) / log(hᵢ/hᵢ₊₁)\n"
         << "    - P2 far more efficient for smooth problems\n"
         << "    - High order does NOT help for non-smooth solutions\n\n"
         << "\n";
    divider();
    pause( "  [ Press ENTER to exit ]" );

    // Restore working directory
    error_code ec;
    filesystem::current_path( "../../example_inputs/", ec );
    if ( ec )
        cerr << "\nMeshConvergence_Example: could not restore "
             << "working directory: " << ec.message() << "\n";

    cout.flags( old_flags );
} // Run()

} // csmp

