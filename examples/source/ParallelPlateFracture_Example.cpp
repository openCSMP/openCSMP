// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "ParallelPlateFracture_Example.h"

#include "Model.h"
#include "ModelTopology.h"
#include "Region.h"
#include "PDE_Integrator.h"
#include "ConstantFactor.h"

// interfaces
#include "ANSYS_Interface.h"
#include "TRIANGLE_Interface.h"
#include "VSetConverter.h"
#include "VTK_Interface.h"

// fluid pressure algorithm and velocity computation
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "VelocityAndVolumeFlux.h"
#include "LinearSolver.h"

// utilities
#include "CSMP_definitions.h"
#include "CSMP_highLevelUtilities.h"
#include "parallelPlatePermeabilityFromChannelWidth.h"
#include "ModelTime.h"
#include "StatisticalAnalyzer.h"
#include <algorithm>
#include <filesystem>
#include <limits>
#include <stdexcept>

using namespace std;

namespace csmp {

void ParallelPlateFracture_Example::Specifications()
{
  SetTitle( "Parallel-plate-fracture permeability and fluid pressure distribution" );
  SetDifficulty( 3 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "SKM" );
  AddDescription( "Fracture permeability from local aperture a (parallel-plate law k = a²/12), then steady-state Darcy flow" );
  AddDescription( "−∇·((k/μ)∇p) = 0 with quadratic finite elements, Dirichlet p = 1.01×10⁵ Pa (LEFT) and 1.00×10⁵ Pa (RIGHT)" );
  AddDescription( "Model then gets saved to a binary VSet file ('example2'), rebuilt from it and the pressure recomputed" );
  AddDescription( "with a LEFT-RIGHT pressure gradient of ρ_w·g = 9806.65 Pa/m (p_RIGHT = 10⁵ Pa);" );
  AddDescription( "finally volume-flux histograms per region are written (Maple format)" );
  AddDescription( "linear solver: GMRES + ILU(0) with relative tolerance 1e-8 instead of the default 1e-10, which it does not reach (see the comment at the solver in the source and PETSc_Settings.h)" );
  AddDescription( "source in: ParallelPlateFracture_Example.cpp" );
  AddRequirement( "CSMP native format model 'veins_20k.1' (prompted, default) in csmp_native_format_models" );
  AddRequirement( "  (generated from the Triangle files input_meshes/veins_20k.1.* by 'Build CSMP native format models using various interfaces')" );
  AddRequirement( "ParallelPlateFracture_Example-variables.txt (variable file) and flux_histogram.bins (histogram bins) in variables_and_configuration_files" );
}


/** *****************************************************************************************
 
   2D steady-state calculation of parallel-plate permeability in a fracture set that
   is represented by a surface mesh: k = a²/12 from the local fracture aperture a
   (minimum channel width 1 μm); matrix k = 10⁻¹⁴ m², porosity φ = 1 (fractures), 0.25 (matrix).
   Subsequently, the fluid pressure distribution
        −∇·( (k/μ) ∇p ) = Q_v ,   μ = 1.0×10⁻³ Pa·s ,  Q_v = 0
   is computed using a quadratic finite-element approximation. Dirichlet essential conditions
   are applied at left (p = 1.01×10⁵ Pa) and right (p = 1.00×10⁵ Pa) boundaries,
   and velocity q = −(k/μ)∇p and volume flux are post-processed.

   Later, the model is saved to a binary VSet file ('example2') and a new model
   is built from the vset file. The Dirichlet conditions on the LEFT and RIGHT boundaries
   are changed so that the pressure gradient between them equals ρ_w·g per meter
   (ρ_w = 1000 kg/m³, g = 9.80665 m/s², p_RIGHT = 10⁵ Pa, p_LEFT = p_RIGHT + ρ_w·g·L with
   L the model width); TOP and BOTTOM remain no-flow and no gravity term is used.
   The pressure is recomputed and the results are written to file. Finally, volume-flux histograms per
   region of the first model are computed with the bins in 'flux_histogram.bins' and written
   in Maple format.

   Use the CSMP native model veins_20k.1 (converted from the Triangle mesh file set veins_20k.1).
   Output (VTK): permeability0, fluid-pressure0/1/2, velocity1/2, nvelocity1/2, volume-flux1/2.

   You can use either Paraview or the TCL/TK viewer 'example_viewer.tcl' to visualize output.
   
   @todo SKM:  REWRITE: simplify the example to VSet operations: input and output only

***************************************************************************************** */
void ParallelPlateFracture_Example::Run()
{
    cout<< "\nParallelPlateFracture_Example::Run: 2D Steady-state fluid pressure distribution in a fractured rock."<< endl;
    /*
    cout<< "\n\tUse input mesh from Triangle (1)='veins_20k.1' or ANSYS (2)=any model with a region called 'fractures'?  ";
    int option1(1);
    cin >> option1;
    string file_name{"veins_20k.1"};
    if ( option1 != 1 ) {
        cout <<"\n\tEnter name of input file set: ";
        cin >> file_name;
      }
    const bool isoparametric(true), extra_checks(true);
  
    cout <<"\n\tChoose either a linear (1) or quadratic (2) finite element approximation: ";
    int option2(1);
    cin >> option2;

    // 1.0 Set up the storage containers to read in a 'Triangle' Finite Element Mesh
    //     Also set up the converter that converts the linear input triangles to
    //     quadratic (6 nodes) traingular finite elements
    // -----------------------------------------------------------------------------
    VSet<2U>       mesh_container;
    ModelTopology  mesh_topology(isoparametric);
    Model<2U>*     model(0);
  
    // 1.1 Now read in a Triangle or ANSYS input mesh and convert linear triangles
    //     into ones with quadratic interpolation functions if so requested
    // --------------------------------------------------------------------------
    if ( option1 == 1 ) {
         TRIANGLE_Interface  mesh_interface;
         mesh_interface.ReadTriangle2DMesh( file_name.c_str(), mesh_container, isoparametric, extra_checks );
         if ( option2 == 2 ) VSetConverter<2U>().ConvertLinearToQuadraticTriangles( mesh_container );
         model = new Model<2U>( mesh_container, "ParallelPlateFracture_Example-variables.txt" );
      }
    // or else use an ANSYS mesh
    else {
         ANSYS_Interface  mesh_interface(isoparametric);
         const bool binary_file( true );
         mesh_interface.Read_ANSYS_Mesh( file_name.c_str(), mesh_container, mesh_topology, binary_file, true );
         mesh_topology.ReduceToDomains( file_name.c_str() );
         map<size_t,size_t>  old_and_new_elmtids;
         mesh_topology.CreateNewCellNumbers( old_and_new_elmtids );
         mesh_container.ReduceTo( old_and_new_elmtids );
         old_and_new_elmtids.clear();
         // optional: scaling the model to a target size
         // mesh_container.ScaleCoordinateToRange( 'x', 0., 0.005 );
         // mesh_container.ScaleCoordinateToRange( 'y', 0., 0.007 );
         if ( option2 == 2 ) VSetConverter<2U>().ConvertLinearToQuadraticTriangles( mesh_container );
         model = new Model<2U>( mesh_topology, mesh_container, "ParallelPlateFracture_Example-variables.txt", true );
      }
    mesh_container.Erase();
    */

    // ------------------------------------------------------------
    // 1. Load CSMP native format model
    // ------------------------------------------------------------
    string model_name;
    cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'veins_20k.1':"<<endl;
    cin.ignore();
    getline(cin, model_name);
    if (model_name.length() == 0) model_name = "veins_20k.1";

    //find the name of current example source file
    string file_name = GetExampleFileName(__FILE__);
    string variable_file = "ParallelPlateFracture_Example-variables.txt";
    //create of directory with current example name, go into this directory, and copy input files into it.
    CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file);
    // sampling intervals of the volume-flux histograms (StatisticalAnalyzer::DefineBins() below)
    {
      const filesystem::path bins_file( "../../example_inputs/variables_and_configuration_files/flux_histogram.bins" );
      if ( !filesystem::is_regular_file( bins_file ) )
        throw std::runtime_error( "\n\nError: file 'flux_histogram.bins' does not exist in example_inputs/variables_and_configuration_files/, example cannot run, please check.\n" );
      filesystem::copy_file( bins_file, "flux_histogram.bins", filesystem::copy_options::overwrite_existing );
    }
    //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
    auto  model = new Model<2U>(model_name, variable_file);

    printModelDimensions( *model );
  

    // 2. Input the initial Conditions (the permeability is read in
    //    with the native model, originally from the 'Triangle' input files)
    // -------------------------------------------------------------
    model->InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.0) );
    model->InputPropertyValue( "porosity",            makeScalar(PLAIN,0.1) );
    model->InputPropertyValue( "fluid pressure",      makeScalar(PLAIN,0.0) );


    // 3. Form a region named "fractures" from high permeability
    //    finite elements in permeability range 10⁻¹² to 10⁻⁸ m²,
    //    and a region "matrix" from the range 10⁻¹⁶ to 10⁻¹⁴ m²
    // -----------------------------------------------------
    //if ( option1 == 1 ) {
         printRangeOfVariable( *model, "permeability", true );
         cout << "\nFORMING THE REGION 'fractures': " << endl; // unique region = true
         model->FormRegionFrom( "fractures", "permeability", 1.0e-12, 1.0e-08, true );
         cout << "\nFORMING THE REGION 'matrix': " << endl;
         model->FormRegionFrom( "matrix", "permeability", 1.0e-16, 1.0e-14, true );
      //}

    // Changing porosity to 1.0 in region "fractures" and 0.25 in "matrix"; matrix k = 10⁻¹⁴ m²
    model->Region("fractures").InputPropertyValue( "porosity",  makeScalar(PLAIN,1.0) );
    model->Region("matrix").InputPropertyValue( "porosity",     makeScalar(PLAIN,0.25) );
    model->Region("matrix").InputPropertyValue( "permeability",  makeScalar(PLAIN,1.0e-14) );


    // 4. Computing the fracture permeability from the aperture a: k = a²/12
    //   (note that this works variably well depending on the number of FE that span across
    //    the fractures)
    // -------------------------------------------------------------------------------------
    const double minimum_channel_width( 1.0e-6 ); // one micrometer
    parallelPlatePermeabilityFromChannelWidth( *model, "fractures", "aperture", minimum_channel_width );
    printRangeOfVariable( *model, "permeability" );


    // 5.  Assign Dirichlet boundary conditions for the fluid pressure
    //     at the left (1.01×10⁵ Pa) and right (1.00×10⁵ Pa) boundary of the model
    // ---------------------------------------------------------------
    model->InputBoundaryValue( LEFT,  "fluid pressure", makeScalar(DIRICH,1.01e+5) );
    model->InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,1.00e+5) );


    // 6. Calculating "conductivity" = k/μ (μ = 10⁻³ Pa·s) from permeability using Interrelation subclass
    // ------------------------------------------------------------------------------------
    const double fluid_viscosity(1.0e-03);
    ConstantFactor<2U,divides>  conductivity( model->Database(),
                                             "conductivity", "permeability",
                                              fluid_viscosity );
    model->Apply( conductivity );
    printRangeOfVariable( *model, "conductivity" );


    // 7. Output the boundary conditions and initial values to VTK
    // -----------------------------------------------------------
    VTK_Interface<2U>  vtk_output;

    // VTK output
    vtk_output.OutputDataToVTK( *model, "permeability",   "permeability",   0 );
    vtk_output.OutputDataToVTK( *model, "fluid-pressure", "fluid pressure", 0 );


    // 8.  Building the PDE Integrator "total_pressure_quadratic" adding PDE_Operator
    //     subclasses such that the Algorithm equates to [K]{p} = {Q}, i.e. the FE
    //     discretization of −∇·((k/μ)∇p) = Q_v
    //     A post processing operation is added to compute fluid velocities and
    //     fluxes (here the boolean in the constructor of the post-processor is false;
    //     element velocities are extrapolated to the nodes separately below)
    // --------------------------------------------------------------------------------------
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Solver                samg_solver;
    PDE_Integrator<2U,Element>  total_pressure_quadratic(samg_solver);
#else
    CSMP_DEFAULT_LINEAR_SOLVER  linear_solver;
    PDE_Integrator<2U,Element>  total_pressure_quadratic(linear_solver);
    // Linear solver: with quadratic elements, the pressure matrix of this 43373-unknown system is not suited to CG + GAMG
    // (the preconditioner becomes indefinite, KSP_DIVERGED_INDEFINITE_PC), so the default GMRES + ILU(0) is used. It
    // reduces the residual steadily but does not reach the default relative tolerance of 1e-10 within its 1000 iterations
    // (KSP_DIVERGED_ITS); 1e-8 is reached and is accurate enough for the pressure and flux distribution shown here
    // (see PETSc_Settings.h).
#if !defined(CSMP_WITH_SAMG_SOLVER) && defined(CSMP_WITH_PETSC_SOLVER) && !defined(CSMP_WITH_DUNE_ISTL)
    linear_solver.GetSolverSettings()->SetRelativeTolerance( 1.0e-8 );
#endif
#endif

    // conductance matrix [K] on the left-hand side
    NumIntegral_dNT_lhsop_dN_dV<2U> conductance( model->Database(),"conductivity","fluid pressure","fluid pressure" );
    // source vector {Q} on the right-hand side
    NumIntegral_NT_rhsop_N_dV<2U>   source( model->Database(),"fluid volume source","fluid pressure" );
    // post-processing operation to compute flow velocities
    VelocityAndVolumeFlux<2U>    velocity( *model, "conductivity","porosity","fluid pressure", false );

    // add PDE_Operators to the FE Algorithm
    total_pressure_quadratic.Add( &conductance );
    total_pressure_quadratic.Add( &source );
    // add post-process to the FE Algorithm
    total_pressure_quadratic.AddPostProcess( &velocity );


    // 9. Pass the FE algorithm to the Model and solve [K]{p} = {Q}
    // --------------------------------------------------------------------
    model->Apply( total_pressure_quadratic );
    model->ExtrapolateCellToNodeProperty("velocity", "nodal velocity");


    // 10. Output the range of the variables "fluid pressure", "velocity",
    //    "nodal velocity", "pore velocity", "volume flux" and "conductivity"
    // -------------------------------------------------------------------
    printRangeOfVariable( *model, "fluid pressure" );
    printRangeOfVariable( *model, "velocity" );
    printRangeOfVariable( *model, "nodal velocity" );
    printRangeOfVariable( *model, "pore velocity" );
    printRangeOfVariable( *model, "volume flux" );
    printRangeOfVariable( *model, "conductivity" );


    // 11. Output the results to VTK files
    // -----------------------------------
    vtk_output.OutputDataToVTK( *model, "fluid-pressure", "fluid pressure",    1 );
    vtk_output.OutputDataToVTK( *model, "velocity",       "velocity",          1 );
    vtk_output.OutputDataToVTK( *model, "nvelocity",      "nodal velocity",    1 );
    vtk_output.OutputDataToVTK( *model, "volume-flux",    "volume flux",       1 );


    // 12. Write the entire model to a CSMP binary VSet file ('example2', model time 1)
    // ------------------------------------------------------
    double& model_time( ModelTime::Instance().modelTime );
    VSet<2U> saved_model, input_model;
    cout << "\nSaving model to VSet... " << endl;
    model->Region("Model").OutputTo( saved_model );
    saved_model.OutputTo( "example2", model_time=1. );


    // 13. Read in VSet file and build a second Model 'model_from_vset'
    // ---------------------------------------------------------------------------
    input_model.InputFrom( "example2", model_time );
    Model<2U>  model_from_vset( input_model, "ParallelPlateFracture_Example-variables.txt" );


    // 14. Dirichlet conditions on the LEFT and RIGHT boundaries such that the
    //     pressure gradient between them equals the hydrostatic one, ρ_w·g per meter:
    //       p_RIGHT = p₀ ,  p_LEFT = p₀ + ρ_w·g·L   (L = model width)
    //     (no gravity term in the equation; TOP and BOTTOM remain no-flow)
    // ---------------------------------------------------------------------------
    {
      constexpr double rho_w{ 1000.0 };    // water density (kg/m³)
      constexpr double g{ 9.80665 };       // acceleration of gravity (m/s²)
      constexpr double p0{ 1.0e+5 };       // fluid pressure on the RIGHT boundary (Pa)

      double x_min{ std::numeric_limits<double>::max() }, x_max{ -std::numeric_limits<double>::max() };
      for ( const auto& nit : model_from_vset.Region("Model").NodeVector() ) {
          x_min = std::min( x_min, nit->x() );
          x_max = std::max( x_max, nit->x() );
        }
      const double width{ x_max - x_min };

      model_from_vset.InputBoundaryValue( LEFT,  "fluid pressure", makeScalar(DIRICH, p0 + rho_w * g * width) );
      model_from_vset.InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH, p0) );

      cout << "\nPressure gradient LEFT -> RIGHT: ρ_w·g = " << rho_w * g << " Pa/m over "
           << width << " m (p_LEFT = " << p0 + rho_w * g * width << " Pa, p_RIGHT = " << p0 << " Pa)" << endl;
    }


    // 15. Reuse the fluid pressure algorithm and compute new fluid pressure
    // ----------------------------------------------------------------------
    // (the matrix gets rebuild because we now have different Dirichlet boundary conditions)
    total_pressure_quadratic.Reset(false);
    model_from_vset.Apply( total_pressure_quadratic );


    // 16. Output the range of the variables "fluid pressure", "velocity",
    //     "nodal velocity", "pore velocity", "volume flux" and "conductivity" for the new Model
    // --------------------------------------------------------------------
    printRangeOfVariable( model_from_vset, "fluid pressure" );
    printRangeOfVariable( model_from_vset, "velocity" );
    model_from_vset.ExtrapolateCellToNodeProperty("velocity", "nodal velocity");
    printRangeOfVariable( model_from_vset, "nodal velocity" );
    printRangeOfVariable( model_from_vset, "pore velocity" );
    printRangeOfVariable( model_from_vset, "volume flux" );
    printRangeOfVariable( model_from_vset, "conductivity" );


    // 17. Output the results of the new Model to VTK
    // --------------------------------------------------------------------
    // VTK output
    vtk_output.OutputDataToVTK( model_from_vset, "fluid-pressure", "fluid pressure", 2 );
    vtk_output.OutputDataToVTK( model_from_vset, "velocity",       "velocity",       2 );
    vtk_output.OutputDataToVTK( model_from_vset, "nvelocity",      "nodal velocity", 2 );
    vtk_output.OutputDataToVTK( model_from_vset, "volume-flux",    "volume flux",    2 );


    // 18. Analysis of results using StatisticalAnalyzer: histograms of "volume flux" (log₁₀)
    //     per region of the first model, bins from 'flux_histogram.bins', Maple output
    // ------------------------------------------------------------------------------------
    StatisticalAnalyzer<2U>                  flux_histogram( *model );
    HistogramBins                            bins;
    map<string,pair<HistogramBins,size_t> >  results;

    flux_histogram.DefineBins( "flux_histogram.bins", bins );
    flux_histogram.RegionPropertyHistograms( "volume flux", bins, results );
    const bool  take_log10_of_data(true);
    flux_histogram.OutputRegionPropertyHistogramsMaple( "volume flux", bins,
                                                         results, take_log10_of_data );
    cout <<"\nExample: That's it..."<< endl;
    delete model;

    filesystem::current_path("../../example_inputs/");

} // end Run

} // csmp
