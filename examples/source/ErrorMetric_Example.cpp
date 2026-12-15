// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "ErrorMetric_Example.h"

#include "Region.h"
#include "PDE_Integrator.h"
#include "ANSYS_Model3D.h"
#include "SteadyStateDiffusor.h"
#include "VelocityAndVolumeFlux.h"
#include "CSMP_highLevelUtilities.h"

// Interrelations
#include "ConstantFactor.h"

// outputting
#include "VTK_Interface.h"
#include "VTU_Interface.h"

// implicit scheme
#include "InputDataManager.h"

using namespace std;

namespace csmp{

void ErrorMetric_Example::Specifications()
{
  SetTitle( "Error Metric" );
  SetDifficulty( 3 );
  SetCategory( "Numerical Methods" );
  AddAuthor( "SKM" );
  AddDescription( "fluid pressure computation and evaluation of the discretization error" );
  AddDescription( "source in: ErrorMetric_Example.cpp" );
  AddDescription( "solves −∇·((k/μ)∇p) = Q_v for steady-state fluid pressure (μ = 10⁻³ Pa·s), computes velocity," );
  AddDescription( "the Hessian H of p, its largest |eigenvalue| ('maximum curl', i.e. curvature) and an element-wise" );
  AddDescription( "interpolation error estimate e = maxᵢ dᵢ²|λᵢ|/8 (Pa) with its error metric tensor M = Σ (dᵢ²|λᵢ|/8) vᵢvᵢᵀ;" );
  AddDescription( "results also in <model>_error_metric*.vtu (show M with ParaView's Tensor Glyph filter)" );
  AddRequirement( "CSMP native format model 'prism_test' (prompted, default) in csmp_native_format_models," );
  AddDescription( "linear solver: CG + GAMG (PETSc) for the symmetric positive definite pressure matrix; the default GMRES + ILU(0) does not converge for it (see the comment at the solver in the source and PETSc_Settings.h)" );
  AddRequirement( "  prism_test-configuration.txt and ErrorMetric_Example-variables.txt (variable file) in variables_and_configuration_files" );
  AddRequirement( "  (model must contain regions 'Model', 'FRAC_VOLUMES' and 'MATRIX')" );
}


/** *****************************************************************************************

   3D fluid pressure computation and evaluation of the discretization error incurred.

   Steady-state pressure equation solved with FEM:
        −∇·( (k/μ) ∇p ) = Q_v ,   μ = 1.0×10⁻³ Pa·s
   followed by velocity/volume flux post-processing, the Hessian H = ∇(∇p),
   the largest |eigenvalue| of H per node ("maximum curl", the maximum curvature of p)
   and a per-element estimate of the linear interpolation error
        eᵢ = dᵢ²·|λᵢ| / 8 ,   e = maxᵢ eᵢ   (Pa)
   along the eigenvectors vᵢ of the (symmetrised) Hessian, dᵢ being the element length in
   direction vᵢ (1D bound: |p − Πp| ≤ h²/8 · max|p''|). The positive semi-definite error metric
   tensor M = Σ eᵢ vᵢvᵢᵀ is stored in "discretization error" for visualisation (ellipsoid glyphs),
   e in "discretization error magnitude" and e/(p_max − p_min) in "relative discretization error".

   Default input: CSMP native model 'prism_test' (binary files) with
   prism_test-configuration.txt and variable file ErrorMetric_Example-variables.txt.
   Output (VTK): fluid-pressure1, velocity1, volume-flux1, hessian1 (+ FRAC_VOLUMES_/MATRIX_),
   curl1 (+ FRAC_VOLUMES_), discretization-error1, discretization-error-magnitude1 (+ FRAC_VOLUMES_).
   Output (VTU): <model>_error_metric (fluid pressure, velocity, maximum curl, discretization error,
   discretization error magnitude, relative discretization error) for region 'Model'.

  **************************************************************************************** */
void ErrorMetric_Example::Run()
{
  // ESTABLISHING OUTPUTSTREAM FROM BASECLASS
  //ostream &cout = *GetStream();

    /*
    const string model_name("prism_test");
    ANSYS_Model3D  model( model_name.c_str(), "ErrorMetric_Example-variables.txt" );
    */

    // ------------------------------------------------------------
    // 0. Load CSMP native format model
    // ------------------------------------------------------------
    string model_name;
    cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'prism_test':"<<endl;
    cin.ignore();
    getline(cin, model_name);
    if (model_name.length() == 0) model_name = "prism_test";

    //find the name of current example source file
    string file_name = GetExampleFileName(__FILE__);
    string variable_file = "ErrorMetric_Example-variables.txt";
    string config_file = model_name;
    //create of directory with current example name, go into this directory, and copy input files into it.
    CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file, config_file);

    //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
    Model<3U>  model( model_name, variable_file );

    printModelDimensions( model, true );

    InputDataManager<3U>  model_configuration;

    model_configuration.ConfigureFromFile( model, model_name.c_str(),
                                           false, true, true, true, false );


   // -----------------------------------------------------------------------
   // 1. "conductivity" = k/μ (mobility, m²/(Pa·s)) and other interrelations
   // -----------------------------------------------------------------------
    const double fluid_viscosity(1.0e-03);
    ConstantFactor<3U,divides>  conductivity( model.Database(),
                                             "conductivity", "permeability",
                                              fluid_viscosity );
    model.Apply( conductivity );
    printRangeOfVariable( model, "conductivity" );


   // -----------------------------------------------------------------------
   // 2. steady-state fluid pressure: −∇·((k/μ)∇p) = Q_v
   // -----------------------------------------------------------------------
    // Linear solver: SteadyStateDiffusor::AdjustSolverSettings() selects CG + GAMG for the symmetric positive definite
    // pressure matrix when PETSc is the solver. The general default, GMRES + ILU(0), does not converge for this matrix within
    // its 1000 iterations (KSP_DIVERGED_ITS): ILU(0) is too weak a preconditioner for it (see PETSc_Settings.h).
    SteadyStateDiffusor<3U,Element> steady_state_pressure( model, "conductivity", "fluid pressure",
                                                                        "fluid volume source" );

    VelocityAndVolumeFlux<3U>  postpro0( model, "conductivity", "porosity", "fluid pressure" );

    steady_state_pressure.AddPostProcess( &postpro0 );
    steady_state_pressure.ComputeSteadyState( model.Region("Model") );

    printRangeOfVariable( model, "fluid pressure" );
    printRangeOfVariable( model, "velocity" );
    printRangeOfVariable( model, "pore velocity" );

    VTK_Interface<3U>  vtk_output;
    vtk_output.OutputDataToVTK( model, "fluid-pressure", "fluid pressure", 1 );
    vtk_output.OutputDataToVTK( model, "velocity",       "velocity",       1 );
    vtk_output.OutputDataToVTK( model, "volume-flux",    "volume flux",    1 );


   // -----------------------------------------------------------------------
   // 3. Computing the error metric for the FEM solution of fluid pressure
   //    (Hessian H = ∇(∇p) obtained by differentiating the extrapolated gradient twice)
   // -----------------------------------------------------------------------
    model.CopyGradientOfProperty_A_To_B( "fluid pressure", "fluid pressure gradient" );
    model.ExtrapolateCellToNodeProperty("fluid pressure gradient","nodal fluid pressure gradient");
    model.CopyGradientOfProperty_A_To_B( "nodal fluid pressure gradient", "fluid pressure gradient2" );
    model.ExtrapolateCellToNodeProperty("fluid pressure gradient2","nodal fluid pressure gradient2");

    vtk_output.OutputDataToVTK( model, "hessian", "fluid pressure gradient2", 1 );
    vtk_output.OutputDataToVTK( model, "FRAC_VOLUMES", "hessian", "fluid pressure gradient2", 1, true );
    vtk_output.OutputDataToVTK( model, "MATRIX",       "hessian", "fluid pressure gradient2", 1, true );

    assignLargestEigenValueOfTo( model, "nodal fluid pressure gradient2", "maximum curl" );

    printRangeOfVariable( model, "maximum curl" );
    vtk_output.OutputDataToVTK( model, "curl", "maximum curl", 1, true );
    vtk_output.OutputDataToVTK( model, "FRAC_VOLUMES", "curl", "maximum curl", 1, true );

    // relative error e/(p_max − p_min) is not in the variable file: create it here
    model.CreateProperty( "relative discretization error", "EDR", "X", SCALAR, ELEMENT, 1, 0., 1.0e+10 );

    discretizationError3D( model, "fluid pressure gradient2", "discretization error",
                           "discretization error magnitude", "relative discretization error" );

    printRangeOfVariable( model, "discretization error magnitude" );
    printRangeOfVariable( model, "relative discretization error" );
    vtk_output.OutputDataToVTK( model, "discretization-error", "discretization error", 1, true );
    vtk_output.OutputDataToVTK( model, "FRAC_VOLUMES", "discretization-error", "discretization error", 1, true );
    vtk_output.OutputDataToVTK( model, "discretization-error-magnitude", "discretization error magnitude", 1, true );
    vtk_output.OutputDataToVTK( model, "FRAC_VOLUMES", "discretization-error-magnitude", "discretization error magnitude", 1, true );

    // all error-metric related results in one VTU file: in ParaView, apply 'Tensor Glyph' to
    // "discretization error" (ellipsoids: axes along the eigenvectors of H, length ∝ eᵢ) and
    // colour by "discretization error magnitude" or "relative discretization error"
    VTU_Interface<3U>  vtu_output( model );
    const list<string> error_metric_props{ "fluid pressure", "velocity", "maximum curl",
                                           "discretization error", "discretization error magnitude",
                                           "relative discretization error" };
    vtu_output.OutputDataToVTU( model_name + "_error_metric", error_metric_props, string("Model"), static_cast<long>(1) );

    filesystem::current_path("../../example_inputs/");

} // Run()



/// computes eigenvalues of a nodal tensor variable and puts the largest absolute eigenvalue max|λᵢ| in the scalar output variable
void ErrorMetric_Example::assignLargestEigenValueOfTo( Model<3U>& sg, const char* of_var, const char* to_var )
 {
    csmp::Index  hes_key = sg.Database().StorageKey(of_var);
    assert( hes_key.type  == TENSOR );
    assert( hes_key.place == NODE );
    csmp::Index  eig_key = sg.Database().StorageKey(to_var);
    assert( eig_key.type  == SCALAR );
    assert( eig_key.place == NODE );
    TensorVariable<3U>   ts, evecs;
    VectorVariable<3U>   evals;
    Region<3>&  sgref(sg.Region("Model"));

    for ( vector<Node<3U>*>::const_iterator
          nit=sgref.NodesBegin(); nit!=sgref.NodesEnd(); nit++ ) {
         (*nit)->Read( hes_key, ts );

         // computing eigenvalues and vectors, no normalization is applied
         ts.EigenValues( evals );

         // finding the largest eigenvalue be it negative or positive
         ScalarVariable  emax(PLAIN, fabs(evals[0]));
         emax() = std::max( emax(), fabs(evals[1]) );
         emax() = std::max( emax(), fabs(evals[2]) );

         // storing the result
         (*nit)->Store( eig_key, emax );
      }

 } // end assignLargestEigenValueOfTo


/**
   Element-wise estimate of the linear interpolation error from the Hessian H of the pressure.

   For each element the Hessian is symmetrised, H_s = ½(H + Hᵀ), and decomposed into eigenvalues λᵢ
   and unit eigenvectors vᵢ. With dᵢ the element length in direction vᵢ, the interpolation
   error in that direction is estimated as (1D bound |p − Πp| ≤ h²/8 · max|p''|)

        eᵢ = dᵢ² · |λᵢ| / 8      (Pa)

   Stored results:
   - error_var   (tensor):  M = Σ eᵢ vᵢvᵢᵀ, positive semi-definite error metric (ellipsoid glyphs)
   - sc_err_var  (scalar):  e = maxᵢ eᵢ, the largest directional interpolation error (Pa, ≥ 0)
   - rel_err_var (scalar):  e / (p_max − p_min), relative to the pressure range of the model
*/
void ErrorMetric_Example::discretizationError3D( Model<3U>& sg, const char* hessian_var, const char* error_var,
                                                 const char* sc_err_var, const char* rel_err_var )
 {
    csmp::Index  hes_key = sg.Database().StorageKey(hessian_var);
    assert( hes_key.type  == TENSOR );
    assert( hes_key.place == ELEMENT );
    csmp::Index  err_key = sg.Database().StorageKey(error_var);
    assert( err_key.type  == TENSOR );
    assert( err_key.place == ELEMENT );
    csmp::Index  srr_key = sg.Database().StorageKey(sc_err_var);
    assert( srr_key.type  == SCALAR );
    assert( srr_key.place == ELEMENT );
    csmp::Index  rel_key = sg.Database().StorageKey(rel_err_var);
    assert( rel_key.type  == SCALAR );
    assert( rel_key.place == ELEMENT );

    // pressure range for the relative error
    double  p_min{0.}, p_max{0.};
    sg.MinMaxOf( "fluid pressure", p_min, p_max );
    const double p_range = ( p_max > p_min ) ? p_max - p_min : 1.;

    TensorVariable<3U>   ts, hs, evecs, metric;
    VectorVariable<3U>   vc, evals;
    ScalarVariable       emag( PLAIN, 0. ), erel( PLAIN, 0. );
    Region<3>&  sgref(sg.Region("Model"));

    for ( auto eit=sgref.CellsBegin(); eit!=sgref.CellsEnd(); eit++ )
      {
         (*eit)->Read( hes_key, ts );

         // symmetrised Hessian H_s = ½(H + Hᵀ) (the recovered Hessian is not exactly symmetric)
         hs = ts;
         for ( auto i=0U; i<3U; i++ )
           for ( auto j=0U; j<3U; j++ )
             hs(i,j) = 0.5 * ( ts(i,j) + ts(j,i) );

         double e[3]{ 0., 0., 0. };
         // eigenvalues λᵢ and unit eigenvectors vᵢ (returned row by row); false if H_s = 0
         if ( hs.Eigen( evals, evecs, true ) )
           for ( auto i=0U; i<3U; i++ ) {
                vc(0) = evecs(i,0); vc(1) = evecs(i,1); vc(2) = evecs(i,2);
                const double d = (*eit)->LengthInDirection( vc );   // element length along vᵢ
                e[i] = d * d * fabs( evals(i) ) / 8.;               // eᵢ = dᵢ²|λᵢ|/8
             }

         // error metric tensor M = Σ eᵢ vᵢvᵢᵀ (positive semi-definite)
         metric = ts;
         for ( auto j=0U; j<3U; j++ )
           for ( auto k=0U; k<3U; k++ )
             metric(j,k) = e[0]*evecs(0,j)*evecs(0,k) + e[1]*evecs(1,j)*evecs(1,k) + e[2]*evecs(2,j)*evecs(2,k);

         // largest directional interpolation error and its value relative to the pressure range
         emag() = std::max( e[0], std::max( e[1], e[2] ) );
         erel() = emag() / p_range;

         // storing the results
         (*eit)->Store( err_key, metric ); // error metric tensor (visualisation)
         (*eit)->Store( srr_key, emag );   // error magnitude (Pa)
         (*eit)->Store( rel_key, erel );   // relative error
      }

 } // end discretizationError3D

} // csmp
