// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "LinearElasticity_Example.h"

#include "Region.h"
#include "Model.h"
#include "PDE_Integrator.h"
#include "meshManagementUtilities.h"
#include "CSMP_definitions.h"

// File I/O and Initialization
#include "TRIANGLE_Interface.h"
#include "VTK_Interface.h"
#include "VTU_Interface.h"
#include "FiniteElementManager.h"
#include "InputDataManager.h"
#include "Standard_IO_Handler.h"
#include "VSet.h"
#include "VSetConverter.h"
#include "PropertyHandle.h"

// Interrelations
#include "ExtractVectorVariableComponent.h"
#include "ExtractTensorVariableComponent.h"
#include "ConstantFactor.h"

#include "PDE_Integrator.h"
#include "EigenSolver.h"

// PDE Operators
#include "NumIntegral_BT_D_B_dV.h"
#include "NumIntegral_PT_op_dV.h"
#include "NumIntegral_PT_op_dS.h"
#include "NumIntegral_BT_D_op_dV.h"
#include "NumIntegral_BT_op_dV.h"
#include "PT_op.h"
#include "StressesAndStrains2.h"

#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_NT_op_dNi_dV.h"
#include "VelocityAndVolumeFlux.h"

// comment-in this preprocessor directive if you want to run directly with the Triangle mesher input file deck
// (linear triangles are then converted to quadratic triangles)
// #define RUN_DIRECTLY_WITH_TRIANGLE_INPUT_FILE

using namespace std;

namespace csmp {

void LinearElasticity_Example::Specifications()
{
  SetTitle( "Linear Elasticity" );
  SetDifficulty( 3 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "SKM" );
  AddDescription( "Linear elasticity with fractures and regional computations (2D, quadratic triangles, plane strain" );
  AddDescription( "or plane stress): ∇·(σ' − α p I) + ρg = 0, σ' = D : ε(u), α = 1; optional steady pore pressure" );
  AddDescription( "−∇·((k/μ)∇p) = Q_v; interactive y/n choices: restrict to region 'rock', plane stress, boundary stresses," );
  AddDescription( "body forces, pore pressure, volume strains" );
  AddDescription( "NOTE: in blunt30deg.1-configuration.txt the only boundary stress (RIGHT Neumann stress) is commented out," );
  AddDescription( "so the 'boundary stresses' option currently applies no load; 'dilatation' is 0, so 'volume strains' has no effect" );
  AddDescription( "source in: LinearElasticity_Example.cpp" );
  AddRequirement( "CSMP native format model 'blunt30deg.1' (prompted, default) in csmp_native_format_models" );
  AddRequirement( "  (generated from the Triangle files input_meshes/blunt30deg.1.* by 'Build CSMP native format models using various interfaces')" );
  AddRequirement( "blunt30deg.1-configuration.txt and LinearElasticity_Example-variables.txt in variables_and_configuration_files" );
}



/** *****************************************************************************************

   Linear elasticity with option of restriction to region 'rock'
   and (optionally) taking into account the effect of pore fluid pressure assuming a
   Biot coefficient α = 1:

        ∇·(σ' − α p I) + f = 0 ,   σ' = D : ε(u) ,   ε = ½(∇u + ∇uᵀ)

   D is built from Young's modulus E and Poisson's ratio ν (plane strain, or plane stress
   on request); f = "gravity force" (ρg, body forces option) plus the "Neumann stress"
   boundary tractions (boundary stresses option) and the optional volume strain term
   ("dilatation"). The pore pressure is obtained first from the steady-state equation
        −∇·( (k/μ) ∇p ) = Q_v ,   μ = 1.0×10⁻³ Pa·s
   over the whole model (Dirichlet p on TOP and BOTTOM).

   use 'blunt30deg.1'  an inclined blunt-tip fracture for example calculation

   for this model you have the option to include or exclude the fracture interior from the calculation.
   If you would like to specify fluid pressure in the fracture (as computed from the
   boundary conditions) you need to include it in the computations.

   Note: with the current blunt30deg.1-configuration.txt the RIGHT boundary Neumann stress line is
   commented out, so 'boundary stresses' applies zero traction, and TOP and BOTTOM both have
   p = 9.6×10⁷ Pa, so the computed pore pressure is uniform.

   Output: permeability0.vtk, fluid-pressure0/1.vtk (pore pressure option), [rock_]displacement0.vtk and
   <model>_QFEM_results[_rock]_(REGION).vtu on the deformed mesh with fluid pressure, displacement, strain,
   stress, mean stress, stress-y, stress-xy, sigma1, sigma2 and dilatation.

   @attention 2-dimensional example but with DIM=3 code also works for a 3-dimensional model (use StressesAndStrains.h)

   *****************************************************************************************

*/
void LinearElasticity_Example::Run()
{
#ifdef RUN_DIRECTLY_WITH_TRIANGLE_INPUT_FILE
    // ---------------------------------------------------------------------------------------
    // 0. Import model from Shewchuk's Triangle mesher
    // ---------------------------------------------------------------------------------------
    TRIANGLE_Interface  mesh_interface;
    VSet<2U>            mesh_container;
    string              file_name;
    cout <<"\nmain: Enter name of 'Triangle' input file set: ";
    cin >> file_name;
    const bool isoparametric{true};
    mesh_interface.ReadTriangle2DMesh( file_name.c_str(), mesh_container, isoparametric );
    VSetConverter<2U>  converter;
    converter.ConvertLinearToQuadraticTriangles( mesh_container );

    // 'LinearElasticity_Example-variables.txt' is the text file that defines the variables used in this example
    Model<2U>  model( mesh_container, "LinearElasticity_Example-variables.txt" );
    string     config_file{ file_name };
    // give this model a name as none is supplied to the constructor
    model.Name( file_name.c_str() );
    mesh_container.Erase();
    PrintModelProperties( model );
#else
    // ---------------------------------------------------------------------------------------
    // 1. Load CSMP native format model
    // ---------------------------------------------------------------------------------------
    string model_name;
    cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'blunt30deg.1':"<<endl;
    cin.ignore();
    getline(cin, model_name);
    if (model_name.length() == 0) model_name = "blunt30deg.1";

    //find the name of current example source file
    string file_name = GetExampleFileName(__FILE__);
    string variable_file = "LinearElasticity_Example-variables.txt";
    string config_file = model_name;
    //create of directory with current example name, go into this directory, and copy input files into it.
    CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file, config_file);
    //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
    Model<2U>  model(model_name, variable_file);
#endif
    model.EstablishBoxBoundariesFromOrientation();
    model.RegionsOut();
    model.BoundariesOut();
    printModelDimensions( model, true );

    // assigns the element area to a distributed variable called 'area'
    model.AssignCellCharacteristicsTo( "area", "area" );


  // ---------------------------------------------------------------------------------------
  // 2. Making group of entire model to monitor volume change
  // ---------------------------------------------------------------------------------------
    Region<2U>& model_domain(model.Region("Model"));
    double  volume = model_domain.Volume();
    cout <<"\nmain: The model has a volume (2D: area) of: "<< volume <<" m²."<< endl;

  // ---------------------------------------------------------------------------------------
  // 3. Material properties, groups etc. & initial & essential conditions
  // ---------------------------------------------------------------------------------------
    Standard_IO_Handler  stdio;
    bool  restricted_to_rock     = stdio.RecordLogicalChoice("Would you like to restrict computation to region 'rock'");
    bool  with_plane_stress      = stdio.RecordLogicalChoice("Would you like to model 'plane stress'");
    bool  with_boundary_stresses = stdio.RecordLogicalChoice("Would you like to model 'boundary stresses'");
    bool  with_body_forces       = stdio.RecordLogicalChoice("Would you like to model 'body forces'");
    bool  with_pore_pressure     = stdio.RecordLogicalChoice("Would you like to model 'pore pressure'");
    bool  with_volume_strains(false);
    if ( with_pore_pressure ) with_volume_strains =  stdio.RecordLogicalChoice("Would you like to model 'volume strains'");

    InputDataManager<2U>  model_configuration;
    model_configuration.ConfigureFromFile( model, config_file.c_str() );

    // writing user-choices to file
    stdio.Out();
    VTK_Interface<2U>  vtk_output;

    vtk_output.OutputDataToVTK( model, "permeability", "permeability", 0 );



  // ---------------------------------------------------------------------------------------
  // 4. Computing fluid pressure: −∇·((k/μ)∇p) = Q_v, with "conductivity" = k/μ
  // ---------------------------------------------------------------------------------------
  if ( with_pore_pressure ) {
      // interrelation demontrating the use of STL unary functions
      const double fluid_viscosity(1.0e-03);
      ConstantFactor<2U,divides>  conductivity( model.Database(),
                                               "conductivity", "permeability",
                                                fluid_viscosity );
      model.Apply( conductivity );
      // input variable values
      printRangeOfVariable( model, "conductivity" );
      vtk_output.OutputDataToVTK( model, "fluid-pressure", "fluid pressure", 0 );
      // fluid pressure computation
      PorePressure( model );
      vtk_output.OutputDataToVTK( model, "fluid-pressure", "fluid pressure", 1 );
    }

  // ---------------------------------------------------------------------------------------
  // 5. Defining and computing linear elastic response: ∇·(σ' − p I) + f = 0
  // ---------------------------------------------------------------------------------------
    // CSMP_DEFAULT_LINEAR_SOLVER  solver;// use for larger problems
    EigenSolver solver;
    PDE_Integrator<2U,Element>  deformation( solver );

    PT_op<2U>                  bforces( model.Database(), "force", "displacement" );
    NumIntegral_BT_D_B_dV<2U>  stiffness( model.Database(), "Young's modulus", "Poisson's ratio", "displacement", "displacement");
    if ( with_plane_stress )   stiffness.PlaneStress();
    NumIntegral_PT_op_dS<2U>   bstresses( model.Database(), "Neumann stress", "displacement" );
    NumIntegral_PT_op_dV<2U>   bodyforce( model.Database(), "gravity force", "displacement");
    NumIntegral_BT_D_op_dV<2U> volstrain( model.Database(), "dilatation", "Young's modulus", "Poisson's ratio", "displacement");
    NumIntegral_BT_op_dV<2U>   porepressure( model.Database(), "fluid pressure", "displacement");

    deformation.Add( &stiffness );
    deformation.Add( &bforces );  // force vector must always be there so that Dirichlet conditions are accumulated
    if ( with_body_forces )    deformation.Add( &bodyforce );
    if ( with_volume_strains ) deformation.Add( &volstrain );
    if ( with_pore_pressure )  deformation.Add( &porepressure );
    if ( with_boundary_stresses ) deformation.AddBoundaryIntegral( &bstresses );

    const bool plane_strain(true);
    const bool Eigen_vectors(true);
    StressesAndStrains<2U>  postpro( model, "Young's modulus", "Poisson's ratio", "displacement",
                                     plane_strain, Eigen_vectors );

    if ( with_plane_stress ) postpro.PlaneStress();
     deformation.AddPostProcess( &postpro );

    if ( !restricted_to_rock ) {
        // printing the variable values that enter the equations for the whole model domain
        printRangeOfVariable( model, "Young's modulus" );
        printRangeOfVariable( model, "Poisson's ratio" );
        if ( with_body_forces ) printRangeOfVariable( model, "gravity force" );
        if ( with_volume_strains ) printRangeOfVariable( model, "dilatation" );
        printRangeOfVariable( model, "displacement" );
        vtk_output.OutputDataToVTK( model, "displacement", "displacement", 0, true );
        if ( with_pore_pressure ) printRangeOfVariable( model, "fluid pressure" );
        // solving the mechanics problem on whole model
        deformation.IntegrateOver( model, model_domain ); // the model is needed for the boundary integrals (boundary stresses)
      }
    // note! - the model must be supplied here so that the algorithm can search for boundaries that touch the computational domain
    else {
        // printing the variable values that enter the equations for the whole model domain
        printRangeOfVariable( model, "rock", "Young's modulus" );
        printRangeOfVariable( model, "rock", "Poisson's ratio" );
        if ( with_body_forces ) printRangeOfVariable( model, "rock", "gravity force" );
        if ( with_volume_strains ) printRangeOfVariable( model, "rock", "dilatation" );
        printRangeOfVariable( model, "rock", "displacement" );
        vtk_output.OutputDataToVTK( model, "rock", "displacement", "displacement", 0, true );
        if ( with_pore_pressure ) printRangeOfVariable( model, "rock", "fluid pressure" );
        // solving the mechanics problem only for the region 'rock'
        deformation.IntegrateOver( model, model.Region("rock") );
      }


  // ---------------------------------------------------------------------------------------
  // 6. Extracting the vertical stress component
  // ---------------------------------------------------------------------------------------
    ExtractTensorVariableComponent<2U>  ystress(   model.Database(), "stress", "stress-y",  1,1 );
    ExtractTensorVariableComponent<2U>  stress_xy( model.Database(), "stress", "stress-xy", 0,1 );
    if ( restricted_to_rock ) {
         model.Region("rock").Apply( ystress );
         model.Region("rock").Apply( stress_xy );
      }
    else {
         model.Apply( ystress );
         model.Apply( stress_xy );
      }


  // ---------------------------------------------------------------------------------------
  // 7. applying DISPLACEMENT TO MESH
  // ---------------------------------------------------------------------------------------
    model.MoveNodeCoordinatesBy("displacement");

  // ---------------------------------------------------------------------------------------
  // 8. output of deformed mesh etc.
  // ---------------------------------------------------------------------------------------
    VTU_Interface<2> vtu_output( model );
    //                              scalar           vector         tensor   tensor   scalar        scalar     scalar      vector   vector   scalar
    list<string> result_properties{"fluid pressure","displacement","strain","stress","mean stress","stress-y","stress-xy","sigma1","sigma2","dilatation"};

    // output of the region 'rock' only
    if ( restricted_to_rock ) {
         vtu_output.OutputDataToVTU( (string(model.Name()) + "_QFEM_results").c_str(), result_properties, model.Region( "rock" ), 0 );
      }
    // output of the entire model
    else vtu_output.OutputDataToVTU( (string(model.Name()) + "_QFEM_results").c_str(), result_properties, model.Region( "Model" ), 0 );

    cout <<"\nmain: That's it..."<< endl;

#ifndef RUN_DIRECTLY_WITH_TRIANGLE_INPUT_FILE
    filesystem::current_path("../../example_inputs/");
#endif
} // end Run





/**
   For the pressure applied at the model TOP and BOTTOM boundary, this
   method computes the steady-state pore pressure −∇·((k/μ)∇p) = Q_v over region 'Model'
   (also when the mechanics is restricted to 'rock').
   Subsequently, the Darcy velocity q = −(k/μ)∇p is computed in a post-processing step.
*/
void LinearElasticity_Example::PorePressure( Model<2U>& model )
 {
   // ESTABLISHING OUTPUTSTREAM FROM BASECLASS
   //ostream &cout = *GetStream();
   
   EigenSolver                     solver;
   PDE_Integrator<2U,Element>      pore_pressure(solver);
   NumIntegral_dNT_lhsop_dN_dV<2U> conductance( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
   NumIntegral_NT_rhsop_N_dV<2U>   source( model.Database(), "fluid volume source", "fluid pressure" );
   VelocityAndVolumeFlux<2U>       postpro( model, "conductivity", "porosity", "fluid pressure" );
   pore_pressure.Add( &conductance );
   pore_pressure.Add( &source );
   pore_pressure.AddPostProcess( &postpro );
   
   pore_pressure.IntegrateOver( model.Region("Model") );

   double  fmin, fmax;
   model.MinMaxOf( "velocity", fmin, fmax );
   cout <<"\nPorePressure: computed 'Darcy velocity' range (min/max, m s-1): "<< fmin <<", "<< fmax << endl;
   model.MinMaxOf( "fluid pressure", fmin, fmax );
   cout <<"\nPorePressure: computed 'fluid pressure' range (min/max, Pa): "<< fmin <<", "<< fmax << endl;

} // end PorePressure




void LinearElasticity_Example::PrintModelProperties( const Model<2U>& model )
 {
    cout << "\n==================================================================================================";
    cout << "\nModel '"<< model.Name() <<"' has been established successfully ";
    if ( model.Mesh().Elements() > 0 ) {
         size_t volume_elmts{0U}, surface_elmts{0U}, line_elmts{0U};
         cout <<"(total cells "<< currentCellTypes( model.Mesh(), ELEMENT, volume_elmts, surface_elmts, line_elmts );
         cout <<", nodes "<< model.Mesh().Nodes() <<")";
         cout <<"\n\t\t\t("<< model.Mesh().Elements() <<" elements: volumes "<< volume_elmts <<", surfaces "<< surface_elmts <<", lines "<< line_elmts <<")";
      }
    if ( model.Mesh().Faces() > 0 ) {
         size_t volume_faces{0U}, surface_faces{0U}, line_faces{0U};
         currentCellTypes( model.Mesh(), FACE, volume_faces, surface_faces, line_faces );
         assert( volume_faces == 0U );
         cout <<"\n\t\t\t("<< model.Mesh().Faces() <<" faces: surfaces "<< surface_faces <<", lines "<< line_faces <<")";
      }
    if ( model.Mesh().Interfaces() > 0 ) {
         size_t volume_ifaces{0U}, surface_ifaces{0U}, line_ifaces{0U};
         currentCellTypes( model.Mesh(), INTER_FACE, volume_ifaces, surface_ifaces, line_ifaces );
         assert( volume_ifaces == 0U );
         cout <<"\n\t\t\t("<< model.Mesh().Interfaces() <<" interfaces: surfaces "<< surface_ifaces <<", lines "<< line_ifaces <<")";
      }
    cout << "\n==================================================================================================";
    cout << endl;
    
} // end PrintModelProperties

} // csmp
