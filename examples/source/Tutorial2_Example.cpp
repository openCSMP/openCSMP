// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "Tutorial2_Example.h"

// the CSMP model
#include "Model.h"

// the FE algorithm
#include "PDE_Integrator.h"

// PDE operators building the FE algorithm
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "VelocityAndVolumeFlux.h"

// FV algorithms
#include "ExplicitNodeCenteredFiniteVolumeTransport.h"
#include "NodeCenteredFiniteVolumeTransport.h"

// output interfaces
#include "VTK_Interface.h"
#include "MatlabInterface.h"

// utility functions
#include "CSMP_highLevelUtilities.h"
#include "ConstantFactor.h"
#include "Standard_IO_Handler.h"

// FE grid generation
#include "Quadrilaterator.h"

using namespace std;

namespace csmp {

void Tutorial2_Example::Specifications()
{
  SetTitle( "Tutorial 2: classic Advection - Diffusion Equation (ADE) solver" );
  SetDifficulty( 3 );
  SetCategory( "Tutorials (composite functionality)" );
  AddAuthor( "Sebastian Geiger" );
  AddDescription( "A steady state pressure equation, ∇·(K ∇p) + S = 0 with K = k/μ, is solved with" );
  AddDescription( "an FE discretisation and the velocity field is computed afterwards. This velocity field is" );
  AddDescription( "then used to compute the advection of a non-reacting chemical species, φ ∂c/∂t + ∇·(c v) = Q_c, with the" );
  AddDescription( "node-centred FV method (explicit or implicit; diffusion is not included, see exercise 3)." );
  AddDescription( "The quadrilateral FE mesh is read from the CSMP native model 'tutorial2_input'. Output is written to VTK and Matlab files." );
  AddRequirement( "CSMP native model tutorial2_input (10 m × 10 m), variable file tutorial2_variables.txt");
}


/** **********************************************************************************************

ADE solver that first solves the steady state pressure equation

      ∇·(K ∇p) + S = 0,     K = k/μ,  μ = 10⁻³ Pa·s

using an FE discretisation and computes the Darcy velocity field v = −K ∇p afterwards. This velocity
field is then used to compute the advection of a non-reacting chemical species

      φ ∂c/∂t + ∇·(c v) = Q_c

with the node-centred FV method (explicit, first- or second-order in space, or implicit; the user is asked).
Only advection is computed: the 'diffusivity' (10⁻⁶ m²/s) is assigned but not used by the transport
algorithm (exercise 3 asks to add diffusion). The quadrilateral FE mesh (10 m × 10 m) is read from the
CSMP native model 'tutorial2_input' (default; the Quadrilaterator-based mesh generation is kept commented out).
Boundary conditions: p = 3·10⁷ Pa and c = 10 kg/m³ on LEFT, p = 10⁷ Pa and c = 1 kg/m³ on RIGHT; initial c = 1 kg/m³.
Δt = 2 h for 240 h. Output is written to VTK and Matlab files (concentration<h>, every 12 h, <h> = time in hours;
fluid_pressure0, velocity0, volume_flux0).

Tasks and exercises:

1. Change the permeability and/or porosity of the central Region and observe how solute
   transport behaviour varies.
   
2. Compare different time-stepping schemes

3. Use tutorial 1 as a template and generate a transient FE algorithm that solves the
   diffusion of the solute.
   
4. Generate a simple mesh that is only 1 FE high, use a uniform permeability and apply
   boundary conditions such that you can compare numerical results for advection and diffusion
   with an analytical solution. Vary the Péclet number (ratio of advection over
   diffusion) and investigate different time-stepping and spatial approximation schemes.

TODO: SKM implicit version produces artifacts at edges; fix needed
TODO: SKM remove right-hand side fixed concentration boundary condition

**********************************************************************************************/
void Tutorial2_Example::Run()
{
    /*
    // -----------------------------------------------------------------------
    // 1.0 Generate a simple quadrilateral FE mesh from color-coded input file
    // -----------------------------------------------------------------------
    Quadrilaterator    quadrilaterator; // simple FE mesher
    VSet<2U>           mesh_container;  // container to store the input mesh
    string             file_name;
    double           x, y;
    cout << "\nmain: Enter the pixel-based input geometry for the quadrilaterator: " << endl;
    cin >> file_name;
    cout << "\nmain: The x- and y-dimensions of your model (in m): " << endl;
    cin >> x;
    cin >> y;

    // check that model dimensions are ok
    if ( x <= 0.0 or y <= 0.0 ) {
        cerr << "\nmain: Non-physical model dimensions in x- and/or y-direction, terminating... " << endl;
        return;
      }

    // read in file and generate mesh
    quadrilaterator.QuadrilateralsFromRegularGrid( mesh_container, file_name.c_str(), x, y );

    // --------------------------------------------
    // 2.0 Create Model with isoparametric FEs
    // --------------------------------------------
    Model<2U> model( mesh_container, "tutorial2_variables.txt" ); // Quadrilaterator makes isoparametric FEs
    */


    // ------------------------------------------------------------
    // 1.0 Load CSMP native format model
    // ------------------------------------------------------------
    string model_name;
    cout<< "\nPlease enter the name of input model, or press ENTER to use the default model 'tutorial2_input':"<<endl;
    cin.ignore();
    getline(cin, model_name);
    if (model_name.length() == 0) model_name = "tutorial2_input";

    //find the name of current example source file
    string file_name = GetExampleFileName(__FILE__);
    string variable_file = "tutorial2_variables.txt";
    //create of directory with current example name, go into this directory, and copy input files into it.
    CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file);
    //reads model from CSMP's native binary files, but creating (additional) storage based on supplied variable file
    Model<2U>  model(model_name, variable_file);

    // give the model dimensions
    printModelDimensions( model, true );

    // --------------------------------------------
    // 3.0 Applying boundary and initial conditions
    // --------------------------------------------
    // assigning material properties
    model.InputPropertyValue( "porosity",         makeScalar(PLAIN,0.1) );     // always as a fraction
    model.InputPropertyValue( "diffusivity",      makeScalar(PLAIN,1.0e-06) ); // solute diffusivity (units m2 s-1)


    // assigning initial conditions
    model.InputPropertyValue( "fluid pressure",        makeScalar(PLAIN,1.0e+07) );  // always in Pascal
    model.InputPropertyValue( "fluid volume source",   makeScalar(PLAIN,0.0) );      // no sources/sinks (units m3 m-2 s-1)
    model.InputPropertyValue( "concentration",         makeScalar(PLAIN,1.0) );      // initially one (units kg m-3)
    model.InputPropertyValue( "concentration source",  makeScalar(PLAIN,0.0) );      // no sources/sinks for solute (units kg m-3 s-1)


    // assigning boundary conditions such that flow is from LEFT to RIGHT and solute
    // transport occurs in the same direction
    model.InputBoundaryValue( LEFT,  "fluid pressure", makeScalar(DIRICH,3.0e+07) );
    model.InputBoundaryValue( RIGHT, "fluid pressure", makeScalar(DIRICH,1.0e+07) );
    model.InputBoundaryValue( LEFT,  "concentration",  makeScalar(DIRICH,10.0) );
    model.InputBoundaryValue( RIGHT, "concentration",  makeScalar(DIRICH,1.0) );

    // ------------------------------------------------------------------------------------
    // 4.0 Form a new model sub-region based on the permeability of the input mesh, change
    //     some values within this region
    // ------------------------------------------------------------------------------------
    string region_name("CENTRAL_REGION");
    cout << "\nmain: Forming the Region '" << region_name << "': " << endl;

    // all elements in permeability range 10⁻²¹ to 10⁻¹⁹ m² (Color value 0 and 236 to 255) are collected in the Region CENTRAL_REGION
    // NB: Other color values of 128 correspond to a permeability of 10⁻¹⁵ m²
    model.FormRegionFrom( region_name.c_str(), "permeability", 1.0e-21, 1.0e-19 );

    // Change the porosity to 0.3 and the permeability to 10⁻¹³ m² everywhere in the Region
    model.Region(region_name.c_str()).InputPropertyValue( "porosity", makeScalar(PLAIN,0.3) );
    model.Region(region_name.c_str()).InputPropertyValue( "permeability", makeScalar(PLAIN,1.0e-13) );

    // -----------------------------------------------------------------------------------------
    // 5.0 Interrelation to compute hydraulic conductivity K = k/μ from permeability and fixed viscosity
    // -----------------------------------------------------------------------------------------
    ConstantFactor<2U,divides>  conductivity( model.Database(), "conductivity", "permeability", 0.001 ); // viscosity 1 cp = 0.001 Pa s

    // calculate values
    model.Apply( conductivity );

    // output the range of the result variable
    printRangeOfVariable( model, "conductivity" );

    // ------------------------------------------------------------------------------------------
    // 6.0 Setting up an FE algorithm to solve the steady-state equation 0 = ∇·(K ∇p) + S
    //     p = fluid pressure
    //     K = k/μ = hydraulic conductivity (from above)
    //     S = volumetric source term
    //
    //     We solve the discretised (steady-state) equation as
    //
    //     [K]{p} = {S}
    //
    // ------------------------------------------------------------------------------------------

    // create the CSMP FE Algorithm with SAMG solver
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Solver  samg_solver;
    PDE_Integrator<2U,Element>  fluid_pressure(samg_solver);
#else
    CSMP_DEFAULT_LINEAR_SOLVER  linear_solver;
    PDE_Integrator<2U,Element>  fluid_pressure(linear_solver);
#endif

    // LHS stiffness matrix                                            operand         basis function    test function
    NumIntegral_dNT_lhsop_dN_dV<2U>  stiffness_matrix( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );

    // RHS mass matrix for integrating source term
    NumIntegral_NT_rhsop_N_dV<2U> source_term( model.Database(), "fluid volume source", "fluid pressure" );

    // use lumped formulation for all mass matrices (i.e., diagonalise matrices)
    source_term.LumpedFormulation(true);

    // define a post-processing step that computes the velocity in each finite element by solving Darcy's law
    VelocityAndVolumeFlux<2U>     velo( model, "conductivity", "porosity", "fluid pressure", true );

    // now add each FE operation (i.e., PDE Operator) to the FE algorithm
    fluid_pressure.Add( &stiffness_matrix );
    fluid_pressure.Add( &source_term );
    fluid_pressure.AddPostProcess( &velo );

    // compute fluid pressure field
    model.Apply( fluid_pressure );

    // reset algorithm and return memory because it is no longer needed (important for large models)
    fluid_pressure.Reset();

    // show results
    printRangeOfVariable( model, "fluid pressure" );
    printRangeOfVariable( model, "velocity" );

    // -----------------------------
    // 7.0 Output initial conditions
    // -----------------------------
    // output to vtk and matlab
    VTK_Interface<2U>     vtk_output;
    MatlabInterface       matlab;


    // to VTK files
    vtk_output.OutputDataToVTK( model, "concentration",  "concentration",  0 );
    vtk_output.OutputDataToVTK( model, "fluid_pressure", "fluid pressure", 0 );
    vtk_output.OutputDataToVTK( model, "velocity",       "velocity",       0 );
    vtk_output.OutputDataToVTK( model, "volume_flux",    "volume flux",    0 );
    // to Matlab files
    matlab.Write2DMatlabFile(  model, "fluid_pressure", "fluid pressure",    0 );
    matlab.Write2DMatlabFile(  model, "concentration",  "concentration",     0 );
    matlab.Write2DMatlabFile(  model, "volume_flux",    "nodal volume flux", 0 );


    // -------------------------------------------------------------
    // 8.0 Construct the finite volume grid and transport algorithms
    // -------------------------------------------------------------
    Standard_IO_Handler  stdio;
    double cfl_multiplier(0.5); // for explicit transport, CFL should be mulitplied by 0.5

    model.InstantiateFiniteVolumes();
    // query user if implicit or explicit FV scheme should be used
    cerr << "\nHit enter to continue..." << endl;
    bool  implicit = stdio.YesNo("Do you want to solve the advection equation implicitly (n=explicitly)");

    // NULL pointer to FV transport algorithm
    NodeCenteredFiniteVolumeTransport<2U>*  transport(NULL);

    if ( implicit ) {
        // implicit finite volume scheme
        transport = new NodeCenteredFiniteVolumeTransport<2U>( "Model",                         // default region is named 'Model'
                                                               model,
                                                               "porosity",                      // porosity multiplier
                                                               "concentration",                 // advected variable
                                                               "velocity",                      // advecting variable
                                                               "concentration source",          // source terms
                                                               false,                           // second-order accuracy (false: first order)
                                                               false );                         // higher-order temporal approximation should not be used

        cfl_multiplier = 10000.0; // overstep the CFL critertion by a factor 10000 in implict method
      }
    else {
        // query user if higher order FV scheme with slope reconstruction should be used
        bool second_order = stdio.YesNo("Do you want to use a second order accurate FV advection algorithm in space (n=first order accuracy)");

        // explicit finite volume scheme
        transport = new ExplicitNodeCenteredFiniteVolumeTransport<2U,ExplicitStencilProcessor>
                                                                  ( "Model",                          // default region is named 'Model'
                                                                     model,
                                                                     "porosity",                      // porosity multiplier
                                                                     "concentration",                 // advected variable
                                                                     "velocity",                      // advecting variable
                                                                     "concentration source",          // source terms
                                                                     second_order );                  // second-order accuracy
      }

    // -----------------------
    // 9.0 Time Loop Variables
    // -----------------------
    // define some constant variables
    const double    hour(3600.0);
    const double    max_time (240.0*hour);    // run for 10 days
    double          time_increment(2.0*hour); // timestep 2 hours
    const long      save_frequency(6);        // write results to file every 12 hours
    size_t	        save_counter(1);


    // -----------------------
    // 10.0 Transient loop
    // -----------------------
    // define the variables used throughout the simulation
    double  model_time(0.);                                 // global time for simulated runtime

    while ( model_time < max_time )
      {

         // compute advection of solute
         // first boolean: check and correct for divergence of flow field
         // second boolean: update velocity field (set to true if it changes in time)
         transport->AdvectVariable( time_increment, cfl_multiplier, true, false );

         // increment time
         model_time += time_increment;

         // output variables (file index = time in hours)
         if ( save_counter == save_frequency ) {
              auto time = static_cast<unsigned long>(model_time/hour);
              // to VTK files
              vtk_output.OutputDataToVTK( model, "concentration", "concentration", time );
              // to Matlab files
              matlab.Write2DMatlabFile(  model, "concentration", "concentration", time );
              save_counter = 0;
          }
         save_counter++;

         // runtime info
         cout <<"\n\nmain: RUNTIME (HRS): "<< model_time/hour << endl << endl;

      }

    // final output
    // to VTK files
    auto time = static_cast<unsigned long>(model_time/hour);
    vtk_output.OutputDataToVTK( model, "concentration", "concentration", time );
    // to Matlab files
    matlab.Write2DMatlabFile(  model, "concentration", "concentration", time );

    // terminate
    delete transport;
    cout <<"\nmain: That's it..."<< endl;

    filesystem::current_path("../../example_inputs/");

} // Run()

} // csmp
