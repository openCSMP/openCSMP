// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "TemperatureDensityPressure_Example.h"

#include "Model.h"
#include "Region.h"
#include "PDE_Integrator.h"
#include "ModelTopology.h"
#include "CSMP_highLevelUtilities.h"
#include "PropertyHandle.h"

#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_op_dNi_dV.h"
#include "LinearSolver.h"

// H2O properties
#include "IAPWS_H2OPropertiesVisitor.h"
#include "CSMP_physical_constants.h"

#include "TextInterface.h"
#include "MapleInterface.h"

#include "LineElementMesher.h"
#include "VSetConverter.h"

#ifdef CSMP_WITH_MESCHACH
#include "Gauss_Solver.h"
#endif

using namespace std;

namespace csmp {

void TemperatureDensityPressure_Example::Specifications()
{
  SetTitle( "1D vertical hydrostatic fluid-pressure profile taking into acount p,T-dependent H2O density" );
  SetDifficulty( 2 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "SKM" );
  AddDescription( "vertical (1D) temperature - fluid density - fluid pressure distribution" );
  AddDescription( "this example also illustrates the output of text files and Maple plots to paste into worksheets" );
  AddDescription( "source in: 'TemperatureDensityPressure_Example.cpp'" );
  AddDescription( "4 km tall column of 4000 linear bar elements: steady-state temperature ∇·(λ∇T) + H = 0 (λ = 2.2 W/(m·K)), then hydrostatic pressure ∇·(K(∇p − ρ_f g)) = 0 with IAPWS ρ_f(p,T), 6 fixed iterations; p = 101325 Pa at the top" );
  AddDescription( "prompts: top and bottom temperature (°C) and heat source (W/m³); acceleration of gravity (m/s²); total dissolved solids (ppm = g/t)" );
  AddDescription( "output: temperature0.txt, fluid-pressure0.txt, fluid-density0.txt and Maple files *_maple_dataset0.mpl" );
  AddRequirement( "variable file (example17.txt); no mesh files (the 1D mesh is built in the code)");

}




/** *****************************************************************************************
 
   Computation of a hydrostatic (pore) pressure profile in a sedimentary basin.

   Illustration of how to use CSMP for one-dimensional models.
   Illustration of how to use the fluid equation of state (EOS) module.
 
    Steps: 
    
    1. First a vertical (1D) temperature profile is computed. This can be done in a single
       step because it is essentially independent on fluid density.
       
    2. Starting from p = 101325 Pa everywhere, water density ρ_f(p,T) is computed
       (IAPWS), and the hydrostatic pressure ∇·(K(∇p − ρ_f g)) = 0 is solved; ρ_f(p,T)
       is then updated using the new pressure estimate. This (Picard) iteration is
       carried out a fixed number of 6 times (no convergence test).

    3. For comparison, an "analytic" profile p = p_top + Σ ρ g Δz (element fluid density incl. dissolved solids, entered g)
       is integrated top-down element by element ("fluid pressure analytic").
        
   @attention Use Maple or Excel to visualize '*.mpl' and '*.txt' output files, respectively.
 
   *****************************************************************************************

*/
void TemperatureDensityPressure_Example::Run()
{
    // ESTABLISHING OUTPUTSTREAM FROM BASECLASS
    //ostream &cout = *GetStream();

  //0. Create of directory with current example name, go into this directory, and copy input files into it.
    //find the name of current example source file
    string file_name = GetExampleFileName(__FILE__);
    string model_name; //empty - no copy required
    string variable_file = "example17.txt";

    CreateWorkingDirectoryAndCopyInputModelFiles(file_name, model_name, variable_file);

  // 1. builds 4km-tall 1D model
    // -------------------------------------------
    VSet<1U>       mesh_container;
    const size_t   N_ELEMENTS(4000);  // 4,000 meter tall model
    LineElementMesher<1U>   mesher;
    mesher.BuildUniformMesh( mesh_container, 4000., N_ELEMENTS );

    // creating a model topological region
    set<string>    fem_types; fem_types.insert("ISOPARAMETRIC_LINEAR_BAR");
    ModelTopology  mesh_topology(true);  // isoparametric

    // creating elements into the positive x direction (meaning upwards, see later)
    vector<size_t>  elms;
    for ( size_t i{0}; i<N_ELEMENTS; ++i ) elms.push_back(i);
    mesh_topology.AddDomain( "ROCK", fem_types, elms );
    elms.erase( elms.begin(), elms.end() );

    // to get isoparametric elements
    VSetConverter().ConvertElementTypesToOnesUsingLocalCoordinateSystem( mesh_container );
    Model<1U>  model( mesh_topology, mesh_container, "example17.txt", true );
    printModelDimensions( model );

    // 2. Input of material properties and initial conditions
    // ------------------------------------------------------
    model.InputPropertyValue( "conductivity",          makeScalar(PLAIN,1.0e-15) );
    model.InputPropertyValue( "fluid pressure",        makeScalar(PLAIN,101325.) ); // 1 bar
    model.InputPropertyValue( "thermal conductivity",  makeScalar(PLAIN,2.2) );

    // reads a number typed in by the user and checks it against the range [min,max]; stops the example with
    // a message if the input is not a number or outside the range
    auto InputInRange = [&]( const string& quantity, double min, double max ) {
        double value{0.};
        if ( !( cin >> value ) )
          throw csmp::Exception( ERROR, "TemperatureDensityPressure_Example::Run",
                                 "the input for the " + quantity + " is not a number." );
        if ( value < min || value > max )
          throw csmp::Exception( ERROR, "TemperatureDensityPressure_Example::Run",
                                 "the " + quantity + " " + to_string(value) + " is outside the permitted range ["
                                 + to_string(min) + ", " + to_string(max) + "]." );
        return value;
    };
    // the same for a variable of the model: the range is the one given in the variables file (example17.txt)
    auto InputVariableInRange = [&]( const char* variable_name ) {
        double min{0.}, max{0.};
        model.Database().RangeOf( variable_name, min, max );
        return InputInRange( string("variable '") + variable_name + "'", min, max );
    };


    // 3. Dirichlet boundary conditions for pressure and temperature
    // -------------------------------------------------------------
    cout <<"\nmain: Enter top and bottom temperature, and radiogenic heat source for the model: ";
    const double T_top       = InputVariableInRange( "temperature" );
    const double T_bottom    = InputVariableInRange( "temperature" );
    const double heat_source = InputVariableInRange( "energy source" );

    model.InputBoundaryValue( CNR1, "temperature", makeScalar(DIRICH,T_bottom) );
    model.InputBoundaryValue( CNR2, "temperature", makeScalar(DIRICH,T_top) );
    model.InputPropertyValue( "energy source", makeScalar(PLAIN,heat_source) );


    // 4. compute vertical temperature profile
    // -------------------------------------------------------------
    // the 1D systems of this example are small: they are solved directly (sparse LU decomposition)
    EigenSolver solver;
    PDE_Integrator<1U,Element>  temperature( solver );

    NumIntegral_dNT_lhsop_dN_dV<1U>  temperature_conductance( model.Database(), "thermal conductivity",  "temperature", "temperature" );
    NumIntegral_NT_rhsop_N_dV<1U> energy_source( model.Database(), "energy source", "temperature" );

    temperature.Add( &temperature_conductance );
    temperature.Add( &energy_source );

    model.Apply( temperature );
    printRangeOfVariable( model, "temperature" );


    // 5.  Visitor computes thermodynamic properties of water; density is interpolated to
    //     element barycentre for later vertical integration
    // --------------------------------------------------------------------------------------
    IAPWS_H2OPropertiesVisitor<1U>  properties_visitor( model, "fluid pressure" ,"fluid density","fluid viscosity");

    model.Accept( properties_visitor );
    model.InterpolateNodeToCellProperty( "fluid density", "element fluid density" );
  
  
    // 6. Setting up boundary conditions for the pressure iteration
    // --------------------------------------------------------------------------------------------
    csmp::Index     rhow_key = model.Database().StorageKey("element fluid density");
    csmp::Index     pfa_key  = model.Database().StorageKey("fluid pressure analytic");
    ScalarVariable  pf_top(DIRICH,101325.); // 1 bar
    // the last node (id=n_nodes) is located at the top of the model (by anology with the Y-axis)
    model.InputBoundaryValue( CNR2, "fluid pressure", pf_top );  // 1 bar at the top (CNR2, where T_top is set)
    model.InputBoundaryValue( CNR2, "fluid pressure analytic", pf_top );
  

    // 7. Set up the FE algorithm to compute the initial hydrostatic fluid pressure and velocities
    // --------------------------------------------------------------------------------------------
    PDE_Integrator<1U,Element>  hydrostatic_pressure( solver );

    NumIntegral_dNT_lhsop_dN_dV<1U>  hydrostatic_conductance( model.Database(), "conductivity",  "fluid pressure", "fluid pressure" );

    cout <<"\nmain: enter the acceleration of gravity (m/s²) in the area of interest: ";
    // not a variable of the model: checked against the range of g on Earth (9.78 at the equator, 9.83 m/s² at the poles,
    // with a margin for local anomalies)
    const double acc_gravity = InputInRange( "acceleration of gravity (m/s²)", 9.7, 9.9 );
    // unless specified otherwise, in a 1D model, gravity will automatically act in the x-direction
    NumIntegral_NT_op_dNi_dV<1U>  hydrostatic_gravity( model.Database(), "element fluid density",
                                                      "conductivity", "fluid pressure", acc_gravity );
                                                      
    hydrostatic_pressure.Add( &hydrostatic_conductance );
    hydrostatic_pressure.Add( &hydrostatic_gravity );


    // 8. Compute the initial hydrostatic pressure. Since fluid properties will change after the pressure was computed
    //     recompute the fluid properties and fluid pressure 6 times such that fluid pressure and fluid properties converge
    // --------------------------------------------------------------------------------------------------------------------
    // fluid salinity is accounted for in the crudest fashion: the weight of the
    // total dissolved solids is simply added to the fluid density
    cout <<"\nmain: Enter the amount of total dissolved solids (ppm = g/tonne; normal seawater=35000 g/t): ";
    // not a variable of the model: from fresh water to the saturation of NaCl brine (about 264000 ppm at 20 °C)
    double total_dissolved_solids = InputInRange( "total dissolved solids (ppm)", 0., 264000. );
    total_dissolved_solids /= 1000.; // g/t → kg/t ≈ kg/m³
    printRangeOfVariable( model, "element fluid density" );
    PropertyHandle<1U>  rhof( model, "element fluid density", SCALAR, ELEMENT );
    rhof.OutputCondition(ANY);
    rhof += total_dissolved_solids;
    printRangeOfVariable( model, "element fluid density" );

    cout << "\n\n\nmain: Iterating fluid pressure to find correct fluid properties... " << endl;
    for ( uint32_t i=0; i<=5U; i++ ) {
         cout <<"\n\titeration "<< i+1U <<":"<< endl;
         model.Apply( hydrostatic_pressure );
         model.Accept( properties_visitor );
         model.InterpolateNodeToCellProperty( "fluid density", "element fluid density" );
         rhof += total_dissolved_solids;
         printRangeOfVariable( model, "fluid pressure" );
         printRangeOfVariable( model, "element fluid density" );
      }


    // 9. top down integration over density: p = p_top + Σ ρ g Δz, with the element fluid density
    //    (including the dissolved solids) and the entered acceleration of gravity
    // -------------------------------------------
    Region<1U>& model_domain = model.Region("ROCK");
    Element<1U>* eptr = (*model_domain.CellVector().rbegin()); // top-most element
    ScalarVariable pf_analytic = pf_top;
    while(eptr->Neighbor(1))
      {
          pf_analytic += eptr->Volume()*eptr->Read(rhow_key) * acc_gravity;
          eptr->N(0)->Store(pfa_key, pf_analytic);
          eptr=eptr->Neighbor(1);
      }
    // first node of first element
    pf_analytic += eptr->Volume()*eptr->Read(rhow_key)*acc_gravity;
    eptr->N(0)->Store(pfa_key, pf_analytic);


    // 10. Output of variables to screen and files
    // -------------------------------------------
    TextInterface  text_output;

    // plot these results with MS Excel or similar
    text_output.OutputDataAsTextColumns( model, "temperature",    "temperature", 0 );
    text_output.OutputDataAsTextColumns( model, "fluid-pressure", "fluid pressure", 0 );
    text_output.OutputDataAsTextColumns( model, "fluid-density",  "element fluid density", 0 );

    // plot these results with Maple
    writeVariableToMapleTextFile( model,  "fluid pressure analytic", 0, 0. );
    writeVariableToMapleTextFile( model,  "fluid pressure", 0, 0. );
    writeVariableToMapleTextFile( model, "temperature",     0, 0. );
    writeVariableToMapleTextFile( model, "fluid density",   0, 0. ); // without salt
    writeVariableToMapleTextFile( model, "element fluid density",   0, 0. ); // with salt
    writeVariablesToMapleTextFile( model, "temperature", "fluid density", 0, 0. );

    cout <<"\nmain: That's it..."<< endl;

    filesystem::current_path("../../example_inputs/");
  
} // end Run

} // csmp
