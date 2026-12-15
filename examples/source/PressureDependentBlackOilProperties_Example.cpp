// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  PressureDependentBlackOilProperties_Example.cpp
//
//  Created by Lukas Mosser on 7/7/14.
//  Revised by SKM: hydrostatic oil column instead of transient pressure diffusion.
//  Documentation of the example: see PressureDependentBlackOilProperties_Example.h
//

#include "PressureDependentBlackOilProperties_Example.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <list>

#include "Model.h"
#include "Region.h"
#include "ModelTopology.h"
#include "LineElementMesher.h"
#include "VSetConverter.h"
#include "CSMP_highLevelUtilities.h"

#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_op_dNi_dV.h"
#include "LinearSolver.h"

#include "VTU_Interface.h"

// example specific include files
#include "UndersaturatedBOCorrelations.h"
#include "FluidPropertyLookupTable.h"
#include "PVT_TableBlackOil.h"
#include "BO_LookupVisitor.h"

using namespace std;

namespace csmp {

void PressureDependentBlackOilProperties_Example::Specifications()
{
  SetTitle( "Calculating pressure-dependent black-oil properties from PVT tables or correlations" );
  SetDifficulty( 2 );
  SetCategory( "Simulation of Physical Processes" );
  AddAuthor( "Lukas J. Mosser" );
  AddAuthor( "SKM" );
  AddDescription( "hydrostatic pressure and density of undersaturated oil (above the bubble point) in a 2 km tall 1D oil column;" );
  AddDescription( "oil properties from a PVT table (Petroleum Experts export) and from black-oil correlations initialised from it" );
  AddDescription( "the non-linear equation ∇·( k/μ(p) (∇p − ρ(p) g) ) = 0 is solved by Picard iteration, once with each source of oil properties" );
  AddDescription( "output: one VTU file with both profiles and their differences vs. depth, and 'BlackOil_correlations_vs_PVT_table.csv'" );
  AddDescription( "documentation: PressureDependentBlackOilProperties_Example.h; source: PressureDependentBlackOilProperties_Example.cpp, PVT_TableBlackOil.h" );
  AddRequirement( "PVT table: 'BlackOilProject.ptb' (in variables_and_configuration_files/)" );
  AddRequirement( "variables file: 'PressureDependentBlackOilProperties_Example-variables.txt'; no mesh files (the 1D mesh is built in the code)" );
}


void PressureDependentBlackOilProperties_Example::Run()
  {
    // -----------------------------------------------------------------------
    // 1. Oil column: datum (TOP) and size
    // -----------------------------------------------------------------------
    const double datum_depth    = 2300.0;  // m below the surface: depth of the TOP of the oil column
    const double datum_pressure = 23.0e6;  // Pa at the TOP; must be above the bubble point (22.3 MPa for 'BlackOilProject.ptb')
    const double column_height  = 2000.0;  // m; the pressure at the BOTTOM must stay within the PVT table (up to 37.2 MPa)
    const size_t n_elements     = 400;     // 5 m long linear elements
    const double permeability   = 1.0e-15; // m², uniform; does not affect the hydrostatic pressure
    const double acc_gravity    = 9.81;    // m/s²

    // in a 1D model the column is the x axis, which points upwards: the deepest point (BOTTOM) is at x = 0 and
    // flagged CNR1, the shallowest point (TOP) is at x = column_height and flagged CNR2
    const BOX_BOUNDARY BOTTOM_OF_COLUMN = CNR1, TOP_OF_COLUMN = CNR2;

    // output directory example_outputs/PressureDependentBlackOilProperties_Example/ with copies of the input files
    CreateWorkingDirectoryAndCopyInputFiles( GetExampleFileName(__FILE__),
                                             { "variables_and_configuration_files/PressureDependentBlackOilProperties_Example-variables.txt",
                                               "variables_and_configuration_files/BlackOilProject.ptb" } );

    // -----------------------------------------------------------------------
    // 2. 1D model: uniform mesh of linear bar elements along x
    // -----------------------------------------------------------------------
    VSet<1U>               mesh_container;
    LineElementMesher<1U>  mesher;
    mesher.BuildUniformMesh( mesh_container, column_height, n_elements );

    ModelTopology   mesh_topology( true ); // isoparametric
    vector<size_t>  elements( n_elements );
    for ( size_t i{0}; i < n_elements; ++i ) elements[i] = i;
    mesh_topology.AddDomain( "OIL COLUMN", { "ISOPARAMETRIC_LINEAR_BAR" }, elements );
    VSetConverter().ConvertElementTypesToOnesUsingLocalCoordinateSystem( mesh_container );

    Model<1U>  model( mesh_topology, mesh_container, "PressureDependentBlackOilProperties_Example-variables.txt", true );
    printModelDimensions( model );
    Region<1U>&  model_domain = model.Region( "Model" );

    // depth below the surface of each node, to plot the profiles against depth
    const Index depth_key = model.Database().StorageKey( "depth" );
    for ( auto* node : model_domain.NodeVector() )
       node->Store( depth_key, makeScalar( PLAIN, datum_depth + column_height - (*node)[0] ) );

    // -----------------------------------------------------------------------
    // 3. PVT table and the two sources of oil properties
    // -----------------------------------------------------------------------
    // PVT table exported from the PVT software of Petroleum Experts (field units; converted to SI units when read;
    // for the required layout see PVT_TableBlackOil.h)
    const string pvt_table_file = "BlackOilProject.ptb";
    FluidPropertyLookupTable  table( pvt_table_file.c_str() );

    // The PVT analysis was carried out at a single temperature, the reservoir temperature at the datum. The column is
    // isothermal at this datum temperature, so that both sources of oil properties are compared at the same temperature.
    const double datum_temperature = table.Temperature(); // degrees C

    // Both sources implement BO_PropertyCalculatorInterface: Update(p,T) computes density, viscosity and
    // compressibility of the undersaturated oil (SI units) and throws a csmp::Exception below the bubble point.
    // a) correlations (BO_PropertyCalculator) whose input properties are initialised from the PVT table:
    //    bubble-point pressure, Rsb, Bob and oil viscosity at the bubble point from the table; API and gas
    //    gravity such that the correlations reproduce Rs(Pb) and the oil density at Pb (see PVT_TableBlackOil.h)
    BO_InputProperties  bo_input_props = blackOilCorrelationInputsFromPVTTable( table );
    cout << "\nBlack-oil correlation inputs initialised from '" << pvt_table_file << "':"
         << "\n  bubble-point pressure Pb = " << bo_input_props.Pb << " psia (" << table.BubblePointPressure() << " Pa)"
         << "\n  Rsb = " << bo_input_props.Rsb << " scf/STB, Bob = " << bo_input_props.Bob << " bbl/STB, oil viscosity at Pb = "
         << bo_input_props.my_ob << " cP"
         << "\n  API gravity = " << bo_input_props.gamma_API << ", gas gravity = " << bo_input_props.gamma_g
         << ", oil specific gravity = " << bo_input_props.gamma_o
         << "\n  separator: " << bo_input_props.P_sep << " psia, " << bo_input_props.T_sep << " F"
         << "\n  datum temperature (temperature of the table): " << datum_temperature << " C" << endl;
    BO_PropertyCalculator  bo_correlations( bo_input_props );

    // b) the PVT table itself, through the same interface
    PVT_TableBO_PropertyCalculator  bo_table( table );

    if ( !( datum_pressure > table.BubblePointPressure() ) )
      throw csmp::Exception( ERROR, "PressureDependentBlackOilProperties_Example::Run",
                             "the datum pressure must be above the bubble-point pressure of the PVT table." );

    // -----------------------------------------------------------------------
    // 4. Comparison of the correlations with the PVT table at the tabulated pressures above the bubble point
    // -----------------------------------------------------------------------
    {
      std::ofstream ofs( "BlackOil_correlations_vs_PVT_table.csv" );
      ofs << "pressure [Pa],table oil density [kg/m3],correlation oil density [kg/m3],"
             "table oil viscosity [Pa s],correlation oil viscosity [Pa s],"
             "table oil compressibility [1/Pa],correlation oil compressibility [1/Pa]\n";
      ofs.precision( 8 );
      for ( const double pi : table.BOLookup[PVT_PRESSURE] ) {
           if ( pi <= table.BubblePointPressure() * 1.0001 ) continue;   // undersaturated oil only
           bo_correlations.Update( pi, datum_temperature );
           bo_table.Update( pi, datum_temperature );
           ofs << pi <<","<< bo_table.getUndersaturatedOilDensity()         <<","<< bo_correlations.getUndersaturatedOilDensity()
                     <<","<< bo_table.getUndersaturatedOilViscosity()       <<","<< bo_correlations.getUndersaturatedOilViscosity()
                     <<","<< bo_table.getUndersaturatedOilCompressibility() <<","<< bo_correlations.getUndersaturatedOilCompressibility() <<"\n";
        }
      cout << "\nPVT table vs. correlations written to 'BlackOil_correlations_vs_PVT_table.csv'" << endl;
    }

    // -----------------------------------------------------------------------
    // 5. Properties, initial guess and boundary condition (SI units)
    // -----------------------------------------------------------------------
    model.InputPropertyValue( "permeability",      makeScalar(PLAIN,permeability) );
    model.InputPropertyValue( "fluid temperature", makeScalar(PLAIN,datum_temperature) );  // read by BO_LookupVisitor
    model.InputPropertyValue( "fluid pressure",    makeScalar(PLAIN,datum_pressure) );     // initial guess of the first Picard iteration
    model.InputBoundaryValue( TOP_OF_COLUMN, "fluid pressure", makeScalar(DIRICH,datum_pressure) ); // datum pressure; BOTTOM: no flow

    // water properties are required by BO_LookupVisitor; they are stored but not used in this example
    ConstantReservoirWaterProperties  water_input_properties( 1.e-09, 1000.0, 0.0001 );

    // -----------------------------------------------------------------------
    // 6. Finite-element equation for the steady oil pressure with gravity (no sources):
    //        ∇·( k/μ(p) ( ∇p − ρ(p) g ) ) = 0
    //    with the datum pressure at the TOP and no flow across the BOTTOM, whose solution is the hydrostatic pressure
    //    dp/dz = −ρ(p) g. In 1D, gravity acts in the negative x direction.
    // -----------------------------------------------------------------------
    // The 1D system is small, so it is solved directly (sparse LU decomposition of EigenSolver). An iterative solver
    // stops at a relative residual, which for this matrix (condition number ~10⁵ for 400 elements) leaves pressure
    // errors of a few Pa, and the Picard iteration would then not get below this noise.
    EigenSolver                 linear_solver;
    PDE_Integrator<1U,Element>  hydrostatic_pressure( linear_solver );
    NumIntegral_dNT_lhsop_dN_dV<1U>  conductance( model.Database(), "conductivity", "fluid pressure", "fluid pressure" );
    NumIntegral_NT_op_dNi_dV<1U>     gravity( model.Database(), "element density oil", "conductivity", "fluid pressure", acc_gravity );
    hydrostatic_pressure.Add( &conductance );
    hydrostatic_pressure.Add( &gravity );

    const Index pressure_key          = model.Database().StorageKey( "fluid pressure" );
    const Index trial_pressure_key    = model.Database().StorageKey( "trial fluid pressure" );
    const Index viscosity_element_key = model.Database().StorageKey( "element viscosity oil" );
    const Index conductivity_key      = model.Database().StorageKey( "conductivity" );

    // oil properties at the nodes for the current pressure, interpolated to the elements, where the equation needs
    // them; conductivity k/μ
    auto UpdateOilProperties = [&]( BO_LookupVisitor<1U>& oil_properties ) {
        model.Accept( oil_properties );
        model_domain.InterpolateNodeToCellProperty( "density oil",   "element density oil" );
        model_domain.InterpolateNodeToCellProperty( "viscosity oil", "element viscosity oil" );
        for ( auto* cell : model_domain.CellVector() )
           cell->Store( conductivity_key, makeScalar( PLAIN, permeability / cell->Read( viscosity_element_key ) ) );
    };

    // Picard iteration: ρ and μ depend on the unknown pressure, i.e. the equation is quasi-linear. Solve for p with the
    // properties of the previous iterate, update the properties for the new p, and repeat until p no longer changes.
    const double   tolerance      = 1.0e-3; // Pa, largest pressure change between two iterations
    const uint32_t max_iterations = 50U;
    auto HydrostaticOilPressure = [&]( BO_PropertyCalculatorInterface& oil, const string& source ) {
        cout << "\nHydrostatic oil pressure with the oil properties of " << source << ":" << endl;
        BO_LookupVisitor<1U>  oil_properties( model, oil, water_input_properties );
        for ( uint32_t iteration = 1U; ; ++iteration ) {
             UpdateOilProperties( oil_properties );
             model.CopyReplace( "fluid pressure", "trial fluid pressure" );
             model.Apply( hydrostatic_pressure );
             double max_change = 0.;
             for ( const auto* node : model_domain.NodeVector() )
                max_change = std::max( max_change, std::fabs( node->Read(pressure_key) - node->Read(trial_pressure_key) ) );
             cout << "  Picard iteration " << iteration << ": largest pressure change " << max_change << " Pa" << endl;
             if ( max_change < tolerance ) break;
             if ( iteration == max_iterations )
               throw csmp::Exception( ERROR, "PressureDependentBlackOilProperties_Example::Run",
                                      "Picard iteration did not converge in " + to_string(max_iterations) + " iterations." );
          }
        UpdateOilProperties( oil_properties ); // properties of the converged pressure
      };

    // -----------------------------------------------------------------------
    // 7. Pressure profiles with the PVT table and with the correlations; the second iteration starts from the
    //    result of the first
    // -----------------------------------------------------------------------
    HydrostaticOilPressure( bo_table, "the PVT table" );
    model.CopyReplace( "fluid pressure", "fluid pressure PVT table" );
    model.CopyReplace( "density oil",    "density oil PVT table" );
    model.CopyReplace( "viscosity oil",  "viscosity oil PVT table" );

    HydrostaticOilPressure( bo_correlations, "the correlations" );
    model.CopyReplace( "fluid pressure", "fluid pressure correlations" );
    model.CopyReplace( "density oil",    "density oil correlations" );
    model.CopyReplace( "viscosity oil",  "viscosity oil correlations" );

    // differences correlations − PVT table
    {
      const Index p_table = model.Database().StorageKey( "fluid pressure PVT table" ),
                  p_corr  = model.Database().StorageKey( "fluid pressure correlations" ),
                  p_diff  = model.Database().StorageKey( "fluid pressure difference" ),
                  r_table = model.Database().StorageKey( "density oil PVT table" ),
                  r_corr  = model.Database().StorageKey( "density oil correlations" ),
                  r_diff  = model.Database().StorageKey( "density oil difference" );
      for ( auto* node : model_domain.NodeVector() ) {
           node->Store( p_diff, makeScalar( PLAIN, node->Read(p_corr) - node->Read(p_table) ) );
           node->Store( r_diff, makeScalar( PLAIN, node->Read(r_corr) - node->Read(r_table) ) );
        }

      // summary at the TOP and BOTTOM of the column
      cout << "\n                     depth [m]   pressure [MPa]: table   correlations   difference [kPa]"
              "   oil density [kg/m³]: table   correlations" << fixed;
      for ( const auto& [name, flag] : { pair{ "TOP   ", TOP_OF_COLUMN }, pair{ "BOTTOM", BOTTOM_OF_COLUMN } } ) {
           const Node<1U>* const node = cornerFlaggedNode( model, flag );
           cout << "\n  " << name << "      " << setprecision(1) << setw(10) << node->Read(depth_key)
                << setprecision(4) << setw(23) << node->Read(p_table) * 1.e-6 << setw(15) << node->Read(p_corr) * 1.e-6
                << setprecision(2) << setw(19) << node->Read(p_diff) * 1.e-3
                << setw(30) << node->Read(r_table) << setw(15) << node->Read(r_corr);
        }
      cout << defaultfloat << endl;
    }

    // -----------------------------------------------------------------------
    // 8. Single VTU file with both profiles: in ParaView, use "Plot Data" with 'depth' as the X array
    // -----------------------------------------------------------------------
    const list<string> property_names{ "depth",
                                       "fluid pressure PVT table", "fluid pressure correlations", "fluid pressure difference",
                                       "density oil PVT table",    "density oil correlations",    "density oil difference",
                                       "viscosity oil PVT table",  "viscosity oil correlations" };
    VTU_Interface<1U>  vtu( model );
    vtu.OutputDataToVTU( "OilColumn", property_names, "Model", 0 );

    cout << "\nmain: That's it..." << endl;
  }

} // csmp
