// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "PDE_Integrator_BoundaryIntegral_Test.h"

#include "ANSYS_Model2D.h"
#include "Region.h"
#include "Boundary.h"
#include "Element.h"
#include "Node.h"
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "NumIntegral_NT_op_N_dS.h"
#include "Exception.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

using namespace std;

namespace csmp {

void PDE_Integrator_BoundaryIntegral_Test::run()
{
    constexpr double k{ 2.0 };   // thermal conductivity
    constexpr double q{ 3.0 };   // heat flow into the model across RIGHT

    ANSYS_Model2D model( "LeftRight", "PDE_Integrator_BoundaryIntegral_Test-variables.txt" );
    _test( model.ContainsBoundary( "LEFT" ) && model.ContainsBoundary( "RIGHT" ) );
    _test( model.ContainsRegion( "M_LEFT" ) && model.ContainsRegion( "M_RIGHT" ) );
    _test( model.SplitBoundaries() == 0 );   // split boundaries would decouple the solution on both of their sides

    // model extent in x
    double x_min{ numeric_limits<double>::max() }, x_max{ -x_min };
    for ( auto nit = model.Region( "Model" ).NodesBegin(); nit != model.Region( "Model" ).NodesEnd(); ++nit ) {
         x_min = min( x_min, (*nit)->Coordinate()[0] );
         x_max = max( x_max, (*nit)->Coordinate()[0] );
      }
    auto exact = [&]( const Node<2>* n ) { return q * ( n->Coordinate()[0] - x_min ) / k; };
    const double T_right   = q * ( x_max - x_min ) / k;
    const double tolerance = 1.e-8 * T_right;

    model.InputPropertyValue( "thermal conductivity", makeScalar( PLAIN, k ) );
    model.InputPropertyValue( "heat source", makeScalar( PLAIN, 0. ) );
    for ( auto bit = model.BoundariesBegin(); bit != model.BoundariesEnd(); ++bit )
      (*bit).second.InputPropertyValue( "boundary heat flow", makeScalar( PLAIN, 0. ) );
    model.Boundary( "RIGHT" ).InputPropertyValue( "boundary heat flow", makeScalar( NEUMANN, q ) );

    NumIntegral_dNT_lhsop_dN_dV<2> conductance( model.Database(), "thermal conductivity", "temperature", "temperature" );
    NumIntegral_NT_rhsop_N_dV<2>   heat_source( model.Database(), "heat source", "temperature" );
    NumIntegral_NT_op_N_dS<2>      heat_flow  ( model.Database(), "boundary heat flow", "temperature" );

    // initial and essential conditions: T = 0 on LEFT, optionally the exact T on RIGHT
    const Index T_key( model.Database().StorageKey( "temperature" ) );
    auto resetTemperature = [&]( bool dirichlet_right ) {
        model.InputPropertyValue( "temperature", makeScalar( ANY, -1. ) );
        model.Boundary( "LEFT" ).InputPropertyValue( "temperature", makeScalar( DIRICH, 0. ) );
        if ( dirichlet_right ) model.Boundary( "RIGHT" ).InputPropertyValue( "temperature", makeScalar( DIRICH, T_right ) );
    };
    // largest deviation from the exact solution on the nodes of a region
    auto maximumError = [&]( const char* region ) {
        double error{ 0. };
        for ( auto nit = model.Region( region ).NodesBegin(); nit != model.Region( region ).NodesEnd(); ++nit )
          error = max( error, fabs( (*nit)->Read( T_key ) - exact( *nit ) ) );
        return error;
    };
    auto withBoundaryIntegral = [&]( PDE_Integrator<2,Element>& heat ) {
        heat.Add( &conductance ); heat.Add( &heat_source ); heat.AddBoundaryIntegral( &heat_flow );
    };

    // 1. whole model: Model::Apply( problem ) and Model::Apply( problem, "Model" ) include the boundary integral
    {
      resetTemperature( false );
      PDE_Integrator<2,Element> heat;
      withBoundaryIntegral( heat );
      _test( heat.HasBoundaryIntegrals() );
      _test( !heat.HasSplitBoundaryIntegrals() );
      model.Apply( heat );
      _test( maximumError( "Model" ) < tolerance );
    }
    {
      resetTemperature( false );
      PDE_Integrator<2,Element> heat;
      withBoundaryIntegral( heat );
      model.Apply( heat, "Model" );
      _test( maximumError( "Model" ) < tolerance );
    }

    // 2. subregion M_RIGHT (between the interface with M_LEFT and RIGHT): the Faces of RIGHT adjacent to it are
    //    found by the search; the exact temperature is prescribed on the interface nodes (TOP and BOTTOM are
    //    horizontal, so that the natural no-flow condition there agrees with the exact solution)
    {
      resetTemperature( false );
      set<const Node<2>*> left_nodes;
      for ( auto nit = model.Region( "M_LEFT" ).NodesBegin(); nit != model.Region( "M_LEFT" ).NodesEnd(); ++nit )
        left_nodes.insert( *nit );
      size_t interface_nodes{ 0 };
      for ( auto nit = model.Region( "M_RIGHT" ).NodesBegin(); nit != model.Region( "M_RIGHT" ).NodesEnd(); ++nit )
        if ( left_nodes.count( *nit ) ) {
             (*nit)->Store( T_key, makeScalar( DIRICH, exact( *nit ) ) );
             ++interface_nodes;
          }
      _test( interface_nodes > 0 );
      PDE_Integrator<2,Element> heat;
      withBoundaryIntegral( heat );
      model.Apply( heat, "M_RIGHT" );
      _test( maximumError( "M_RIGHT" ) < tolerance );
    }

    // 3. without boundary integrals the cheaper path is used: same solution from Dirichlet conditions on both sides
    {
      resetTemperature( true );
      PDE_Integrator<2,Element> heat;
      heat.Add( &conductance ); heat.Add( &heat_source );
      _test( !heat.HasBoundaryIntegrals() );
      model.Apply( heat );
      _test( maximumError( "Model" ) < tolerance );
    }

    // 4. IntegrateOver( region ) cannot reach the Boundary objects: it refuses integrators with boundary integrals,
    //    also for the region "Model", instead of dropping them silently
    for ( const char* region : { "Model", "M_RIGHT" } ) {
         resetTemperature( false );
         PDE_Integrator<2,Element> heat;
         withBoundaryIntegral( heat );
         bool refused{ false };
         try { heat.IntegrateOver( model.Region( region ) ); }
         catch ( const csmp::Exception& ) { refused = true; }
         _test( refused );
      }
}

} // csmp
