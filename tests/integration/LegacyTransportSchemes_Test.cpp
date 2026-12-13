// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "LegacyTransportSchemes_Test.h"

#include "Model.h"
#include "Region.h"
#include "Boundary.h"
#include "VSet.h"
#include "ModelTopology.h"
#include "vsetMakers.h"
#include "LinearSolver.h"
#include "SteadyStateDiffusor.h"
#include "VelocityAndVolumeFlux.h"
#include "StencilProcessor.h"
#include "ExplicitStencilProcessor.h"
#include "ExplicitNodeCenteredFiniteVolumeTransport.h"
#include "NodeCenteredFiniteVolumeTransport.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

using namespace std;

namespace csmp {

namespace {

/// as the variables of the PassiveAdvectionOfTracer_Example, but the admissible range of the concentration starts
/// at -0.01: the iterates of the second-order in time method undershoot zero by up to 1e-3 before they converge
constexpr const char* variables_file{ "FoldedLayerTransport-variables.txt" };

constexpr double inflow_concentration{ 3. };
constexpr double courant_increments{ 20. };

enum class Scheme { EXPLICIT_O1, EXPLICIT_O2, IMPLICIT_O1, IMPLICIT_O2, IMPLICIT_O2_MAPPED, IMPLICIT_O2_TIME, IMPLICIT_O2_TIME_MAPPED };

const char* name( Scheme scheme )
 {
    switch ( scheme ) {
       case Scheme::EXPLICIT_O1:             return "explicit, first order";
       case Scheme::EXPLICIT_O2:             return "explicit, second order in space";
       case Scheme::IMPLICIT_O1:             return "implicit, first order";
       case Scheme::IMPLICIT_O2:             return "implicit, second order in space";
       case Scheme::IMPLICIT_O2_MAPPED:      return "implicit, second order in space, bijective mapping";
       case Scheme::IMPLICIT_O2_TIME:        return "implicit, second order in space and time";
       case Scheme::IMPLICIT_O2_TIME_MAPPED: return "implicit, second order in space and time, bijective mapping";
    }
    return "";
 }

/// the folded layer with a steady flow field from BOUNDARY1 to BOUNDARY2
struct FlowModel {
    VSet<3U>                     vset;
    unique_ptr<Model<3U> >       model;

    FlowModel()
     {
        ModelTopology topology( create_FoldedLayerOfAnalyticElements( vset, true ) );
        model = make_unique<Model<3U> >( topology, vset, variables_file, true );
        Model<3U>& m( *model );
        m.InputPropertyValue( "conductivity", makeScalar(PLAIN,1.e-9) );
        m.Region("HINGES").InputPropertyValue( "conductivity", makeScalar(PLAIN,2.5e-10) );
        m.InputPropertyValue( "porosity", makeScalar(PLAIN,0.25) );
        for ( const char* lower_dimensional : { "FAULT", "WELL" } ) {
             m.Region(lower_dimensional).InputPropertyValue( "conductivity", makeScalar(PLAIN,1.e-25) );
             m.Region(lower_dimensional).InputPropertyValue( "porosity", makeScalar(PLAIN,1.e-5) );
          }
        m.InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.) );
        m.InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
        m.InputPropertyValue( "concentration", makeScalar(PLAIN,0.) );
        m.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,1.e6) );
        m.Boundary("BOUNDARY1").InputPropertyValue( "fluid pressure", makeScalar(DIRICH,2.0e6) );
        m.Boundary("BOUNDARY2").InputPropertyValue( "fluid pressure", makeScalar(DIRICH,1.5e6) );
        m.Boundary("BOUNDARY1").InputPropertyValue( "concentration", makeScalar(PLAIN,inflow_concentration) );

        SteadyStateDiffusor<3U,Element> pressure( m, "conductivity", "fluid pressure", "fluid volume source" );
        VelocityAndVolumeFlux<3U>       velocity( m, "conductivity", "porosity", "fluid pressure" );
        pressure.AddPostProcess( &velocity );
        pressure.ComputeSteadyState( m.Region("Model") );
        m.InstantiateFiniteVolumes();
     }
};

struct Outcome {
    double mass{0.}, minimum{0.}, maximum{0.};
};

template<class ADVECTOR>
Outcome advect( Model<3U>& model, ADVECTOR& advector, double cfl_multiplier )
 {
    const double courant_increment( advector.AnisotropicCourantIncrement() );
    advector.AdvectVariable( courant_increments * courant_increment, cfl_multiplier, true, false );

    Outcome            outcome;
    const csmp::Index  key( model.Database().StorageKey( "concentration" ) );
    const Region<3U>&  all( model.Region("Model") );
    outcome.minimum = outcome.maximum = (*all.NodesBegin())->Read( key );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         outcome.minimum = min( outcome.minimum, (*nit)->Read( key ) );
         outcome.maximum = max( outcome.maximum, (*nit)->Read( key ) );
      }
    outcome.mass = advector.VolumeIntegrateScalarFiniteVolumeVariable( "concentration", true );
    return outcome;
 }

/// advection of the tracer for 20 Courant increments on a new model
Outcome advectTracer( Scheme scheme, double cfl_multiplier )
 {
    FlowModel   flow;
    Model<3U>&  model( *flow.model );

    if ( scheme == Scheme::EXPLICIT_O1 || scheme == Scheme::EXPLICIT_O2 ) {
         ExplicitNodeCenteredFiniteVolumeTransport<3U,ExplicitStencilProcessor>
           advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source",
                     scheme == Scheme::EXPLICIT_O2 );
         return advect( model, advector, cfl_multiplier );
      }

    const bool second_order_in_space( scheme != Scheme::IMPLICIT_O1 );
    const bool second_order_in_time( scheme == Scheme::IMPLICIT_O2_TIME || scheme == Scheme::IMPLICIT_O2_TIME_MAPPED );
    NodeCenteredFiniteVolumeTransport<3U>
      advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source",
                second_order_in_space, second_order_in_time );
    advector.Verbose( false );
    advector.UseBijectiveMapping( scheme == Scheme::IMPLICIT_O2_MAPPED || scheme == Scheme::IMPLICIT_O2_TIME_MAPPED );
    return advect( model, advector, cfl_multiplier );
 }

/// The tolerance is 0.2 % of the inflow value: the explicit second-order scheme was seen to exceed the inflow value
/// by 0.04 % for one of the node orders that the model can come up with (the order follows the memory addresses of
/// the nodes); the other schemes stayed within round-off of the bounds.
bool bounded( const Outcome& outcome )
 {
    constexpr double tolerance{ 2.e-3 * inflow_concentration };
    return outcome.minimum >= -tolerance && outcome.maximum <= inflow_concentration + tolerance;
 }

} // unnamed



void LegacyTransportSchemes_Test::run()
 {
    TracerMassAndBounds();
    OversteppingTheCourantIncrement();
    BijectiveMapping();
 }



void LegacyTransportSchemes_Test::TracerMassAndBounds()
 {
    const Outcome reference( advectTracer( Scheme::EXPLICIT_O1, 1. ) );
    if ( verbose_ ) cout <<"\nLegacyTransportSchemes_Test::TracerMassAndBounds: mass, minimum and maximum after "
                         << courant_increments <<" Courant increments\n  "<< name(Scheme::EXPLICIT_O1) <<": "
                         << reference.mass <<", "<< reference.minimum <<", "<< reference.maximum << endl;
    _test( reference.mass > 1. ); // the model holds 0.75 units of pore volume, the tracer has travelled well into it
    _test( bounded( reference ) );

    for ( Scheme scheme : { Scheme::EXPLICIT_O2, Scheme::IMPLICIT_O1, Scheme::IMPLICIT_O2, Scheme::IMPLICIT_O2_MAPPED,
                            Scheme::IMPLICIT_O2_TIME, Scheme::IMPLICIT_O2_TIME_MAPPED } )
      {
         const Outcome outcome( advectTracer( scheme, 1. ) );
         if ( verbose_ ) cout <<"  "<< name(scheme) <<": "<< outcome.mass <<", "<< outcome.minimum <<", "<< outcome.maximum << endl;
         _test( fabs( outcome.mass - reference.mass ) < 0.01 * reference.mass );
         _test( bounded( outcome ) );
      }
 }



void LegacyTransportSchemes_Test::OversteppingTheCourantIncrement()
 {
    const Outcome reference( advectTracer( Scheme::EXPLICIT_O1, 1. ) );
    if ( verbose_ ) cout <<"\nLegacyTransportSchemes_Test::OversteppingTheCourantIncrement: time steps of 3 Courant increments" << endl;

    for ( Scheme scheme : { Scheme::IMPLICIT_O1, Scheme::IMPLICIT_O2, Scheme::IMPLICIT_O2_MAPPED,
                            Scheme::IMPLICIT_O2_TIME, Scheme::IMPLICIT_O2_TIME_MAPPED } )
      {
         const Outcome outcome( advectTracer( scheme, 3. ) );
         if ( verbose_ ) cout <<"  "<< name(scheme) <<": "<< outcome.mass <<", "<< outcome.minimum <<", "<< outcome.maximum << endl;
         _test( fabs( outcome.mass - reference.mass ) < 0.02 * reference.mass );
         _test( bounded( outcome ) );
      }
 }



void LegacyTransportSchemes_Test::BijectiveMapping()
 {
    FlowModel          flow;
    Model<3U>&         model( *flow.model );
    const Region<3U>&  all( model.Region("Model") );
    const csmp::Index  key( model.Database().StorageKey( "concentration" ) );

    NodeCenteredFiniteVolumeTransport<3U>
      advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source", true, false );
    advector.Verbose( false );
    _test( !advector.UsesBijectiveMapping() );
    advector.UseBijectiveMapping( true );
    _test( advector.UsesBijectiveMapping() );

    // a constant is reproduced
    model.InputPropertyValue( "concentration", makeScalar(PLAIN,2.) );
    vector<double> mapped;
    advector.MapFiniteVolumeVariableToFiniteElementSpace( mapped );
    _test( mapped.size() == all.Nodes() );
    double error{0.};
    for ( double value : mapped ) error = max( error, fabs( value - 2. ) );
    if ( verbose_ ) cout <<"\nLegacyTransportSchemes_Test::BijectiveMapping: error for a constant "<< error;
    _test( error < 1.e-7 );

    // a linear field: the finite-volume values are piecewise constant, so that the mapping can only approximate it
    double x_min( (*all.NodesBegin())->Coordinate()[0] ), x_max( x_min );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         x_min = min( x_min, (*nit)->Coordinate()[0] );
         x_max = max( x_max, (*nit)->Coordinate()[0] );
      }
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit )
      (*nit)->Store( key, makeScalar( PLAIN, ( (*nit)->Coordinate()[0] - x_min ) / ( x_max - x_min ) ) );
    advector.MapFiniteVolumeVariableToFiniteElementSpace( mapped );
    error = 0.;
    double change_of_variable{0.};
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         const double linear( ( (*nit)->Coordinate()[0] - x_min ) / ( x_max - x_min ) );
         error = max( error, fabs( mapped[(*nit)->Idx()] - linear ) );
         change_of_variable = max( change_of_variable, fabs( (*nit)->Read( key ) - linear ) );
      }
    if ( verbose_ ) cout <<", for a linear field between 0 and 1 "<< error << endl;
    _test( error < 0.05 );
    _test( change_of_variable == 0. );
 }

} // end csmp
