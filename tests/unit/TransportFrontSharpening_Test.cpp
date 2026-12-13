// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "TransportFrontSharpening_Test.h"

#include "Model.h"
#include "ANSYS_Model2D.h"
#include "Region.h"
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
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace std;

namespace csmp {

namespace {

constexpr const char* mesh_file{ "Square40x10GradientGrid" };
constexpr const char* variables_file{ "FoldedLayerTransport-variables.txt" };
constexpr double porosity{ 0.25 };
constexpr double position_tolerance{ 0.3 };  ///< for the front [m]; the coarse elements are 0.83 m wide
constexpr double arrival_threshold{ 0.9 };   ///< concentration that must be reached behind the front
constexpr double bound_tolerance{ 1.e-4 };     ///< the iteration of the second-order in time method stops at a change of 1e-3

/// Uniform flow in the x direction through a model, driven by fluid pressures prescribed at its two ends;
/// if asked for, the tracer concentration is prescribed at the inlet, otherwise it is an initial value there.
template<uint32_t dim>
double establishFlowAlongX( Model<dim>& model, VARIABLE_FLAG inlet_concentration_flag )
 {
    model.InputPropertyValue( "conductivity", makeScalar(PLAIN,1.e-9) );
    model.InputPropertyValue( "porosity", makeScalar(PLAIN,porosity) );
    model.InputPropertyValue( "fluid volume source", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "concentration", makeScalar(PLAIN,0.) );
    model.InputPropertyValue( "fluid pressure", makeScalar(PLAIN,1.e6) );

    const Region<dim>&  all( model.Region("Model") );
    const csmp::Index   pressure_key( model.Database().StorageKey( "fluid pressure" ) );
    const csmp::Index   concentration_key( model.Database().StorageKey( "concentration" ) );
    double x_min( numeric_limits<double>::max() ), x_max( -x_min );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         x_min = min( x_min, (*nit)->Coordinate()[0] );
         x_max = max( x_max, (*nit)->Coordinate()[0] );
      }
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         const double x( (*nit)->Coordinate()[0] );
         if ( x < x_min + 1.e-6 ) {
              (*nit)->Store( pressure_key, makeScalar(DIRICH,2.0e6) );
              (*nit)->Store( concentration_key, makeScalar(inlet_concentration_flag,1.) );
           }
         else if ( x > x_max - 1.e-6 ) (*nit)->Store( pressure_key, makeScalar(DIRICH,1.5e6) );
      }

    SteadyStateDiffusor<dim,Element> pressure( model, "conductivity", "fluid pressure", "fluid volume source" );
    VelocityAndVolumeFlux<dim>       velocity( model, "conductivity", "porosity", "fluid pressure" );
    pressure.AddPostProcess( &velocity );
    pressure.ComputeSteadyState( model.Region("Model") );
    model.InstantiateFiniteVolumes();
    return x_min;
 }

/// Darcy velocity in the x direction, taken from the first element that is not a line
double velocityAlongX( const Model<2U>& model )
 {
    const Region<2U>&   all( model.Region("Model") );
    const csmp::Index   key( model.Database().StorageKey( "velocity" ) );
    VectorVariable<2U>  velocity;
    for ( auto eit=all.CellsBegin(); eit!=all.CellsEnd(); ++eit )
      if ( !(*eit)->IsLine() ) {
           (*eit)->Read( key, velocity );
           break;
        }
    return velocity(0);
 }

enum class Scheme { IMPLICIT_O1, IMPLICIT_O2, IMPLICIT_O2_TIME, IMPLICIT_O2_TIME_MAPPED, EXPLICIT_O2 };

const char* name( Scheme scheme )
 {
    switch ( scheme ) {
       case Scheme::IMPLICIT_O1:             return "implicit, first order";
       case Scheme::IMPLICIT_O2:             return "implicit, second order in space";
       case Scheme::IMPLICIT_O2_TIME:        return "second order in space and time";
       case Scheme::IMPLICIT_O2_TIME_MAPPED: return "second order in space and time, bijective mapping";
       case Scheme::EXPLICIT_O2:             return "explicit, second order in space";
    }
    return "";
 }

struct Front {
    double position_fine{0.}, width_fine{0.}, position_coarse{0.}, width_coarse{0.}; ///< relative to the inlet [m]
    double minimum{0.}, maximum{0.};
};

/// distance from the inlet at which the concentration, averaged over the nodes in bins along x, falls below a level
double crossing( const vector<double>& x, const vector<double>& c, double level )
 {
    for ( size_t i{0U}; i+1U<x.size(); ++i )
      if ( c[i] >= level && level > c[i+1U] )
        return x[i] + ( c[i] - level ) / ( c[i] - c[i+1U] ) * ( x[i+1U] - x[i] );
    return numeric_limits<double>::quiet_NaN();
 }

/// position and width of the front in the band y_low <= y <= y_high
void measureFront( const Model<2U>& model, double x_inlet, double y_low, double y_high, double bin_size,
                   double& position, double& width )
 {
    const Region<2U>&  all( model.Region("Model") );
    const csmp::Index  key( model.Database().StorageKey( "concentration" ) );
    const size_t       bins( static_cast<size_t>( 40. / bin_size ) );
    vector<double>     sum_x( bins, 0. ), sum_c( bins, 0. );
    vector<size_t>     count( bins, 0U );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         const double x( (*nit)->Coordinate()[0] - x_inlet ), y( (*nit)->Coordinate()[1] );
         if ( y < y_low || y > y_high ) continue;
         const size_t bin( min( bins - 1U, static_cast<size_t>( max( 0., x ) / bin_size ) ) );
         sum_x[bin] += x;
         sum_c[bin] += (*nit)->Read( key );
         ++count[bin];
      }
    vector<double> x, c;
    for ( size_t bin{0U}; bin<bins; ++bin )
      if ( count[bin] > 0U ) {
           x.push_back( sum_x[bin] / count[bin] );
           c.push_back( sum_c[bin] / count[bin] );
        }
    position = crossing( x, c, 0.5 );
    width    = crossing( x, c, 0.1 ) - crossing( x, c, 0.9 );
 }

/// advects the tracer front over a distance on a new model of the graded triangle mesh; the explicit scheme
/// limits its steps to half a Courant increment by itself
Front advectFront( Scheme scheme, double distance, double courant_increments_per_step = 1. )
 {
    ANSYS_Model2D  model( mesh_file, variables_file, true, true );
    const double   x_inlet( establishFlowAlongX<2U>( model, DIRICH ) );
    const double   time( distance * porosity / velocityAlongX( model ) );

    if ( scheme == Scheme::EXPLICIT_O2 ) {
         ExplicitNodeCenteredFiniteVolumeTransport<2U,ExplicitStencilProcessor>
           advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source", true );
         advector.AdvectVariable( time, courant_increments_per_step, true, false );
      }
    else {
         const bool second_order_in_time( scheme == Scheme::IMPLICIT_O2_TIME || scheme == Scheme::IMPLICIT_O2_TIME_MAPPED );
         NodeCenteredFiniteVolumeTransport<2U>
           advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source",
                     scheme != Scheme::IMPLICIT_O1, second_order_in_time );
         advector.Verbose( false );
         advector.UseBijectiveMapping( scheme == Scheme::IMPLICIT_O2_TIME_MAPPED );
         advector.AdvectVariable( time, courant_increments_per_step, true, false );
      }

    Front front;
    measureFront( model, x_inlet, 7.0, 9.5, 0.25, front.position_fine, front.width_fine );
    measureFront( model, x_inlet, 0.5, 4.0, 1.0, front.position_coarse, front.width_coarse );
    const Region<2U>&  all( model.Region("Model") );
    const csmp::Index  key( model.Database().StorageKey( "concentration" ) );
    front.minimum = front.maximum = (*all.NodesBegin())->Read( key );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         front.minimum = min( front.minimum, (*nit)->Read( key ) );
         front.maximum = max( front.maximum, (*nit)->Read( key ) );
      }
    return front;
 }

/// Gives access to the flux through boundary finite volumes and computes it a second way, from the stencil data
/// of the cells of the region alone
template<uint32_t dim>
struct BoundaryFluxProbe : public NodeCenteredFiniteVolumeTransport<dim> {
    using NodeCenteredFiniteVolumeTransport<dim>::NodeCenteredFiniteVolumeTransport;

    /// largest difference between FluxThroughBoundaryFiniteVolume() and the net outflow through the facets of the
    /// cells of the region, over the perimeter nodes of the region, relative to the largest of these fluxes
    double LargestMismatch( size_t& perimeter_nodes, size_t& perimeter_nodes_with_outside_parents )
     {
        this->UpdateProjectedVelocitiesAndFluxBalances();
        vector<double> net_outflow( this->gref_.Nodes(), 0. );
        auto data( this->STENCIL_DATA.begin() );
        for ( auto eit=this->gref_.CellsBegin(); eit!=this->gref_.CellsEnd(); ++eit, ++data )
          for ( uint32_t i{0U}; i<data->Facets(); ++i ) {
               uint32_t inside_node, outside_node;
               (*eit)->FV()->FacetEdgeNodes( i, inside_node, outside_node );
               const double flux( data->FacetNormalVelocity( i ) * data->FacetArea( i ) );
               net_outflow[ (*eit)->N(inside_node)->Idx() ]  += flux;
               net_outflow[ (*eit)->N(outside_node)->Idx() ] -= flux;
            }

        double mismatch{0.}, scale{0.};
        perimeter_nodes = perimeter_nodes_with_outside_parents = 0U;
        for ( auto nit=this->gref_.PerimeterNodesBegin(); nit!=this->gref_.NodesEnd(); ++nit ) {
             double inflow, flux_balance;
             this->FluxThroughBoundaryFiniteVolume( *nit, inflow, flux_balance );
             mismatch = max( mismatch, fabs( inflow - net_outflow[ (*nit)->Idx() ] ) );
             scale    = max( scale, fabs( net_outflow[ (*nit)->Idx() ] ) );
             ++perimeter_nodes;
             for ( uint32_t t{0U}; t<(*nit)->Parents(); ++t )
               if ( !this->gref_.Contains( (*nit)->Parent(t) ) ) {
                    ++perimeter_nodes_with_outside_parents;
                    break;
                 }
          }
        return mismatch / max( scale, numeric_limits<double>::min() );
     }
};

} // unnamed



void TransportFrontSharpening_Test::run()
 {
    FrontOnGradedTriangles();
    BoundaryFluxWithLineElements();
    BoundaryFluxOfSubRegion();
 }



void TransportFrontSharpening_Test::FrontOnGradedTriangles()
 {
    constexpr double distance{ 10. };
    auto report = [this]( Scheme scheme, const Front& f ) {
        if ( verbose_ ) cout <<"\n  "<< name(scheme) <<": front at "<< f.position_fine <<" m (fine), "<< f.position_coarse
                             <<" m (coarse); width "<< f.width_fine <<" m (fine), "<< f.width_coarse
                             <<" m (coarse); concentration "<< f.minimum <<" to "<< f.maximum << flush;
      };
    auto in_place_and_bounded = []( const Front& f ) {
        return fabs( f.position_fine - distance ) < position_tolerance && fabs( f.position_coarse - distance ) < position_tolerance
               && f.minimum > -bound_tolerance && f.maximum < 1. + bound_tolerance;
      };
    if ( verbose_ ) cout <<"\nTransportFrontSharpening_Test::FrontOnGradedTriangles: front after "<< distance <<" m";

    const Front first_order( advectFront( Scheme::IMPLICIT_O1, distance ) );
    report( Scheme::IMPLICIT_O1, first_order );
    _test( in_place_and_bounded( first_order ) );
    // numerical dispersion of the first-order scheme grows with the element size
    _test( first_order.width_coarse > 1.3 * first_order.width_fine );

    const Front second_order( advectFront( Scheme::IMPLICIT_O2, distance ) );
    report( Scheme::IMPLICIT_O2, second_order );
    _test( in_place_and_bounded( second_order ) );
    _test( second_order.width_fine   < 0.75 * first_order.width_fine );
    _test( second_order.width_coarse < 0.75 * first_order.width_coarse );

    const Front in_time( advectFront( Scheme::IMPLICIT_O2_TIME, distance ) );
    report( Scheme::IMPLICIT_O2_TIME, in_time );
    _test( in_place_and_bounded( in_time ) );
    _test( in_time.width_fine   < 0.6 * second_order.width_fine );
    _test( in_time.width_coarse < second_order.width_coarse );

    // the bijective mapping must not widen the front
    const Front mapped( advectFront( Scheme::IMPLICIT_O2_TIME_MAPPED, distance ) );
    report( Scheme::IMPLICIT_O2_TIME_MAPPED, mapped );
    _test( in_place_and_bounded( mapped ) );
    _test( mapped.width_fine   < 1.02 * in_time.width_fine );
    _test( mapped.width_coarse < 1.02 * in_time.width_coarse );

    // time steps of four Courant increments: the weighting in time must move towards Backward-Euler far enough for
    // the solution to stay bounded, see NodeCenteredFiniteVolumeTransport::LowerBoundOfTheta()
    const Front large_steps( advectFront( Scheme::IMPLICIT_O2_TIME, distance, 4. ) );
    if ( verbose_ ) cout <<"\n  with time steps of 4 Courant increments:";
    report( Scheme::IMPLICIT_O2_TIME, large_steps );
    _test( in_place_and_bounded( large_steps ) );

    const Front explicit_scheme( advectFront( Scheme::EXPLICIT_O2, distance ) );
    report( Scheme::EXPLICIT_O2, explicit_scheme );
    _test( in_place_and_bounded( explicit_scheme ) );
    _test( explicit_scheme.width_fine   < second_order.width_fine );
    _test( explicit_scheme.width_coarse < second_order.width_coarse );
    if ( verbose_ ) cout << endl;
 }



void TransportFrontSharpening_Test::BoundaryFluxWithLineElements()
 {
    // without the regions file, the line elements along the four sides are cells of the region "Model"; those
    // along the top and the bottom carry flux
    ANSYS_Model2D  model( mesh_file, variables_file, true, false );
    const double   x_inlet( establishFlowAlongX<2U>( model, PLAIN ) );
    size_t         lines{0U};
    const Region<2U>& all( model.Region("Model") );
    for ( auto eit=all.CellsBegin(); eit!=all.CellsEnd(); ++eit ) if ( (*eit)->IsLine() ) ++lines;
    _test( lines > 0U );

    {
       BoundaryFluxProbe<2U> probe( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source", false, false );
       size_t perimeter_nodes, with_outside_parents;
       const double mismatch( probe.LargestMismatch( perimeter_nodes, with_outside_parents ) );
       if ( verbose_ ) cout <<"\nTransportFrontSharpening_Test::BoundaryFluxWithLineElements: "<< lines <<" line elements, "
                            << perimeter_nodes <<" perimeter nodes, largest relative mismatch of the boundary flux "<< mismatch;
       _test( perimeter_nodes > 0U );
       _test( mismatch < 1.e-10 );
    }

    // the tracer must arrive along the top and the bottom as it does in between
    constexpr double distance{ 5. };
    ExplicitNodeCenteredFiniteVolumeTransport<2U,ExplicitStencilProcessor>
      advector( "Model", model, "porosity", "concentration", "velocity", "nodal fluid volume source", false );
    advector.AdvectVariable( distance * porosity / velocityAlongX( model ), 1., true, false );
    const csmp::Index key( model.Database().StorageKey( "concentration" ) );
    double y_min( numeric_limits<double>::max() ), y_max( -y_min );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         y_min = min( y_min, (*nit)->Coordinate()[1] );
         y_max = max( y_max, (*nit)->Coordinate()[1] );
      }
    double lowest_on_sides( numeric_limits<double>::max() ), lowest_inside( lowest_on_sides );
    for ( auto nit=all.NodesBegin(); nit!=all.NodesEnd(); ++nit ) {
         const double x( (*nit)->Coordinate()[0] - x_inlet ), y( (*nit)->Coordinate()[1] );
         if ( x < 0.25 || x > 1.5 ) continue; // well behind the front
         if ( y < y_min + 1.e-6 || y > y_max - 1.e-6 ) lowest_on_sides = min( lowest_on_sides, (*nit)->Read( key ) );
         else                                          lowest_inside   = min( lowest_inside, (*nit)->Read( key ) );
      }
    if ( verbose_ ) cout <<"; lowest concentration behind the front: "<< lowest_on_sides <<" on the top and bottom boundary, "
                         << lowest_inside <<" in between"<< endl;
    _test( lowest_inside > arrival_threshold );
    _test( lowest_on_sides > arrival_threshold );
 }



void TransportFrontSharpening_Test::BoundaryFluxOfSubRegion()
 {
    VSet<3U>       vset;
    ModelTopology  topology( create_FoldedLayerOfAnalyticElements( vset, true ) );
    Model<3U>      model( topology, vset, variables_file, true );
    for ( const char* lower_dimensional : { "FAULT", "WELL" } ) {
         model.Region(lower_dimensional).InputPropertyValue( "conductivity", makeScalar(PLAIN,1.e-25) );
         model.Region(lower_dimensional).InputPropertyValue( "porosity", makeScalar(PLAIN,1.e-5) );
      }
    establishFlowAlongX<3U>( model, PLAIN );

    // the cuboids of the three blocks; the nodes on their faces towards the hinges have pyramids as parents as well
    BoundaryFluxProbe<3U> probe( "LAYER", model, "porosity", "concentration", "velocity", "nodal fluid volume source", false, false );
    size_t perimeter_nodes, with_outside_parents;
    const double mismatch( probe.LargestMismatch( perimeter_nodes, with_outside_parents ) );
    if ( verbose_ ) cout <<"\nTransportFrontSharpening_Test::BoundaryFluxOfSubRegion: "<< perimeter_nodes <<" perimeter nodes, "
                         << with_outside_parents <<" with parents outside the region, largest relative mismatch of the boundary flux "
                         << mismatch << endl;
    _test( with_outside_parents > 0U );
    _test( mismatch < 1.e-10 );
 }

} // end csmp
