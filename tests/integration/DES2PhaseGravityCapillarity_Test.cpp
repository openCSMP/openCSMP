// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseGravityCapillarity_Test.h"

// is being tested
#include "DES2PhaseSlightlyCompressibleTransport.h"

#include "DES2PhaseTransport.h"
#include "Element.h"
#include "FlowFunctionsModule.h"
#include "Index.h"
#include "Model.h"
#include "Model1D.h"
#include "Node.h"
#include "Region.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

namespace {

const char*  variables_file{ "DES2PhaseSlightlyCompressibleTransport_Test-variables.txt" };
const double column_height{ 10. };          // m
const size_t cells{ 100 };
const double porosity{ 0.25 };
const double permeability{ 1.0e-12 };       // m2
const double viscosity_carbonic{ 1.0e-4 };  // Pa s
const double viscosity_aqueous{ 1.0e-3 };
const double density_carbonic{ 200. };      // kg/m3
const double density_aqueous{ 1000. };
const double gravity{ 9.8061 };             // m/s2
const double entry_pressure{ 2000. };       // Pa
const double courant_multiplier{ 0.3 };
const double pep_parameter{ 0.1 };

// the cases: ten time intervals each
const double segregation_interval{ 1.0e5 };  // s; a quarter of the time the column needs to segregate
const double buoyant_total_flux{ 1.0e-6 };   // m/s
const double buoyant_interval{ 1.5e4 };      // s; the front rises to about 4 m with gravity, 1.3 m without
const double capillary_interval{ 2.0e5 };    // s; the step spreads over about half the column

// tolerances; the values observed are given in brackets
const double balance_tolerance{ 1.0e-9 };          // relative change of the volume in a closed column (DES and TDS 1e-11 or less)
const double segregation_tolerance{ 0.008 };       // mean difference from the reference (0.003 to 0.005)
const double buoyant_tolerance{ 0.012 };           // (first order 0.008, second order 0.003)
const double buoyant_front_tolerance{ 0.4 };       // m (first order 0.3, second order 0)
const double buoyant_volume_tolerance{ 0.08 };     // volume in place relative to the reference (first order 0.06, second order 0.001):
                                                   // with gravity the inflow depends on the saturation of the node next to the inlet
const double capillary_tolerance{ 0.004 };         // (0.0015 to 0.0023)
const bool   verbose{ DES2PhaseGravityCapillarity_Test::verbose_ };

void note( const char* what, double value )
 {
    if ( verbose ) cout <<"\n   [DES2PhaseGravityCapillarity_Test] "<< what <<" = "<< value << flush;
 }

enum Stepping { DES, TDS };

typedef DES2PhaseSlightlyCompressibleTransport<1U,FlowFunctionsModule1>  Transport;

/// what a case consists of
struct Case {
    bool    with_gravity = false, with_capillarity = false;
    double  total_flux = 0.;                     ///< q, m/s, positive upwards
    function<double(double)>  initial_sn;        ///< saturation of the carbonic phase as a function of height
    bool    inject_at_bottom = false;            ///< fixed saturation inlet_sn at x = 0
    double  inlet_sn = 0.;
};

/// saturation of the carbonic phase at the nodes, bottom to top
typedef vector<double> Profile;


/**
    The column as a CSMP model with the transport scheme under test.
*/
class Column {
  public:
    explicit Column( const Case& c ) : case_( c )
     {
        model_.reset( new Model1D<1U>( "DES2PhaseColumn", variables_file, column_height, cells ) );
        const pair<const char*,double> properties[] = {
            { "permeability", permeability },            { "vertical permeability", permeability },
            { "porosity", porosity },                    { "thickness", 1. },
            { "fluid volume source", 0. },               { "nodal fluid volume source", 0. },
            { "fluid pressure", 0. },
            { "saturation carbonic phase", 0. },         { "saturation aqueous phase", 1. },
            { "viscosity carbonic phase", viscosity_carbonic },  { "viscosity aqueous phase", viscosity_aqueous },
            { "density carbonic phase", density_carbonic },      { "density aqueous phase", density_aqueous },
            { "residual saturation aqueous phase", 0. }, { "residual saturation carbonic phase", 0. },
            { "brooks corey parameter", 3. },            { "entry pressure", entry_pressure },
            { "acceleration gravity", gravity } };
        for ( const auto& property : properties ) model_->InputPropertyValue( property.first, makeScalar(PLAIN,property.second) );

        auto& database( model_->Database() );
        sn_key_   = database.StorageKey("saturation carbonic phase");
        sw_key_   = database.StorageKey("saturation aqueous phase");
        p_key_    = database.StorageKey("fluid pressure");
        mob_key_  = database.StorageKey("total mobility permeability product");
        gt_key_   = database.StorageKey("gravity term");

        Region<1U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) nodes_.push_back( *nit );
        sort( nodes_.begin(), nodes_.end(), []( const Node<1U>* a, const Node<1U>* b ) { return a->Coordinate()[0] < b->Coordinate()[0]; } );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) elements_.push_back( *eit );
        sort( elements_.begin(), elements_.end(), []( const Element<1U>* a, const Element<1U>* b ) {
                  return a->N(0)->Coordinate()[0] + a->N(1)->Coordinate()[0] < b->N(0)->Coordinate()[0] + b->N(1)->Coordinate()[0]; } );

        for ( Node<1U>* node : nodes_ ) {
             const double sn{ case_.initial_sn( node->Coordinate()[0] ) };
             node->Store( sn_key_, makeScalar( PLAIN, sn ) );
             node->Store( sw_key_, makeScalar( PLAIN, 1. - sn ) );
          }
        if ( case_.inject_at_bottom ) {
             nodes_.front()->Store( sn_key_, makeScalar( DIRICH, case_.inlet_sn ) );
             nodes_.front()->Store( sw_key_, makeScalar( DIRICH, 1. - case_.inlet_sn ) );
          }
        flow_functions_.reset( new FlowFunctionsModule1<1U>( database, gravity ) );
     }

    /// runs 'intervals' time intervals; mobilities, gravity term and pressure are updated at the start of each
    Profile Run( Stepping stepping, bool second_order_in_space, size_t intervals, double interval )
     {
        UpdateFlowProperties();
        Transport transport( *model_, "Model", case_.with_gravity, case_.with_capillarity, courant_multiplier, pep_parameter, 1.,
                             false, second_order_in_space, *flow_functions_ );
        double time{0.};
        // with DES the stored saturations lag behind the model time; mobilities are computed from those at the model time
        if ( stepping == DES ) saturation_now_ = [&transport,&time]( const Node<1U>* node ) { return transport.SynchronizedSaturation( node, time ); };
        for ( size_t i{0}; i<intervals; ++i ) {
             UpdateFlowProperties();
             if ( stepping == DES ) transport.AdvectVariable_DES( interval, time + interval, 1 );
             else                   transport.AdvectVariable_TDS( interval, 1 );
             time += interval;
          }
        Profile profile;
        for ( const Node<1U>* node : nodes_ ) profile.push_back( saturation_now_( node ) );
        saturation_now_ = [this]( const Node<1U>* node ) { return node->Read( sn_key_ ); };
        return profile;
     }

    Element<1U>*  AnElement() const { return elements_.front(); }
    FlowFunctionsModule1<1U>&  FlowFunctions() const { return *flow_functions_; }

  private:
    /// 'total mobility permeability product' and 'gravity term' of the elements, then nodal pressures that give
    /// every element the total velocity q
    void UpdateFlowProperties()
     {
        for ( Node<1U>* node : nodes_ )
          if ( node->Status( sw_key_ ) != DIRICH )
            node->Store( sw_key_, makeScalar( node->Status( sw_key_ ), 1. - node->Read( sn_key_ ) ) );
        double pressure{ 1.0e7 };
        nodes_.front()->Store( p_key_, makeScalar( PLAIN, pressure ) );
        for ( size_t e{0}; e<elements_.size(); ++e ) {
             Element<1U>* const element( elements_[e] );
             const double sw{ 1. - 0.5 * ( saturation_now_( element->N(0) ) + saturation_now_( element->N(1) ) ) };
             const double lw{ flow_functions_->krw_at( element, sw ) / viscosity_aqueous };
             const double ln{ flow_functions_->krn_at( element, sw ) / viscosity_carbonic };
             const double mobility{ permeability * ( lw + ln ) };  // thickness = 1
             element->Store( mob_key_, makeScalar( PLAIN, mobility ) );
             double gravity_term{0.};
             if ( case_.with_gravity ) gravity_term = -gravity * permeability * ( lw * density_aqueous + ln * density_carbonic );
             VectorVariable<1U> term( PLAIN, gravity_term );
             element->Store( gt_key_, term );
             const double h{ nodes_[e+1]->Coordinate()[0] - nodes_[e]->Coordinate()[0] };
             pressure += ( gravity_term - case_.total_flux ) * h / mobility;
             nodes_[e+1]->Store( p_key_, makeScalar( PLAIN, pressure ) );
          }
     }

    Case                                    case_;
    unique_ptr<Model<1U> >                  model_;
    unique_ptr<FlowFunctionsModule1<1U> >   flow_functions_;
    vector<Node<1U>*>                       nodes_;
    vector<Element<1U>*>                    elements_;
    function<double(const Node<1U>*)>       saturation_now_ = [this]( const Node<1U>* node ) { return node->Read( sn_key_ ); };
    Index  sn_key_, sw_key_, p_key_, mob_key_, gt_key_;
};


/**
    Independent reference solution: node-centred finite volumes on a line, explicit in time, written from the
    fractional-flow form of the phase velocities; mesh 'refinement' times finer than that of the column.
    @return the saturation of the carbonic phase at the nodes of the column (every 'refinement'-th node)
*/
Profile reference( const Case& c, const Column& column, double time, size_t refinement=4 )
 {
    Element<1U>* const element( column.AnElement() );
    FlowFunctionsModule1<1U>& ff( column.FlowFunctions() );
    const size_t n{ cells * refinement };
    const double h{ column_height / static_cast<double>(n) };
    vector<double> sn( n+1 );
    for ( size_t i{0}; i<=n; ++i ) sn[i] = c.initial_sn( static_cast<double>(i) * h );
    if ( c.inject_at_bottom ) sn[0] = c.inlet_sn;

    const double buoyancy{ c.with_gravity ? permeability * ( density_aqueous - density_carbonic ) * gravity : 0. }; // m2/(Pa s) * Pa/m
    const auto lambda_w = [&]( double s ) { return ff.krw_at( element, 1.-s ) / viscosity_aqueous; };
    const auto lambda_n = [&]( double s ) { return ff.krn_at( element, 1.-s ) / viscosity_carbonic; };

    // flux of the carbonic phase from the node below (a) to the node above (b), m/s
    const auto flux = [&]( double sa, double sb ) {
         const double s_face{ 0.5 * ( sa + sb ) };
         // counter-current drive: buoyancy less the capillary pressure gradient, d pc / dx = dpc/dsw * d sw / dx
         double drive{ buoyancy };
         if ( c.with_capillarity ) drive -= permeability * ff.dpcds_at( element, 1.-s_face ) * ( ( 1.-sb ) - ( 1.-sa ) ) / h;
         // each phase takes its mobility from upstream of its own velocity
         const double vn_direction{ c.total_flux + lambda_w( s_face ) * drive };
         const double vw_direction{ c.total_flux - lambda_n( s_face ) * drive };
         const double ln{ lambda_n( vn_direction >= 0. ? sa : sb ) };
         const double lw{ lambda_w( vw_direction >= 0. ? sa : sb ) };
         if ( ln + lw == 0. ) return 0.;
         return ( ln * c.total_flux + ln * lw * drive ) / ( ln + lw );
      };

    // time step: a twentieth of what the fastest possible wave and the strongest spreading allow
    double fastest{ 1.0e-300 };
    for ( double s{0.005}; s<1.; s+=0.005 ) {
         const double ds{ 1.0e-4 };
         const auto f = [&]( double x ) { const double ln{ lambda_n(x) }, lw{ lambda_w(x) }; return ( ln * fabs(c.total_flux) + ln * lw * buoyancy ) / ( ln + lw ); };
         fastest = max( fastest, fabs( f(s+ds) - f(s-ds) ) / ( 2.*ds ) );
         if ( c.with_capillarity ) {
              const double ln{ lambda_n(s) }, lw{ lambda_w(s) };
              fastest = max( fastest, 2. * ln * lw / ( ln + lw ) * permeability * fabs( ff.dpcds_at( element, 1.-s ) ) / h );
           }
      }
    const double dt_stable{ porosity * h / fastest };
    const size_t steps{ static_cast<size_t>( ceil( time / ( 0.05 * dt_stable ) ) ) };
    const double dt{ time / static_cast<double>(steps) };

    vector<double> f( n );
    for ( size_t step{0}; step<steps; ++step ) {
         for ( size_t i{0}; i<n; ++i ) f[i] = flux( sn[i], sn[i+1] );
         // closed ends, except where the total flux carries the phases across them: inflow at the fixed saturation
         // of the bottom node, outflow at the fractional flow of the top node
         const double ln_top{ lambda_n( sn[n] ) }, lw_top{ lambda_w( sn[n] ) };
         const double out_top{ c.total_flux * ln_top / ( ln_top + lw_top ) };
         for ( size_t i{1}; i<n; ++i ) sn[i] += dt * ( f[i-1] - f[i] ) / ( porosity * h );
         sn[n] += dt * ( f[n-1] - out_top ) / ( porosity * 0.5 * h );
         if ( !c.inject_at_bottom ) sn[0] += dt * ( 0. - f[0] ) / ( porosity * 0.5 * h );
         for ( double& s : sn ) s = min( 1., max( 0., s ) );
      }
    Profile profile;
    for ( size_t i{0}; i<=n; i+=refinement ) profile.push_back( sn[i] );
    return profile;
 }

/// volume of the carbonic phase per unit cross-section; half finite volumes at the two ends
double inPlace( const Profile& profile )
 {
    const double h{ column_height / static_cast<double>( profile.size()-1 ) };
    double sum{0.};
    for ( size_t i{0}; i<profile.size(); ++i ) sum += porosity * profile[i] * ( ( i == 0 || i+1 == profile.size() ) ? 0.5 : 1. ) * h;
    return sum;
 }

double meanDifference( const Profile& a, const Profile& b )
 {
    double sum{0.};
    for ( size_t i{0}; i<a.size(); ++i ) sum += fabs( a[i] - b[i] );
    return sum / static_cast<double>( a.size() );
 }

double lowest( const Profile& p )  { return *min_element( p.begin(), p.end() ); }
double highest( const Profile& p ) { return *max_element( p.begin(), p.end() ); }

/// height of the highest node with a saturation above the threshold
double frontHeight( const Profile& p, double threshold )
 {
    const double h{ column_height / static_cast<double>( p.size()-1 ) };
    for ( size_t i{p.size()}; i-- > 0; ) if ( p[i] > threshold ) return static_cast<double>(i) * h;
    return 0.;
 }

const char* name( Stepping stepping, bool second_order )
 {
    if ( stepping == DES ) return second_order ? "DES, second order" : "DES, first order";
    return second_order ? "TDS, second order" : "TDS, first order";
 }

} // anonymous namespace




void DES2PhaseGravityCapillarity_Test::run()
 {
    Test_Segregation();
    Test_BuoyantFlow();
    Test_CapillarySpreading();
 }




/**
    Closed column with a uniform saturation of 0.5: gas collects at the top, water at the bottom, without any
    total flow.
*/
void DES2PhaseGravityCapillarity_Test::Test_Segregation()
 {
    Case c;
    c.with_gravity = true;
    c.initial_sn = []( double ) { return 0.5; };
    const size_t intervals{ 10 };
    const double interval{ segregation_interval };
    const double volume_at_start{ porosity * 0.5 * column_height };

    Profile solution;
    for ( const bool second_order : { false, true } )
      for ( const Stepping stepping : { DES, TDS } ) {
           Column column( c );
           if ( solution.empty() ) solution = reference( c, column, static_cast<double>(intervals) * interval );
           const Profile profile( column.Run( stepping, second_order, intervals, interval ) );
           if ( verbose ) cout <<"\n   [DES2PhaseGravityCapillarity_Test] segregation, "<< name( stepping, second_order ) << flush;
           note( "   lowest saturation", lowest( profile ) );
           note( "   highest saturation", highest( profile ) );
           note( "   relative change of the volume of the carbonic phase", inPlace( profile ) / volume_at_start - 1. );
           note( "   mean difference from the reference solution", meanDifference( profile, solution ) );
           _test( lowest( profile ) >= -1.0e-9 && highest( profile ) <= 1. + 1.0e-9 );
           _test( fabs( inPlace( profile ) / volume_at_start - 1. ) < balance_tolerance );
           _test( meanDifference( profile, solution ) < segregation_tolerance );
           // gas has risen: more of it in the upper half than in the lower half
           double lower{0.}, upper{0.};
           for ( size_t i{0}; i<profile.size(); ++i ) ( i < profile.size()/2 ? lower : upper ) += profile[i];
           _test( upper > 1.2 * lower );
        }
    note( "reference: lowest", lowest( solution ) );
    note( "reference: highest", highest( solution ) );
 }




/**
    Gas injected at the bottom of a water-filled column with a total flux upwards. Buoyancy and pressure-driven
    flow act in the same direction, and the front is faster than without gravity.
*/
void DES2PhaseGravityCapillarity_Test::Test_BuoyantFlow()
 {
    Case c;
    c.with_gravity = true;
    c.total_flux = buoyant_total_flux;
    c.initial_sn = []( double ) { return 0.; };
    c.inject_at_bottom = true;
    c.inlet_sn = 0.8;
    Case without_gravity( c );
    without_gravity.with_gravity = false;
    const size_t intervals{ 10 };
    const double interval{ buoyant_interval };
    const double time{ static_cast<double>(intervals) * interval };

    Profile solution, solution_without_gravity;
    for ( const bool second_order : { false, true } )
      for ( const Stepping stepping : { DES, TDS } ) {
           Column column( c ), other( without_gravity );
           if ( solution.empty() ) {
                solution = reference( c, column, time );
                solution_without_gravity = reference( without_gravity, other, time );
             }
           const Profile profile( column.Run( stepping, second_order, intervals, interval ) );
           const Profile slower( other.Run( stepping, second_order, intervals, interval ) );
           if ( verbose ) cout <<"\n   [DES2PhaseGravityCapillarity_Test] buoyant flow, "<< name( stepping, second_order ) << flush;
           note( "   highest saturation", highest( profile ) );
           note( "   highest saturation, reference", highest( solution ) );
           note( "   front height with gravity", frontHeight( profile, 0.05 ) );
           note( "   front height with gravity, reference", frontHeight( solution, 0.05 ) );
           note( "   front height without gravity", frontHeight( slower, 0.05 ) );
           note( "   front height without gravity, reference", frontHeight( solution_without_gravity, 0.05 ) );
           note( "   relative difference of the volume of the carbonic phase from the reference", inPlace( profile ) / inPlace( solution ) - 1. );
           note( "   mean difference from the reference solution", meanDifference( profile, solution ) );
           // with buoyancy the saturation behind the front settles below the injected value or above it, depending on
           // the flux; it must not exceed what the reference solution reaches
           _test( lowest( profile ) >= -1.0e-9 && highest( profile ) <= highest( solution ) + 0.02 );
           _test( frontHeight( profile, 0.05 ) > frontHeight( slower, 0.05 ) + 0.5 );
           _test( fabs( frontHeight( profile, 0.05 ) - frontHeight( solution, 0.05 ) ) <= buoyant_front_tolerance );
           _test( fabs( inPlace( profile ) / inPlace( solution ) - 1. ) < buoyant_volume_tolerance );
           _test( meanDifference( profile, solution ) < buoyant_tolerance );
        }
 }




/**
    A step in saturation, from 0.7 in the lower half to 0.3 in the upper half, spreads by capillarity alone.
*/
void DES2PhaseGravityCapillarity_Test::Test_CapillarySpreading()
 {
    Case c;
    c.with_capillarity = true;
    c.initial_sn = []( double x ) { return x < 0.5 * column_height ? 0.7 : 0.3; };
    const size_t intervals{ 10 };
    const double interval{ capillary_interval };
    Profile initial;
    for ( size_t i{0}; i<=cells; ++i ) initial.push_back( c.initial_sn( static_cast<double>(i) * column_height / static_cast<double>(cells) ) );
    const double volume_at_start{ inPlace( initial ) };

    Profile solution;
    for ( const bool second_order : { false, true } )
      for ( const Stepping stepping : { DES, TDS } ) {
           Column column( c );
           if ( solution.empty() ) solution = reference( c, column, static_cast<double>(intervals) * interval );
           const Profile profile( column.Run( stepping, second_order, intervals, interval ) );
           if ( verbose ) cout <<"\n   [DES2PhaseGravityCapillarity_Test] capillary spreading, "<< name( stepping, second_order ) << flush;
           note( "   lowest saturation", lowest( profile ) );
           note( "   highest saturation", highest( profile ) );
           note( "   relative change of the volume of the carbonic phase", inPlace( profile ) / volume_at_start - 1. );
           note( "   mean difference from the reference solution", meanDifference( profile, solution ) );
           // width of the transition zone: nodes that have left the two initial values
           size_t changed{0};
           for ( const double s : profile ) if ( s > 0.31 && s < 0.69 ) ++changed;
           note( "   nodes in the transition zone", static_cast<double>(changed) );
           _test( lowest( profile ) >= 0.3 - 1.0e-9 && highest( profile ) <= 0.7 + 1.0e-9 );
           _test( fabs( inPlace( profile ) / volume_at_start - 1. ) < balance_tolerance );
           _test( meanDifference( profile, solution ) < capillary_tolerance );
           _test( changed >= 5 );
        }
    size_t changed{0};
    for ( const double s : solution ) if ( s > 0.31 && s < 0.69 ) ++changed;
    note( "reference: nodes in the transition zone", static_cast<double>(changed) );
 }

} // end csmp
