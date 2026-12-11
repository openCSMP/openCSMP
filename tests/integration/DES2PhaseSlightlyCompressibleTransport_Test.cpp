// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseSlightlyCompressibleTransport_Test.h"

// is being tested
#include "DES2PhaseSlightlyCompressibleTransport.h"

#include "DES2PhaseTransport.h"
#include "FlowFunctionsModule.h"
#include "Model.h"
#include "Model1D.h"
#include "Region.h"
#include "Node.h"
#include "Element.h"
#include "Index.h"
#include "Exception.h"
#include "VSet.h"
#include "vsetMakers.h"
#include "LinearSolver.h" // includes the headers of all solvers that the library was configured with
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

namespace {

const char*  variables_file{ "DES2PhaseSlightlyCompressibleTransport_Test-variables.txt" };
const double model_length{ 100. };          // m
const double porosity{ 0.25 };
const double permeability{ 1.0e-12 };       // m2
const double viscosity_carbonic{ 0.5e-3 };  // Pa s
const double viscosity_aqueous{ 1.0e-3 };
const double inlet_pressure{ 2.0e6 };       // Pa; the outlet is at zero
const double inlet_saturation{ 0.9 };       // of the carbonic phase
const double courant_multiplier{ 0.3 };     // as suggested in the example programs
const double pep_parameter{ 0.1 };
const bool   verbose{ DES2PhaseSlightlyCompressibleTransport_Test::verbose_ };

void note( const char* what, double value )
 {
    if ( verbose ) cout <<"\n   [DES2PhaseSlightlyCompressibleTransport_Test] "<< what <<" = "<< value << flush;
 }

enum Stepping { DES, TDS };

/// saturation of the carbonic phase along x: ( x, mean over the nodes at this x ), and the spread across the flow
struct Profile {
    vector<pair<double,double> >  values;
    double  spread = 0.;           ///< largest difference between nodes with the same x
    double  injected = 0.;         ///< volume per unit cross-section, from the flow rates at the start of the intervals
    double  in_place = 0.;         ///< volume of the carbonic phase per unit cross-section
    double  spacing = 0.;          ///< of the nodes along x
};

/**
    The displacement problem on a line (dim = 1) or on a square of quadrilaterals (dim = 2), with the flow along x.
*/
template<uint32_t dim>
class Displacement {
  public:
    Displacement( size_t cells_along_x, double pressure_difference=inlet_pressure )
      : n_( cells_along_x )
     {
        if constexpr ( dim == 1U ) {
             model_.reset( new Model1D<1U>( "DES2PhaseLine", variables_file, model_length, n_ ) );
          }
        else {
             create_Square_VSet( vset_, n_, model_length, false );
             model_.reset( new Model<dim>( vset_, variables_file ) );
          }
        const pair<const char*,double> properties[] = {
            { "permeability", permeability },            { "vertical permeability", permeability },
            { "porosity", porosity },                    { "thickness", 1. },
            { "fluid volume source", 0. },               { "nodal fluid volume source", 0. },
            { "fluid pressure", 0. },
            { "saturation carbonic phase", 0. },         { "saturation aqueous phase", 1. },
            { "viscosity carbonic phase", viscosity_carbonic },  { "viscosity aqueous phase", viscosity_aqueous },
            { "density carbonic phase", 600. },          { "density aqueous phase", 1000. },
            { "residual saturation aqueous phase", 0. }, { "residual saturation carbonic phase", 0. },
            { "brooks corey parameter", 3. },            { "entry pressure", 300. },
            { "acceleration gravity", 9.8061 } };
        for ( const auto& property : properties ) model_->InputPropertyValue( property.first, makeScalar(PLAIN,property.second) );

        auto& database( model_->Database() );
        sn_key_   = database.StorageKey("saturation carbonic phase");
        sw_key_   = database.StorageKey("saturation aqueous phase");
        p_key_    = database.StorageKey("fluid pressure");
        mob_key_  = database.StorageKey("total mobility permeability product");
        k_key_    = database.StorageKey("permeability");

        // inlet at x = 0: pressure and saturation; outlet at x = L: pressure, and the saturation of the initial state
        Region<dim>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0] };
             if ( x < 1.0e-9 ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,pressure_difference) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.-inlet_saturation) );
               }
             else if ( x > model_length - 1.0e-9 ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,0.) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,0.) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.) );
               }
          }
        flow_functions_.reset( new FlowFunctionsModule1<dim>( database, model_->Read( database.StorageKey("acceleration gravity") ) ) );
     }

    /// fractional flow of the carbonic phase at the saturation sn of that phase
    double FractionalFlow( double sn ) const
     {
        Element<dim>* const element{ *model_->Region("Model").CellsBegin() }; // the flow functions take a non-const pointer
        const double carbonic{ flow_functions_->krn_at( element, 1.-sn ) / viscosity_carbonic };
        const double aqueous{  flow_functions_->krw_at( element, 1.-sn ) / viscosity_aqueous };
        return carbonic / ( carbonic + aqueous );
     }

    /**
        Runs the displacement over 'intervals' time intervals of the given length. Each interval starts with an
        update of the mobilities and of the pressure, as in DES2PhaseSlightlyCompressibleFlow_Example.
    */
    Profile Run( Stepping stepping, bool second_order_in_space, size_t intervals, double interval, size_t threads=1,
                 bool switch_to_second_order=false )
     {
        Region<dim>& domain( model_->Region("Model") );
        UpdateMobilities();
        SolvePressure();
        const bool with_gravity{ false }, with_capillarity{ false }, tensor_permeability{ false };
        unique_ptr<DES2PhaseTransport<dim,FlowFunctionsModule1> > transport(
            new DES2PhaseSlightlyCompressibleTransport<dim,FlowFunctionsModule1>( *model_, "Model", with_gravity, with_capillarity,
                                                                                  courant_multiplier, pep_parameter, 1.,
                                                                                  tensor_permeability, second_order_in_space,
                                                                                  *flow_functions_ ) );
        if ( switch_to_second_order )
          static_cast<DES2PhaseSlightlyCompressibleTransport<dim,FlowFunctionsModule1>*>( transport.get() )->SetSecondOrderInSpace( true );
        Profile result;
        double time{0.};
        for ( size_t i{0}; i<intervals; ++i ) {
             UpdateMobilities();
             SolvePressure();
             result.injected += FlowRate() * interval;
             if ( stepping == DES ) transport->AdvectVariable_DES( interval, time + interval, threads );
             else                   transport->AdvectVariable_TDS( interval, threads );
             time += interval;
          }

        // profile along x. With DES every finite volume has its own time and the stored saturation is that of
        // its last update, so the saturations are taken at the model time, see SynchronizedSaturation().
        const auto* const scheme( static_cast<const DES2PhaseSlightlyCompressibleTransport<dim,FlowFunctionsModule1>*>( transport.get() ) );
        map<long,vector<double> > columns;
        const double spacing{ model_length / static_cast<double>(n_) };
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          columns[ lround( (*nit)->Coordinate()[0] / spacing ) ].push_back(
              stepping == DES ? scheme->SynchronizedSaturation( *nit, time ) : (*nit)->Read( sn_key_ ) );
        for ( const auto& column : columns ) {
             double sum{0.};
             for ( const double value : column.second ) sum += value;
             result.values.emplace_back( static_cast<double>(column.first) * spacing, sum / static_cast<double>( column.second.size() ) );
             result.spread = max( result.spread, *max_element( column.second.begin(), column.second.end() )
                                                 - *min_element( column.second.begin(), column.second.end() ) );
          }
        result.spacing = spacing;
        for ( size_t i{0}; i<result.values.size(); ++i ) // node-centred finite volumes; half ones at the two ends
          result.in_place += porosity * result.values[i].second * ( ( i == 0 || i+1 == result.values.size() ) ? 0.5 : 1. ) * spacing;
        return result;
     }

  private:
    /// 'saturation aqueous phase' at the nodes and 'total mobility permeability product' of the elements
    void UpdateMobilities()
     {
        Region<dim>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( sw_key_ ) != DIRICH )
            (*nit)->Store( sw_key_, makeScalar( (*nit)->Status( sw_key_ ), 1. - (*nit)->Read( sn_key_ ) ) );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             double sw{0.};
             for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) sw += (*eit)->N(i)->Read( sw_key_ );
             sw /= static_cast<double>( (*eit)->Nodes() );
             const double mobility{ flow_functions_->krw_at( *eit, sw ) / viscosity_aqueous
                                    + flow_functions_->krn_at( *eit, sw ) / viscosity_carbonic };
             (*eit)->Store( mob_key_, makeScalar( PLAIN, (*eit)->Read( k_key_ ) * mobility ) ); // thickness = 1
          }
     }

    void SolvePressure()
     {
        EigenSolver  solver; // direct solve
        PDE_Integrator<dim,Element>       pressure( solver );
        NumIntegral_dNT_lhsop_dN_dV<dim>  conductance( model_->Database(), "total mobility permeability product", "fluid pressure", "fluid pressure" );
        NumIntegral_NT_rhsop_N_dV<dim>    source( model_->Database(), "fluid volume source", "fluid pressure" );
        pressure.Add( &conductance );
        pressure.Add( &source );
        model_->Apply( pressure );
     }

    /// volumetric flow rate per unit cross-section; in the incompressible 1D problem it is the same in all elements
    double FlowRate() const
     {
        if constexpr ( dim == 1U ) {
             const Region<dim>& domain( model_->Region("Model") );
             double lowest{ numeric_limits<double>::max() }, highest{0.};
             for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
                  const double rate{ (*eit)->Read( mob_key_ ) * fabs( (*eit)->N(0)->Read( p_key_ ) - (*eit)->N(1)->Read( p_key_ ) )
                                     / fabs( (*eit)->N(1)->Coordinate()[0] - (*eit)->N(0)->Coordinate()[0] ) };
                  lowest  = min( lowest,  rate );
                  highest = max( highest, rate );
               }
             return 0.5 * ( lowest + highest );
          }
        else return 0.; // not evaluated
     }

    const size_t                             n_;
    VSet<dim>                                vset_;
    unique_ptr<Model<dim> >                  model_;
    unique_ptr<FlowFunctionsModule1<dim> >   flow_functions_;
    Index  sn_key_, sw_key_, p_key_, mob_key_, k_key_;
};


/// Buckley-Leverett solution for the injection of the carbonic phase at inlet_saturation into a model without it
class BuckleyLeverett {
  public:
    explicit BuckleyLeverett( const function<double(double)>& fractional_flow ) : f_( fractional_flow )
     {
        // Welge tangent from the initial state ( 0, f(0) = 0 )
        for ( double s{0.001}; s<=inlet_saturation; s+=1.0e-4 )
          if ( f_(s) / s > shock_speed_ ) { shock_speed_ = f_(s) / s;  shock_saturation_ = s; }
     }
    double ShockSaturation() const { return shock_saturation_; }
    /// position of the shock after the injection of the volume Q per unit cross-section
    double ShockPosition( double injected ) const { return injected / porosity * shock_speed_; }
    /// saturation at the position x
    double Saturation( double x, double injected ) const
     {
        if ( x >= ShockPosition( injected ) ) return 0.;
        if ( x <= injected / porosity * Derivative( inlet_saturation ) ) return inlet_saturation;
        double low{ shock_saturation_ }, high{ inlet_saturation }; // f' decreases from the shock to the inlet saturation
        for ( int i{0}; i<60; ++i ) {
             const double mid{ 0.5 * ( low + high ) };
             if ( injected / porosity * Derivative( mid ) > x ) low = mid;
             else                                               high = mid;
          }
        return 0.5 * ( low + high );
     }
    /// mean deviation of the profile from the reference solution, over the model length
    double Error( const Profile& profile ) const
     {
        double sum{0.};
        for ( size_t i{1}; i+1<profile.values.size(); ++i )
          sum += fabs( profile.values[i].second - Saturation( profile.values[i].first, profile.injected ) ) * profile.spacing;
        return sum / model_length;
     }
  private:
    double Derivative( double s ) const { const double d{ 1.0e-5 };  return ( f_( s + d ) - f_( s - d ) ) / ( 2. * d ); }
    function<double(double)>  f_;
    double  shock_speed_ = 0., shock_saturation_ = 0.;
};

/// position of the first node, coming from the inlet, with a saturation below half the shock saturation
double frontPosition( const Profile& profile, double shock_saturation )
 {
    for ( const auto& value : profile.values )
      if ( value.second < 0.5 * shock_saturation ) return value.first;
    return model_length;
 }

size_t nonMonotonicNodes( const Profile& profile )
 {
    size_t count{0};
    for ( size_t i{1}; i<profile.values.size(); ++i )
      if ( profile.values[i].second > profile.values[i-1].second + 1.0e-12 ) ++count;
    return count;
 }

double difference( const Profile& a, const Profile& b )
 {
    double sum{0.};
    for ( size_t i{0}; i<a.values.size(); ++i ) sum += fabs( a.values[i].second - b.values[i].second ) * a.spacing;
    return sum / model_length;
 }

// 40 intervals of 20000 s: the front gets to about 80% of the model length
const size_t standard_intervals{ 40 };
const double standard_interval{ 2.0e4 };

} // anonymous namespace



void DES2PhaseSlightlyCompressibleTransport_Test::run()
 {
    Test_BuckleyLeverett();
    Test_MeshRefinement();
    Test_PressureUpdateInterval();
    Test_NoFlow();
    Test_2D();
    Test_SecondOrderInSpace();
    Test_Multithreading();
 }



/// bounds, monotonicity, balance, shock position and rarefaction for DES and TDS; agreement between the two
void DES2PhaseSlightlyCompressibleTransport_Test::Test_BuckleyLeverett()
 {
    const size_t cells{ 100 };
    Profile profiles[2];
    for ( const Stepping stepping : { DES, TDS } )
      {
         Displacement<1U> displacement( cells );
         const BuckleyLeverett reference( [&displacement]( double s ) { return displacement.FractionalFlow(s); } );
         const Profile profile( displacement.Run( stepping, false, standard_intervals, standard_interval ) );
         profiles[stepping] = profile;

         // the flow functions give a shock at a saturation of about one half
         _test( reference.ShockSaturation() > 0.4 && reference.ShockSaturation() < 0.65 );
         _test( fabs( displacement.FractionalFlow( inlet_saturation ) - 1. ) < 1.0e-3 );

         // 1. bounds and monotonicity
         for ( const auto& value : profile.values ) _test( value.second >= -1.0e-12 && value.second <= inlet_saturation + 1.0e-12 );
         _test( nonMonotonicNodes( profile ) == 0 );

         // 2. balance: what is in place has been injected
         const double injected_carbonic{ profile.injected * displacement.FractionalFlow( inlet_saturation ) };
         note( stepping == DES ? "DES: ( in place - injected ) / injected" : "TDS: ( in place - injected ) / injected",
               ( profile.in_place - injected_carbonic ) / injected_carbonic );
         _test( fabs( profile.in_place - injected_carbonic ) < 0.02 * injected_carbonic );

         // 3. shock position
         const double front{ frontPosition( profile, reference.ShockSaturation() ) };
         note( "   shock position, reference", reference.ShockPosition( profile.injected ) );
         note( "   shock position, computed", front );
         _test( front > 0.7 * model_length && front < 0.95 * model_length );  // the run is long enough, and the front still inside
         _test( fabs( front - reference.ShockPosition( profile.injected ) ) <= 3. * profile.spacing );

         // 4. whole profile: rarefaction behind the shock, nothing ahead of it
         note( "   mean deviation from the Buckley-Leverett solution", reference.Error( profile ) );
         _test( reference.Error( profile ) < ( stepping == DES ? 0.012 : 0.015 ) );
      }

    // 5. asynchronous and synchronous time stepping give the same solution
    note( "mean difference between DES and TDS", difference( profiles[DES], profiles[TDS] ) );
    _test( difference( profiles[DES], profiles[TDS] ) < 0.002 );
 }



/// the deviation from the reference solution decreases with mesh refinement
void DES2PhaseSlightlyCompressibleTransport_Test::Test_MeshRefinement()
 {
    vector<double> errors;
    for ( const size_t cells : { 50U, 100U, 200U } )
      {
         Displacement<1U> displacement( cells );
         const BuckleyLeverett reference( [&displacement]( double s ) { return displacement.FractionalFlow(s); } );
         const Profile profile( displacement.Run( DES, false, standard_intervals, standard_interval ) );
         errors.push_back( reference.Error( profile ) );
         _test( nonMonotonicNodes( profile ) == 0 );
      }
    note( "mean deviation, 50 cells", errors[0] );
    note( "mean deviation, 100 cells", errors[1] );
    note( "mean deviation, 200 cells", errors[2] );
    _test( errors[1] < 0.6 * errors[0] );
    _test( errors[2] < errors[1] );
 }



/// four times as many pressure updates over the same time
void DES2PhaseSlightlyCompressibleTransport_Test::Test_PressureUpdateInterval()
 {
    Displacement<1U> coarse( 100 ), fine( 100 );
    const BuckleyLeverett reference( [&coarse]( double s ) { return coarse.FractionalFlow(s); } );
    const Profile a( coarse.Run( DES, false, standard_intervals, standard_interval ) );
    const Profile b( fine.Run( DES, false, 4*standard_intervals, 0.25*standard_interval ) );
    note( "pressure updates: mean difference between 40 and 160 intervals", difference( a, b ) );
    note( "   injected volume, 40 intervals", a.injected );
    note( "   injected volume, 160 intervals", b.injected );
    _test( difference( a, b ) < 0.006 );
    _test( fabs( a.injected - b.injected ) < 0.01 * b.injected );
    // The time increment follows the speed of the saturation wave, so that the front advances at a Courant number
    // of courant_multiplier and is smeared a little more than at the higher Courant numbers used before.
    _test( reference.Error( b ) < 0.015 );
 }



/// no pressure difference: nothing moves
void DES2PhaseSlightlyCompressibleTransport_Test::Test_NoFlow()
 {
    for ( const Stepping stepping : { DES, TDS } )
      {
         Displacement<1U> displacement( 20, 0. );
         const Profile profile( displacement.Run( stepping, false, 3, standard_interval ) );
         _test( profile.values.size() == 21 );
         _equal( profile.values.front().second, inlet_saturation, 0. ); // fixed value at the inlet
         for ( size_t i{1}; i<profile.values.size(); ++i ) _equal( profile.values[i].second, 0., 0. );
         _equal( profile.injected, 0., 0. );
      }
 }



/// square of 20 x 20 quadrilaterals with flow along x: no variation across the flow, and the result for a line of 20 cells
void DES2PhaseSlightlyCompressibleTransport_Test::Test_2D()
 {
    const size_t cells{ 20 };
    for ( const Stepping stepping : { DES, TDS } )
      {
         Displacement<1U> line( cells );
         const Profile reference( line.Run( stepping, false, standard_intervals, standard_interval ) );
         Displacement<2U> plane( cells );
         const Profile profile( plane.Run( stepping, false, standard_intervals, standard_interval ) );

         _test( profile.values.size() == reference.values.size() );
         note( stepping == DES ? "2D, DES: largest variation across the flow" : "2D, TDS: largest variation across the flow", profile.spread );
         note( "   mean difference from the line model", difference( profile, reference ) );
         _test( profile.spread < 1.0e-10 );
         _test( difference( profile, reference ) < 1.0e-10 );
         for ( const auto& value : profile.values ) _test( value.second >= -1.0e-12 && value.second <= inlet_saturation + 1.0e-12 );
         _test( nonMonotonicNodes( profile ) == 0 );
      }
 }



/**
    Second order in space (constructor argument second_order_in_space, SetSecondOrderInSpace()): the saturation at
    the facets is reconstructed from the nodal values with a limiter.

    Asserted for the Buckley-Leverett problem, with DES and with TDS:
    - bounds and monotonicity, as for first order;
    - what is in place has been injected;
    - the shock is within two node spacings of the reference position, and closer to it than with first order
      or as close;
    - the mean deviation from the reference solution is smaller than that of first order;
    - DES and TDS agree;
    - 2D (quadrilaterals): the 1D result is reproduced, without variation across the flow;
    - switching with SetSecondOrderInSpace() after construction gives the same result as the constructor argument.

    @note Second order used to give a plateau at a saturation of about 0.66 instead of the rarefaction that ends
    in the shock at S_f = 0.52, because the time increment ignored the speed of the saturation wave.
*/
void DES2PhaseSlightlyCompressibleTransport_Test::Test_SecondOrderInSpace()
 {
    const size_t cells{ 100 };
    const bool second_order{ true };
    Profile profiles[2];
    for ( const Stepping stepping : { DES, TDS } )
      {
         Displacement<1U> first( cells ), second( cells );
         const BuckleyLeverett reference( [&first]( double s ) { return first.FractionalFlow(s); } );
         const Profile low( first.Run( stepping, !second_order, standard_intervals, standard_interval ) );
         const Profile high( second.Run( stepping, second_order, standard_intervals, standard_interval ) );
         profiles[stepping] = high;

         for ( const auto& value : high.values ) _test( value.second >= -1.0e-12 && value.second <= inlet_saturation + 1.0e-12 );
         _test( nonMonotonicNodes( high ) == 0 );

         const double injected_carbonic{ high.injected * second.FractionalFlow( inlet_saturation ) };
         _test( fabs( high.in_place - injected_carbonic ) < 0.02 * injected_carbonic );

         const double front_error_high{ fabs( frontPosition( high, reference.ShockSaturation() ) - reference.ShockPosition( high.injected ) ) };
         const double front_error_low{ fabs( frontPosition( low, reference.ShockSaturation() ) - reference.ShockPosition( low.injected ) ) };
         note( stepping == DES ? "second order, DES: shock position error" : "second order, TDS: shock position error", front_error_high );
         note( "   first order: shock position error", front_error_low );
         _test( front_error_high <= 2. * high.spacing );
         _test( front_error_high <= front_error_low + 1.0e-9 );

         note( "   second order: mean deviation from the Buckley-Leverett solution", reference.Error( high ) );
         note( "   first order: mean deviation from the Buckley-Leverett solution", reference.Error( low ) );
         _test( reference.Error( high ) < 0.010 );
         _test( reference.Error( high ) < reference.Error( low ) );
      }
    note( "second order: mean difference between DES and TDS", difference( profiles[DES], profiles[TDS] ) );
    _test( difference( profiles[DES], profiles[TDS] ) < 0.002 );

    // 2D: flow along a mesh axis reproduces the line model
    {
       const size_t coarse{ 20 };
       Displacement<1U> line( coarse );
       Displacement<2U> square( coarse );
       const Profile a( line.Run( DES, second_order, 10, standard_interval ) );
       const Profile b( square.Run( DES, second_order, 10, standard_interval ) );
       note( "second order, 2D: largest variation across the flow", b.spread );
       note( "   mean difference from the line model", difference( a, b ) );
       _test( b.spread < 1.0e-9 );
       _test( difference( a, b ) < 1.0e-9 );
       for ( const auto& value : b.values ) _test( value.second >= -1.0e-12 && value.second <= inlet_saturation + 1.0e-12 );
    }

    // switching after construction
    {
       Displacement<1U> by_constructor( 50 ), by_switch( 50 );
       const Profile a( by_constructor.Run( TDS, second_order, 10, standard_interval ) );
       const Profile b( by_switch.Run( TDS, !second_order, 10, standard_interval, 1, true ) );
       note( "second order by SetSecondOrderInSpace(): mean difference from the constructor argument", difference( a, b ) );
       _test( difference( a, b ) < 1.0e-12 );
    }
 }



/**
    The rates of change of the events are computed with several threads if the library has been compiled with
    OpenMP (otherwise the request for threads is ignored, with a warning, and the test compares two serial runs).
    Without capillarity the result must not depend on the number of threads. The comparison allows for 1.0e-10:
    two serial runs of the same problem already differ by up to 4.0e-12, because the order in which contributions
    are summed depends on where the model happens to be placed in memory.
    Repeated, because the outcome of a data race varies from run to run.
*/
void DES2PhaseSlightlyCompressibleTransport_Test::Test_Multithreading()
 {
    for ( const size_t dimension : { 1U, 2U } )
      for ( const Stepping stepping : { DES, TDS } )
          {
             const bool second_order{ false };
             Profile serial;
             if ( dimension == 1U ) { Displacement<1U> d( 100 );  serial = d.Run( stepping, second_order, 10, standard_interval, 1 ); }
             else                   { Displacement<2U> d( 20 );   serial = d.Run( stepping, second_order, 10, standard_interval, 1 ); }
             for ( const size_t threads : { 2U, 4U, 4U } )
               {
                  Profile parallel;
                  if ( dimension == 1U ) { Displacement<1U> d( 100 );  parallel = d.Run( stepping, second_order, 10, standard_interval, threads ); }
                  else                   { Displacement<2U> d( 20 );   parallel = d.Run( stepping, second_order, 10, standard_interval, threads ); }
                  _test( parallel.values.size() == serial.values.size() );
                  double largest_difference{0.};
                  for ( size_t i{0}; i<serial.values.size(); ++i )
                    largest_difference = max( largest_difference, fabs( parallel.values[i].second - serial.values[i].second ) );
                  _test( largest_difference < 1.0e-10 );
                  _test( fabs( parallel.spread - serial.spread ) < 1.0e-10 );
               }
          }
 }

} // end csmp
