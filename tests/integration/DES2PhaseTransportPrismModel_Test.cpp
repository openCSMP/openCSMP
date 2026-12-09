// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseTransportPrismModel_Test.h"

// is being tested
#include "DES2PhaseSlightlyCompressibleTransport.h"

#include "ANSYS_Model3D.h"
#include "ComputationalSettings.h"
#include "DES2PhaseTransport.h"
#include "EigenSolver.h"
#include "Element.h"
#include "FlowFunctionsModule.h"
#include "Index.h"
#include "InputDataManager.h"
#include "Model.h"
#include "Node.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "PDE_Integrator.h"
#include "Region.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

namespace {

const char*  model_name{ "prism_test" };       // ANSYS files, regions file and configuration file
const char*  variables_file{ "DES2PhaseTransportPrismModel_Test-variables.txt" };
const double viscosity_carbonic{ 0.5e-3 };     // Pa s
const double viscosity_aqueous{ 1.0e-3 };
const double inlet_saturation{ 0.9 };          // of the carbonic phase, on LEFT
const double inlet_pressure_threshold{ 1.9e6 };// Pa; LEFT is at 2 MPa, RIGHT at 1.5 MPa (configuration file)
const double courant_multiplier{ 0.3 };
const double pep_parameter{ 0.1 };

// tolerances and reference values of the assertions
const double flux_balance_tolerance{ 1.0e-6 };       // imbalance / throughflow of a finite volume; rounding error is about 1e-9
const double des_volume_balance_tolerance{ 0.005 };  // carbonic phase in place against injected; about 0.0012 is observed,
                                                     // which is the error of the injected volume (see the header)
const double rate_balance_tolerance{ 1.0e-8 };       // rate of change of the volume in place against the inflow; about 1e-12
const double tds_volume_balance_tolerance{ 1.0e-3 }; // about 3e-5 is observed
const double des_tds_tolerance{ 0.02 };              // carbonic phase in place, DES against TDS
const double breakthrough_pore_volumes_low{ 0.35 }, breakthrough_pore_volumes_high{ 0.55 }; // 0.45 is observed

typedef DES2PhaseSlightlyCompressibleTransport<3U,FlowFunctionsModule1>  Transport;

class Stopwatch {
  public:
    Stopwatch() : start_( chrono::steady_clock::now() ) {}
    /// seconds since construction or the last call
    double Lap()
     {
        const auto now = chrono::steady_clock::now();
        const double seconds{ chrono::duration<double>( now - start_ ).count() };
        start_ = now;
        return seconds;
     }
  private:
    chrono::steady_clock::time_point start_;
};

/// wall-clock seconds of the stages of a run
struct Times {
    double setup = 0., construction = 0., mobilities = 0., pressure = 0., transport = 0.;
};

/// imbalance of the total volume flux over the interior finite volumes, relative to their throughflow
struct Imbalance {
    double mean_simplex = 0., highest_simplex = 0.;   ///< finite volumes made of tetrahedra only
    double mean_other = 0.,   highest_other = 0.;     ///< finite volumes with a share in prisms or pyramids
    size_t simplex_nodes = 0, other_nodes = 0;
};


/**
    The displacement problem in the prism_test model: builds and configures the model and provides the steps of
    the sequential solution (mobilities, pressure, transport) and the quantities the assertions need.
*/
class PrismModelDisplacement {
  public:
    explicit PrismModelDisplacement( bool second_order_in_space=false )
     {
        Stopwatch watch;
        model_.reset( new ANSYS_Model3D( model_name, variables_file, true /* binary .dat file */ ) );
        // properties that the configuration file does not set
        const pair<const char*,double> properties[] = {
            { "thickness", 1. },
            { "saturation carbonic phase", 0. },         { "saturation aqueous phase", 1. },
            { "viscosity carbonic phase", viscosity_carbonic },  { "viscosity aqueous phase", viscosity_aqueous },
            { "density carbonic phase", 600. },          { "density aqueous phase", 1000. },
            { "residual saturation aqueous phase", 0. }, { "residual saturation carbonic phase", 0. },
            { "brooks corey parameter", 3. },            { "entry pressure", 300. },
            { "acceleration gravity", 9.8061 } };
        for ( const auto& property : properties ) model_->InputPropertyValue( property.first, makeScalar(PLAIN,property.second) );

        // permeability and porosity of matrix and fractures, pressures on LEFT and RIGHT
        InputDataManager<3U>   configuration;
        ComputationalSettings  run_settings;
        configuration.ConfigureFromFile( *model_, model_name, false, true, true, true, true, true, run_settings );

        auto& database( model_->Database() );
        sn_key_  = database.StorageKey("saturation carbonic phase");
        sw_key_  = database.StorageKey("saturation aqueous phase");
        p_key_   = database.StorageKey("fluid pressure");
        mob_key_ = database.StorageKey("total mobility permeability product");
        k_key_   = database.StorageKey("permeability");
        const Index kv_key( database.StorageKey("vertical permeability") );

        Region<3U>& domain( model_->Region("Model") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit )
          (*eit)->Store( kv_key, makeScalar( PLAIN, (*eit)->Read( k_key_ ) ) );

        // inlet: the nodes at the higher of the two fixed pressures get the saturation of the injected fluid;
        // outlet: the nodes at the lower pressure stay free, the fluids leave the model there
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             if ( (*nit)->Status( p_key_ ) != DIRICH ) continue;
             if ( (*nit)->Read( p_key_ ) > inlet_pressure_threshold ) {
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.-inlet_saturation) );
                  inlet_.push_back( *nit );
               }
             else outlet_.push_back( *nit );
          }
        flow_functions_.reset( new FlowFunctionsModule1<3U>( database, model_->Read( database.StorageKey("acceleration gravity") ) ) );
        times_.setup += watch.Lap();

        // the transport scheme needs mobilities and pressure for the rates of change of its events
        UpdateMobilities();
        SolvePressure();
        watch.Lap();
        const bool with_gravity{ false }, with_capillarity{ false }, tensor_permeability{ false };
        transport_.reset( new Transport( *model_, "Model", with_gravity, with_capillarity, courant_multiplier, pep_parameter, 1.,
                                         tensor_permeability, second_order_in_space, *flow_functions_ ) );
        times_.construction += watch.Lap();
        pv_key_ = database.StorageKey("FV pore volume");
        rate_key_   = database.StorageKey("variation rate nonwetting phase");
        source_key_ = database.StorageKey("nodal fluid volume source");
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) pore_volume_ += (*nit)->Read( pv_key_ );
     }

    /// one time interval: mobilities, pressure, transport with DES (true) or TDS (false)
    void Advance( double interval, bool discrete_event_stepping )
     {
        Stopwatch watch;
        UpdateMobilities();
        times_.mobilities += watch.Lap();
        SolvePressure();
        times_.pressure += watch.Lap();
        if ( discrete_event_stepping ) transport_->AdvectVariable_DES( interval, time_ + interval, 1 );
        else                           transport_->AdvectVariable_TDS( interval, 1 );
        times_.transport += watch.Lap();
        time_ += interval;
     }

    /// Inflow across LEFT with the pressure of the last call of Advance(), in m3/s: the finite volumes of the
    /// inlet nodes pass on what enters them across the boundary, so the inflow is what leaves them across their
    /// facets towards the nodes that are not on the inlet.
    /// @param total  volume of both phases
    /// @param carbonic  volume of the carbonic phase, with the fractional flow of the node upstream of each facet,
    ///        as in the transport scheme: that of the inlet where the flow leaves the inlet node, that of the
    ///        other node where it returns
    /// m3/s: the rate at which the scheme is changing the volume of carbonic phase in the finite volumes of the free
    /// nodes, i.e. the sum of their rates of change times pore volume. With one flux per facet for both finite
    /// volumes, everything cancels except the fluxes exchanged with the nodes of fixed saturation.
    double RateOfChangeInPlace() const
     {
        double rate{0.};
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             if ( (*nit)->Status( sn_key_ ) == DIRICH ) continue;
             rate += ( (*nit)->Read( source_key_ ) - (*nit)->Read( rate_key_ ) ) * (*nit)->Read( pv_key_ );
          }
        return rate;
     }

    /// m3/s entering across LEFT, computed independently of the scheme: total volume and carbonic phase
    void Inflow( double& total, double& carbonic ) const
     {
        total = carbonic = 0.;
        for ( Node<3U>* node : inlet_ )
          for ( uint32_t t{0U}; t<node->Parents(); ++t ) {
               Element<3U>* const element( node->Parent(t) );
               const uint32_t sector( node->ParentNodeNumber(t) );
               const uint32_t facets( element->FV()->FacetsPerSector( sector ) );
               for ( uint32_t i{0U}; i<facets; ++i ) {
                    const uint32_t facet( element->FV()->FacetSurroundingSector( sector, i ) );
                    const uint32_t inside( element->FV()->InsideNode( facet ) ), outside( element->FV()->OutsideNode( facet ) );
                    const Node<3U>* const other( element->N( sector == inside ? outside : inside ) );
                    if ( other->Status( sn_key_ ) == DIRICH ) continue; // between two inlet nodes
                    const double leaving{ ( sector == inside ? 1. : -1. ) * transport_->FacetFlux( element, facet ) };
                    total    += leaving;
                    carbonic += leaving * FractionalFlow( element, leaving > 0. ? inlet_saturation : other->Read( sn_key_ ) );
                 }
            }
     }

    /// fractional flow of the carbonic phase at a saturation of the carbonic phase
    double FractionalFlow( Element<3U>* element, double sn ) const
     {
        const double mobility_n{ flow_functions_->krn_at( element, 1. - sn ) / viscosity_carbonic };
        const double mobility_w{ flow_functions_->krw_at( element, 1. - sn ) / viscosity_aqueous };
        return mobility_n / ( mobility_n + mobility_w );
     }

    /// m3 of carbonic phase in the finite volumes of the nodes whose saturation is computed, at the model time.
    /// @param discrete_event_stepping true after Advance() with DES: the finite volumes have their own times, and
    ///        the stored saturations are extrapolated to the model time; false: the stored saturations are used
    double InPlaceAtFreeNodes( bool discrete_event_stepping ) const
     {
        double in_place{0.};
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             if ( (*nit)->Status( sn_key_ ) == DIRICH ) continue;
             const double sn{ discrete_event_stepping ? transport_->SynchronizedSaturation( *nit, time_ ) : (*nit)->Read( sn_key_ ) };
             in_place += sn * (*nit)->Read( pv_key_ );
          }
        return in_place;
     }

    void SaturationRange( double& lowest, double& highest ) const
     {
        lowest = 1.; highest = 0.;
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double sn{ (*nit)->Read( sn_key_ ) };
             lowest = min( lowest, sn );  highest = max( highest, sn );
          }
     }

    double HighestSaturationAtOutlet() const
     {
        double highest{0.};
        for ( const Node<3U>* node : outlet_ ) highest = max( highest, node->Read( sn_key_ ) );
        return highest;
     }

    /// flux imbalance of the finite volumes of the free nodes that are not on the boundary of the model
    Imbalance FluxImbalance() const
     {
        Imbalance result;
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             Node<3U>* const node( *nit );
             if ( node->Status( sn_key_ ) == DIRICH || node->AtBoundary() ) continue;
             bool simplices_only{ true };
             for ( uint32_t i{0U}; i<node->Parents(); ++i ) if ( node->Parent(i)->Nodes() != 4U ) simplices_only = false;
             double throughflow{0.};
             const double balance{ transport_->ComputeFluxBalance( node, &throughflow ) };
             const double relative{ throughflow > 0. ? fabs(balance) / throughflow : 0. };
             if ( simplices_only ) { result.mean_simplex += relative; result.highest_simplex = max( result.highest_simplex, relative ); ++result.simplex_nodes; }
             else                  { result.mean_other   += relative; result.highest_other   = max( result.highest_other,   relative ); ++result.other_nodes; }
          }
        if ( result.simplex_nodes > 0 ) result.mean_simplex /= static_cast<double>( result.simplex_nodes );
        if ( result.other_nodes > 0 )   result.mean_other   /= static_cast<double>( result.other_nodes );
        return result;
     }

    Transport&    Scheme()            { return *transport_; }
    const Times&  StageTimes() const  { return times_; }
    double        PoreVolume() const  { return pore_volume_; }
    double        Time() const        { return time_; }
    size_t        Nodes() const       { return model_->Region("Model").Nodes(); }
    size_t        Elements() const    { return model_->Region("Model").Cells(); }

  private:
    /// 'saturation aqueous phase' at the nodes and 'total mobility permeability product' of the elements
    void UpdateMobilities()
     {
        Region<3U>& domain( model_->Region("Model") );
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

    /// Galerkin finite elements; the conservative facet fluxes of the transport scheme rely on this
    void SolvePressure()
     {
        EigenSolver  solver; // direct solve
        PDE_Integrator<3U,Element>       pressure( solver );
        NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( model_->Database(), "total mobility permeability product", "fluid pressure", "fluid pressure" );
        NumIntegral_NT_rhsop_N_dV<3U>    source( model_->Database(), "fluid volume source", "fluid pressure" );
        pressure.Add( &conductance );
        pressure.Add( &source );
        model_->Apply( pressure );
     }

    unique_ptr<Model<3U> >                  model_;
    unique_ptr<FlowFunctionsModule1<3U> >   flow_functions_;
    unique_ptr<Transport>                   transport_;
    vector<Node<3U>*>                       inlet_, outlet_;
    Index   sn_key_, sw_key_, p_key_, mob_key_, k_key_, pv_key_, rate_key_, source_key_;
    Times   times_;
    double  pore_volume_ = 0., time_ = 0.;
};

} // anonymous namespace




void DES2PhaseTransportPrismModel_Test::run()
 {
    Test_FluxBalance();
    Test_DisplacementUntilBreakthrough();
    Test_DESagainstTDS();
    Test_SecondOrderInSpace();
 }




/**
    The fluxes of total volume must balance over the interior finite volumes: exactly with the conservative facet
    fluxes, and only in the tetrahedra without them.
*/
void DES2PhaseTransportPrismModel_Test::Test_FluxBalance()
 {
    cout <<"\n\nDES2PhaseTransportPrismModel_Test::Test_FluxBalance\n";
    PrismModelDisplacement displacement;
    _test( displacement.Scheme().ConservativeFacetFluxes() );   // the default
    _test( displacement.Scheme().DivergenceCompensation() );    // the default

    const Imbalance conservative{ displacement.FluxImbalance() };
    displacement.Scheme().SetConservativeFacetFluxes( false );
    const Imbalance barycentre{ displacement.FluxImbalance() };
    displacement.Scheme().SetConservativeFacetFluxes( true );

    char line[256];
    cout <<"   flux imbalance / throughflow of the interior finite volumes     mean      highest\n";
    const auto print = [&line]( const char* fluxes, const char* where, size_t nodes, double mean, double highest ) {
         snprintf( line, sizeof(line), "   %-26s %-22s (%5zu nodes)  %9.2e  %9.2e\n", fluxes, where, nodes, mean, highest );
         cout << line;
      };
    print( "conservative facet fluxes,", "tetrahedra only",     conservative.simplex_nodes, conservative.mean_simplex, conservative.highest_simplex );
    print( "conservative facet fluxes,", "at prisms / pyramids", conservative.other_nodes,   conservative.mean_other,   conservative.highest_other );
    print( "velocity at barycentre,",    "tetrahedra only",     barycentre.simplex_nodes,   barycentre.mean_simplex,   barycentre.highest_simplex );
    print( "velocity at barycentre,",    "at prisms / pyramids", barycentre.other_nodes,     barycentre.mean_other,     barycentre.highest_other );

    _test( conservative.simplex_nodes > 5000 );
    _test( conservative.other_nodes > 1500 );
    // the remainder is rounding error of the direct solver, which grows with the permeability contrast
    _test( conservative.highest_simplex < flux_balance_tolerance );
    _test( conservative.highest_other   < flux_balance_tolerance );
    // without them, tetrahedra balance but prisms and pyramids do not
    _test( barycentre.highest_simplex < flux_balance_tolerance );
    _test( barycentre.mean_other      > 1.0e-2 );
 }




/**
    Runs the displacement with DES until the carbonic phase breaks through on RIGHT; checks saturation bounds and
    volume balance on the way and prints where the time goes.
*/
void DES2PhaseTransportPrismModel_Test::Test_DisplacementUntilBreakthrough()
 {
    cout <<"\n\nDES2PhaseTransportPrismModel_Test::Test_DisplacementUntilBreakthrough\n";
    PrismModelDisplacement displacement;
    const double in_place_at_start{ displacement.InPlaceAtFreeNodes( false ) };
    _test( in_place_at_start == 0. );

    double injected_total{0.}, injected_carbonic{0.};      // m3
    double largest_balance_error{0.};                      // relative, before the carbonic phase reaches RIGHT
    double largest_rate_error{0.};                         // relative, before the carbonic phase reaches RIGHT
    double lowest_saturation{1.}, highest_saturation{0.};  // over all nodes and intervals
    size_t intervals{0}, balance_checks{0};
    bool   breakthrough{ false };
    char   line[256];
    cout <<"   carbonic phase [m3]: injected, in place at the model time, in place as stored (lagging)\n"
         <<"   interval   time [s]   injected [PV]        injected        in place          stored   highest S at RIGHT\n";
    while ( !breakthrough && intervals < max_intervals_ ) {
         displacement.Advance( interval_, true );
         ++intervals;
         // the pressure, and with it the inflow, is constant during the interval
         double inflow, inflow_carbonic;
         displacement.Inflow( inflow, inflow_carbonic );
         injected_total    += inflow * interval_;
         injected_carbonic += inflow_carbonic * interval_;

         double lowest, highest;
         displacement.SaturationRange( lowest, highest );
         lowest_saturation  = min( lowest_saturation, lowest );
         highest_saturation = max( highest_saturation, highest );

         const double in_place{ displacement.InPlaceAtFreeNodes( true ) };
         const double stored{ displacement.InPlaceAtFreeNodes( false ) };
         const double at_outlet{ displacement.HighestSaturationAtOutlet() };
         if ( at_outlet < 1.0e-6 ) { // nothing has left the model yet
              largest_balance_error = max( largest_balance_error, fabs( in_place - injected_carbonic ) / injected_carbonic );
              largest_rate_error    = max( largest_rate_error, fabs( displacement.RateOfChangeInPlace() - inflow_carbonic ) / inflow_carbonic );
              ++balance_checks;
           }
         breakthrough = at_outlet > breakthrough_saturation_;
         snprintf( line, sizeof(line), "   %8zu  %9.0f  %14.4f  %14.4f  %14.4f  %14.4f  %19.4f\n", intervals, displacement.Time(),
                   injected_total / displacement.PoreVolume(), injected_carbonic, in_place, stored, at_outlet );
         cout << line;
      }
    const double pore_volumes_at_breakthrough{ injected_total / displacement.PoreVolume() };

    // ACCURACY
    cout <<"   saturation of the carbonic phase between "<< lowest_saturation <<" and "<< highest_saturation
         <<" (injected: "<< inlet_saturation <<")\n"
         <<"   largest relative error of the volume balance before the carbonic phase reaches RIGHT: "
         << largest_balance_error <<" ("<< balance_checks <<" intervals)\n"
         <<"   breakthrough after "<< displacement.Time() <<" s and "<< pore_volumes_at_breakthrough <<" pore volumes\n";
    _test( lowest_saturation  >= -1.0e-9 );
    _test( highest_saturation <= inlet_saturation + 1.0e-9 );   // no overshoot
    _test( balance_checks >= 5 );
    _test( largest_balance_error < des_volume_balance_tolerance );
    // the scheme conserves volume: what the finite volumes gain is what crosses the inlet facets
    cout <<"   largest relative difference between the rate of change of the volume in place and the inflow: "<< largest_rate_error <<"\n";
    _test( largest_rate_error < rate_balance_tolerance );
    _test( breakthrough );
    _test( pore_volumes_at_breakthrough > breakthrough_pore_volumes_low && pore_volumes_at_breakthrough < breakthrough_pore_volumes_high );

    // PERFORMANCE
    const Times& t{ displacement.StageTimes() };
    cout <<"   wall-clock seconds for "<< intervals <<" intervals of "<< interval_ <<" s, "<< displacement.Nodes() <<" nodes, "
         << displacement.Elements() <<" elements:\n"
         <<"      set-up  construct  mobilities  pressure  transport   transport per node and interval [us]\n";
    snprintf( line, sizeof(line), "   %9.3f  %9.3f  %10.3f %9.3f  %9.3f   %12.2f\n", t.setup, t.construction, t.mobilities, t.pressure,
              t.transport, 1.0e6 * t.transport / static_cast<double>( displacement.Nodes() ) / static_cast<double>( intervals ) );
    cout << line;
    _test( t.transport > 0. );
 }




/**
    DES and TDS over the same short stretch of model time: the same result within a few percent, and DES faster.
*/
void DES2PhaseTransportPrismModel_Test::Test_DESagainstTDS()
 {
    cout <<"\n\nDES2PhaseTransportPrismModel_Test::Test_DESagainstTDS\n";
    double in_place[2], injected[2], seconds[2], highest[2];
    for ( const bool discrete_event_stepping : { true, false } ) {
         PrismModelDisplacement displacement;
         displacement.Advance( tds_comparison_time_, discrete_event_stepping );
         const size_t i{ discrete_event_stepping ? 0U : 1U };
         double lowest;
         displacement.SaturationRange( lowest, highest[i] );
         in_place[i] = displacement.InPlaceAtFreeNodes( discrete_event_stepping );
         double inflow;
         displacement.Inflow( inflow, injected[i] );
         injected[i] *= tds_comparison_time_;
         seconds[i]  = displacement.StageTimes().transport;
         _test( lowest >= -1.0e-9 );
         _test( highest[i] <= inlet_saturation + 1.0e-9 );
         _test( in_place[i] > 0. );
      }
    cout <<"   "<< tds_comparison_time_ <<" s of model time: carbonic phase injected "<< injected[1] <<" m3; in place, DES "<< in_place[0]
         <<" m3, TDS "<< in_place[1] <<" m3; transport time, DES "<< seconds[0] <<" s, TDS "<< seconds[1] <<" s, ratio "
         << seconds[1] / seconds[0] <<"\n";
    // Both ways of stepping use one flux per facet for the finite volumes on either side of it, see
    // DES2PhaseSlightlyCompressibleTransport::StoreOrRecallCarbonicFlux(), so both conserve volume. The differences
    // here are those of the injected volume, which is the inflow at the end times the duration.
    const double tds_balance_error{ fabs( in_place[1] - injected[1] ) / injected[1] };
    const double des_balance_error{ fabs( in_place[0] - injected[0] ) / injected[0] };
    cout <<"   relative error of the volume balance: TDS "<< tds_balance_error <<", DES "<< des_balance_error <<"\n";
    _test( tds_balance_error < tds_volume_balance_tolerance );
    _test( des_balance_error < des_volume_balance_tolerance );
    _test( fabs( in_place[0] - in_place[1] ) <= des_tds_tolerance * in_place[1] );
    _test( seconds[0] < seconds[1] );
 }



/**
    Second order in space in the mixed-element model, over the first second_order_intervals_ intervals: the saturation
    stays within its bounds, and the volume of carbonic phase in place equals the volume injected.
*/
void DES2PhaseTransportPrismModel_Test::Test_SecondOrderInSpace()
 {
    cout <<"\n\nDES2PhaseTransportPrismModel_Test::Test_SecondOrderInSpace\n";
    PrismModelDisplacement displacement( true );
    double injected_carbonic{0.}, lowest_saturation{1.}, highest_saturation{0.};
    for ( size_t i{0}; i<second_order_intervals_; ++i ) {
         displacement.Advance( interval_, true );
         double inflow, inflow_carbonic;
         displacement.Inflow( inflow, inflow_carbonic );
         injected_carbonic += inflow_carbonic * interval_;
         double lowest, highest;
         displacement.SaturationRange( lowest, highest );
         lowest_saturation  = min( lowest_saturation, lowest );
         highest_saturation = max( highest_saturation, highest );
      }
    const double in_place{ displacement.InPlaceAtFreeNodes( true ) };
    const double balance_error{ fabs( in_place - injected_carbonic ) / injected_carbonic };
    cout <<"   "<< second_order_intervals_ <<" intervals: saturation between "<< lowest_saturation <<" and "<< highest_saturation
         <<"; carbonic phase injected "<< injected_carbonic <<" m3, in place "<< in_place <<" m3, relative error "<< balance_error
         <<"; transport time "<< displacement.StageTimes().transport <<" s\n";
    _test( lowest_saturation  >= -1.0e-9 );
    _test( highest_saturation <= inlet_saturation + 1.0e-9 );
    _test( balance_error < des_volume_balance_tolerance );
 }

} // end csmp
