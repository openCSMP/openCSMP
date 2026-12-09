// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseSlightlyCompressibleTransportSpeed_Test.h"

// is being benchmarked
#include "DES2PhaseSlightlyCompressibleTransport.h"

#include "DES2PhaseTransport.h"
#include "FlowFunctionsModule.h"
#include "Model.h"
#include "Region.h"
#include "Node.h"
#include "Element.h"
#include "Index.h"
#include "VSet.h"
#include "vsetMakers.h"
#include "LinearSolver.h"
#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <random>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

namespace {

const char*  variables_file{ "DES2PhaseSlightlyCompressibleTransport_Test-variables.txt" };
const double model_length{ 100. };          // m
const double porosity{ 0.25 };
const double mean_permeability{ 1.0e-12 };  // m2
const double log10_permeability_sigma{ 0.75 };
const size_t permeability_blocks{ 10 };     // per side
const double viscosity_carbonic{ 0.5e-3 };  // Pa s
const double viscosity_aqueous{ 1.0e-3 };
const double inlet_pressure{ 2.0e6 };       // Pa; the outlet is at zero
const double inlet_saturation{ 0.9 };       // of the carbonic phase
const double courant_multiplier{ 0.3 };
const double pep_parameter{ 0.1 };

enum Stepping { DES, TDS };

/// wall-clock seconds of the stages of one run
struct Times {
    double setup = 0., construction = 0., mobilities = 0., pressure = 0., transport = 0.;
    double Total() const { return setup + construction + mobilities + pressure + transport; }
};

/// result of one run
struct Result {
    Times   times;
    size_t  nodes = 0, elements = 0;
    double  lowest_saturation = 0., highest_saturation = 0.;
    double  in_place = 0.;   ///< volume of the carbonic phase per unit thickness, m2
};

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


/// permeability of the block that contains the point: log-normal, the same pattern for every mesh size
class PermeabilityField {
  public:
    PermeabilityField() : log10_factor_( permeability_blocks * permeability_blocks )
     {
        mt19937 generator( 20261208U );
        normal_distribution<double> normal( 0., log10_permeability_sigma );
        for ( double& value : log10_factor_ ) value = normal( generator );
     }
    double operator()( double x, double y ) const
     {
        const auto block = []( double coordinate ) {
             const long b{ static_cast<long>( coordinate / model_length * static_cast<double>(permeability_blocks) ) };
             return static_cast<size_t>( min<long>( max<long>( b, 0 ), static_cast<long>(permeability_blocks) - 1 ) );
          };
        return mean_permeability * pow( 10., log10_factor_[ block(x) + permeability_blocks * block(y) ] );
     }
  private:
    vector<double> log10_factor_;
};


/// the displacement problem on a square of n x n quadrilaterals
class Displacement {
  public:
    Displacement( size_t cells_per_side, Times& times ) : times_( times )
     {
        Stopwatch watch;
        create_Square_VSet( vset_, cells_per_side, model_length, false );
        model_.reset( new Model<2U>( vset_, variables_file ) );
        const pair<const char*,double> properties[] = {
            { "permeability", mean_permeability },       { "vertical permeability", mean_permeability },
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
        const Index kv_key( database.StorageKey("vertical permeability") );

        Region<2U>& domain( model_->Region("Model") );
        const PermeabilityField permeability;
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             double x{0.}, y{0.};
             for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) {
                  x += (*eit)->N(i)->Coordinate()[0];
                  y += (*eit)->N(i)->Coordinate()[1];
               }
             const double k{ permeability( x / (*eit)->Nodes(), y / (*eit)->Nodes() ) };
             (*eit)->Store( k_key_,  makeScalar(PLAIN,k) );
             (*eit)->Store( kv_key, makeScalar(PLAIN,k) );
          }
        // inlet at x = 0: pressure and saturation; outlet at x = L: pressure, and the saturation of the initial state
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0] };
             if ( x < 1.0e-9 ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,inlet_pressure) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.-inlet_saturation) );
               }
             else if ( x > model_length - 1.0e-9 ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,0.) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,0.) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.) );
               }
          }
        flow_functions_.reset( new FlowFunctionsModule1<2U>( database, model_->Read( database.StorageKey("acceleration gravity") ) ) );
        times_.setup += watch.Lap();
     }

    Result Run( Stepping stepping, size_t intervals, double interval )
     {
        Region<2U>& domain( model_->Region("Model") );
        Stopwatch watch;
        UpdateMobilities();
        times_.mobilities += watch.Lap();
        SolvePressure();
        times_.pressure += watch.Lap();

        const bool with_gravity{ false }, with_capillarity{ false }, tensor_permeability{ false }, second_order_in_space{ false };
        unique_ptr<DES2PhaseTransport<2U,FlowFunctionsModule1> > transport(
            new DES2PhaseSlightlyCompressibleTransport<2U,FlowFunctionsModule1>( *model_, "Model", with_gravity, with_capillarity,
                                                                                 courant_multiplier, pep_parameter, 1.,
                                                                                 tensor_permeability, second_order_in_space,
                                                                                 *flow_functions_ ) );
        times_.construction += watch.Lap();

        double time{0.};
        for ( size_t i{0}; i<intervals; ++i ) {
             UpdateMobilities();
             times_.mobilities += watch.Lap();
             SolvePressure();
             times_.pressure += watch.Lap();
             if ( stepping == DES ) transport->AdvectVariable_DES( interval, time + interval, 1 );
             else                   transport->AdvectVariable_TDS( interval, 1 );
             times_.transport += watch.Lap();
             time += interval;
          }

        Result result;
        result.nodes = domain.Nodes();
        result.elements = domain.Cells();
        result.lowest_saturation = 1.;
        const double cell_area{ model_length * model_length / static_cast<double>( domain.Cells() ) };
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double sn{ (*nit)->Read( sn_key_ ) };
             result.lowest_saturation  = min( result.lowest_saturation,  sn );
             result.highest_saturation = max( result.highest_saturation, sn );
             // node-centred finite volume: a quarter of each of the elements around the node
             result.in_place += porosity * sn * cell_area * 0.25 * static_cast<double>( (*nit)->Parents() );
          }
        result.times = times_;
        return result;
     }

  private:
    /// 'saturation aqueous phase' at the nodes and 'total mobility permeability product' of the elements
    void UpdateMobilities()
     {
        Region<2U>& domain( model_->Region("Model") );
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
        PDE_Integrator<2U,Element>       pressure( solver );
        NumIntegral_dNT_lhsop_dN_dV<2U>  conductance( model_->Database(), "total mobility permeability product", "fluid pressure", "fluid pressure" );
        NumIntegral_NT_rhsop_N_dV<2U>    source( model_->Database(), "fluid volume source", "fluid pressure" );
        pressure.Add( &conductance );
        pressure.Add( &source );
        model_->Apply( pressure );
     }

    Times&                                  times_;
    VSet<2U>                                vset_;
    unique_ptr<Model<2U> >                  model_;
    unique_ptr<FlowFunctionsModule1<2U> >   flow_functions_;
    Index  sn_key_, sw_key_, p_key_, mob_key_, k_key_;
};

} // anonymous namespace




vector<size_t> DES2PhaseSlightlyCompressibleTransportSpeed_Test::MeshSizes( bool full )
 {
    if ( full ) return { 40, 80, 160, 320 };
    return { 40, 80 };
 }




namespace {

struct Row { size_t n; Stepping stepping; Result result; };

Row runCase( size_t n, Stepping stepping, size_t intervals, double interval )
 {
    Times times;
    Displacement displacement( n, times );
    return { n, stepping, displacement.Run( stepping, intervals, interval ) };
 }

void printTable( const vector<Row>& rows, size_t intervals, double interval )
 {
    cout <<"\n\nDES2PhaseSlightlyCompressibleTransportSpeed_Test: wall-clock seconds for "<< intervals <<" time intervals of "
         << interval <<" s\n"
         <<"    n   nodes  scheme    set-up  construct  mobilities  pressure  transport     total   transport per node [us]\n";
    for ( const Row& row : rows ) {
         const Times& t{ row.result.times };
         char line[256];
         snprintf( line, sizeof(line), "%5zu %7zu  %-6s %9.3f  %9.3f  %10.3f %9.3f  %9.3f %9.3f   %12.2f\n",
                   row.n, row.result.nodes, row.stepping == DES ? "DES" : "TDS", t.setup, t.construction, t.mobilities,
                   t.pressure, t.transport, t.Total(), 1.0e6 * t.transport / static_cast<double>( row.result.nodes ) );
         cout << line;
      }
    cout << endl;
 }

} // anonymous namespace




/**
    Runs a single case and prints its line of the table; for profiling one mesh size and one way of time stepping.
    @param cells_per_side of the square
    @param discrete_event_stepping true: AdvectVariable_DES, false: AdvectVariable_TDS
*/
void DES2PhaseSlightlyCompressibleTransportSpeed_Test::RunCase( size_t cells_per_side, bool discrete_event_stepping )
 {
    const vector<Row> rows{ runCase( cells_per_side, discrete_event_stepping ? DES : TDS, intervals_, interval_ ) };
    printTable( rows, intervals_, interval_ );
    _test( rows[0].result.in_place > 0. );
 }




void DES2PhaseSlightlyCompressibleTransportSpeed_Test::run()
 {
    vector<Row> rows;
    for ( const size_t n : MeshSizes( full_ ) )
      for ( const Stepping stepping : { DES, TDS } )
        rows.push_back( runCase( n, stepping, intervals_, interval_ ) );
    printTable( rows, intervals_, interval_ );

    // sanity of the runs
    for ( size_t i{0}; i+1<rows.size(); i+=2 ) {
         const Result& des{ rows[i].result };
         const Result& tds{ rows[i+1].result };
         for ( const Result* result : { &des, &tds } ) {
              _test( result->lowest_saturation  >= -1.0e-9 );
              _test( result->highest_saturation <= inlet_saturation + 1.0e-9 ); // no overshoot
              _test( result->in_place > 0. );
           }
         _test( fabs( des.in_place - tds.in_place ) <= 0.05 * tds.in_place );
         cout <<"   n = "<< rows[i].n <<": carbonic phase in place, DES "<< des.in_place <<" m2, TDS "<< tds.in_place
              <<" m2; highest saturation, DES "<< des.highest_saturation <<", TDS "<< tds.highest_saturation <<"\n";
      }
 }

} // end csmp
