// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DESAdvectionDiffusion_Test.h"

#include "DESAdvectionDiffusion.h"

#include "ANSYS_Model3D.h"
#include "ComputationalSettings.h"
#include "EigenSolver.h"
#include "Element.h"
#include "Index.h"
#include "InputDataManager.h"
#include "Model.h"
#include "Model1D.h"
#include "Node.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "PDE_Integrator.h"
#include "Region.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

using namespace std;

namespace csmp {

namespace {

const char*  variables_file{ "DES2PhaseTransportPrismModel_Test-variables.txt" };
const double courant_multiplier{ 0.3 };
const double pep_parameter{ 0.1 };

// column
const double column_length{ 100. };            // m
const size_t column_cells{ 100 };
const double column_porosity{ 0.2 };
const double column_velocity{ 1.0e-5 };        // m/s, Darcy velocity
const double column_interval{ 1.0e5 };         // s; the front advances by 5 m per interval
const double mass_tolerance{ 1.0e-9 };         // relative; rounding error is about 1e-14
const double column_des_tds_tolerance{ 0.01 }; // mean difference of the concentrations; about 0.003 is observed

// prism model
const char*  model_name{ "prism_test" };       // ANSYS files, regions file and configuration file
const double viscosity{ 1.0e-3 };              // Pa s
const double inlet_pressure_threshold{ 1.9e6 };// Pa; LEFT is at 2 MPa, RIGHT at 1.5 MPa (configuration file)
const double slug_pressure_low{ 1.70e6 }, slug_pressure_high{ 1.80e6 }; // the slug: nodes with a pressure in between
const double slug_time{ 300. };                // s, in two calls; the slug stays away from LEFT and RIGHT
const double slug_boundary_tolerance{ 1.0e-8 };// highest concentration on LEFT and RIGHT at the end
const double injection_time{ 1000. };          // s, in two calls
const double flux_balance_tolerance{ 1.0e-6 }; // imbalance / throughflow of a finite volume; rounding error is about 1e-9
const double prism_des_tds_tolerance{ 0.01 };  // pore-volume weighted mean difference of the concentrations
const double rate_tolerance{ 1.0e-8 };         // rate of change of the mass in place against the solute fluxes at the inlet

double seconds_since( const chrono::steady_clock::time_point& start )
{
    return chrono::duration<double>( chrono::steady_clock::now() - start ).count();
}

/// what a run leaves behind: concentrations at the model time and the pore volumes of the nodes whose concentration
/// is computed, ordered by the coordinates of the nodes (the order of the nodes in a region differs from one
/// instance of a model to the next)
struct State {
    vector<double> concentration, pore_volume;
    double mass() const
     {
        double m{0.};
        for ( size_t i{0}; i<concentration.size(); ++i ) m += concentration[i] * pore_volume[i];
        return m;
     }
    /// pore-volume weighted mean of the absolute difference
    double difference( const State& other ) const
     {
        double d{0.}, v{0.};
        for ( size_t i{0}; i<concentration.size(); ++i ) {
             d += fabs( concentration[i] - other.concentration[i] ) * pore_volume[i];
             v += pore_volume[i];
          }
        return d / v;
     }
    double lowest() const  { return *min_element( concentration.begin(), concentration.end() ); }
    double highest() const { return *max_element( concentration.begin(), concentration.end() ); }
};

/// concentrations of the nodes whose concentration is computed, at the model time
template<uint32_t dim>
State stateOf( Model<dim>& model, const DESAdvectionDiffusion<dim>& scheme, double time, bool discrete_event_stepping )
{
    const Index c_key( model.Database().StorageKey("concentration") ), pv_key( model.Database().StorageKey("FV pore volume") );
    const Region<dim>& domain( model.Region("Model") );
    vector<const Node<dim>*> nodes;
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      if ( (*nit)->Status( c_key ) != DIRICH ) nodes.push_back( *nit );
    sort( nodes.begin(), nodes.end(), []( const Node<dim>* a, const Node<dim>* b ) {
              for ( uint32_t k{0U}; k<dim; ++k )
                if ( a->Coordinate()[k] != b->Coordinate()[k] ) return a->Coordinate()[k] < b->Coordinate()[k];
              return false; } );
    State state;
    for ( const Node<dim>* node : nodes ) {
         state.concentration.push_back( discrete_event_stepping ? scheme.SynchronizedConcentration( node, time ) : node->Read( c_key ) );
         state.pore_volume.push_back( node->Read( pv_key ) );
      }
    return state;
}


/// the column: a line along x with a uniform velocity, fluid of concentration 1 entering at x = 0
class Column {
  public:
    Column()
     {
        model_.reset( new Model1D<1U>( "DESAdvectionColumn", variables_file, column_length, column_cells ) );
        model_->InputPropertyValue( "porosity", makeScalar(PLAIN,column_porosity) );
        model_->InputPropertyValue( "thickness", makeScalar(PLAIN,1.) );
        model_->InputPropertyValue( "concentration", makeScalar(PLAIN,0.) );
        SetVelocity( column_velocity );
        const Index c_key( model_->Database().StorageKey("concentration") );
        Region<1U>& domain( model_->Region("Model") );
        Node<1U>* inlet( *domain.NodesBegin() );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Coordinate()[0] < inlet->Coordinate()[0] ) inlet = *nit;
        inlet->Store( c_key, makeScalar(DIRICH,1.) );
        scheme_.reset( new DESAdvectionDiffusion<1U>( *model_, "Model", courant_multiplier, pep_parameter, false ) );
     }

    void SetVelocity( double velocity )
     {
        const INDEX<VECTOR,ELEMENT> v_key( model_->Database().StorageKey("velocity") );
        Region<1U>& domain( model_->Region("Model") );
        VectorVariable<1U> v(PLAIN,0.);
        v(0) = velocity;
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) (*eit)->Store( v_key, v );
     }

    void AdvanceDES( double interval ) { time_ += interval;  scheme_->AdvectVariable_DES( time_, 1 );  des_ = true; }
    void AdvanceTDS( double interval ) { time_ += interval;  scheme_->AdvectVariable_TDS( interval, 1 );  des_ = false; }
    State Result() { return stateOf( *model_, *scheme_, time_, des_ ); }
    DESAdvectionDiffusion<1U>& Scheme() { return *scheme_; }

  private:
    unique_ptr<Model<1U> >                  model_;
    unique_ptr<DESAdvectionDiffusion<1U> >  scheme_;
    double time_ = 0.;
    bool   des_ = false;
};


/// imbalance of the fluid fluxes of the interior finite volumes, relative to their throughflow
struct Imbalance {
    double highest_simplex = 0., highest_other = 0.; // nodes with tetrahedra only; nodes of prisms or pyramids
    size_t simplex_nodes = 0, other_nodes = 0;
};


/// the prism_test model with its steady-state flow field from LEFT to RIGHT
class PrismModel {
  public:
    /// @param inject  true: concentration 1 fixed on LEFT; false: a slug of concentration 1 in the interior
    PrismModel( bool inject, bool conservative_facet_fluxes )
     {
        model_.reset( new ANSYS_Model3D( model_name, variables_file, true /* binary .dat file */ ) );
        model_->InputPropertyValue( "thickness", makeScalar(PLAIN,1.) );
        // permeability and porosity of matrix and fractures, pressures on LEFT and RIGHT
        InputDataManager<3U>   configuration;
        ComputationalSettings  run_settings;
        configuration.ConfigureFromFile( *model_, model_name, false, true, true, true, true, true, run_settings );

        auto& database( model_->Database() );
        c_key_ = database.StorageKey("concentration");
        p_key_ = database.StorageKey("fluid pressure");
        const Index k_key( database.StorageKey("permeability") ), conductivity_key( database.StorageKey(conductivity_) );
        const INDEX<VECTOR,ELEMENT> v_key( database.StorageKey("velocity") );
        Region<3U>& domain( model_->Region("Model") );

        // conductivity, pressure (Galerkin finite elements) and the velocity at the barycentres of the elements
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit )
          (*eit)->Store( conductivity_key, makeScalar( PLAIN, (*eit)->Read( k_key ) / viscosity ) );
         {
           EigenSolver  solver; // direct solve
           PDE_Integrator<3U,Element>       pressure( solver );
           NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( database, conductivity_, "fluid pressure", "fluid pressure" );
           NumIntegral_NT_rhsop_N_dV<3U>    source( database, "fluid volume source", "fluid pressure" );
           pressure.Add( &conductance );
           pressure.Add( &source );
           model_->Apply( pressure );
         }
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             DenseMatrix<DM_MIN> DN;
             (*eit)->dN_AtBaryCenter( DN );
             VectorVariable<3U> v(PLAIN,0.);
             const double conductivity{ (*eit)->Read( conductivity_key ) };
             for ( uint32_t j{0U}; j<(*eit)->Nodes(); ++j ) {
                  const double p{ (*eit)->N(j)->Read( p_key_ ) };
                  for ( uint32_t k{0U}; k<3U; ++k ) v(k) += - conductivity * DN(k,j) * p;
               }
             (*eit)->Store( v_key, v );
          }

        // initial and boundary conditions of the solute
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double p{ (*nit)->Read( p_key_ ) };
             const bool on_inlet{ (*nit)->Status( p_key_ ) == DIRICH && p > inlet_pressure_threshold };
             if ( inject ) (*nit)->Store( c_key_, makeScalar( on_inlet ? DIRICH : PLAIN, on_inlet ? 1. : 0. ) );
             else          (*nit)->Store( c_key_, makeScalar( PLAIN, p > slug_pressure_low && p < slug_pressure_high ? 1. : 0. ) );
          }

        scheme_.reset( new DESAdvectionDiffusion<3U>( *model_, "Model", courant_multiplier, pep_parameter, false ) );
        if ( conservative_facet_fluxes ) scheme_->UseConservativeFacetFluxes( "fluid pressure", conductivity_ );
        flux_key_        = INDEX<SCALAR,FACET_INTEGRATION_POINT>( database.StorageKey("facet volume flux") );
        solute_flux_key_ = INDEX<SCALAR,FACET_INTEGRATION_POINT>( database.StorageKey("facet solute flux") );
        pv_key_          = database.StorageKey("FV pore volume");
        rate_key_        = database.StorageKey("new concentration");
        balance_key_     = database.StorageKey("flux balance");
     }

    void AdvanceDES( double interval ) { time_ += interval;  scheme_->AdvectVariable_DES( time_, 1 );  des_ = true; }
    void AdvanceTDS( double interval ) { time_ += interval;  scheme_->AdvectVariable_TDS( interval, 1 );  des_ = false; }
    State Result() { return stateOf( *model_, *scheme_, time_, des_ ); }
    DESAdvectionDiffusion<3U>& Scheme() { return *scheme_; }

    /// highest concentration at the nodes of fixed pressure, i.e. on LEFT and RIGHT
    double HighestAtFlowBoundaries() const
     {
        double highest{0.};
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( p_key_ ) == DIRICH ) highest = max( highest, (*nit)->Read( c_key_ ) );
        return highest;
     }

    /// flux imbalance of the finite volumes of the nodes that are not on the boundary of the model
    Imbalance FluxImbalance() const
     {
        Imbalance result;
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             Node<3U>* const node( *nit );
             if ( node->AtBoundary() ) continue;
             double balance{0.}, throughflow{0.};
             bool simplices_only{ true };
             for ( uint32_t t{0U}; t<node->Parents(); ++t ) {
                  Element<3U>* const element( node->Parent(t) );
                  if ( !element->FE()->IsSimplex() ) simplices_only = false;
                  const uint32_t sector( node->ParentNodeNumber(t) );
                  for ( uint32_t i{0U}; i<element->FV()->FacetsPerSector( sector ); ++i ) {
                       const uint32_t facet( element->FV()->FacetSurroundingSector( sector, i ) );
                       const double leaving{ ( sector == element->FV()->InsideNode( facet ) ? 1. : -1. ) * element->Read( facet, 0U, flux_key_ ) };
                       balance += leaving;
                       throughflow += 0.5 * fabs( leaving );
                    }
               }
             const double relative{ throughflow > 0. ? fabs(balance) / throughflow : 0. };
             if ( simplices_only ) { result.highest_simplex = max( result.highest_simplex, relative );  ++result.simplex_nodes; }
             else                  { result.highest_other   = max( result.highest_other, relative );    ++result.other_nodes; }
          }
        return result;
     }

    /// kg/s: the rate at which the scheme is changing the mass of solute in the finite volumes of the free nodes
    double RateOfChangeInPlace() const
     {
        double rate{0.};
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             if ( (*nit)->Status( c_key_ ) == DIRICH ) continue;
             rate -= (*nit)->Read( rate_key_ ) - (*nit)->Read( c_key_ ) * (*nit)->Read( balance_key_ );
          }
        return rate;
     }

    /// kg/s: what the free nodes receive, i.e. the solute fluxes across the facets between the nodes of fixed
    /// concentration and the free nodes, plus what the scheme adds to the free nodes whose fluid fluxes do not
    /// balance (those on the boundary, where fluid enters or leaves the model)
    double SoluteSupply() const
     {
        double supply{0.};
        const Region<3U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             Node<3U>* const node( *nit );
             if ( node->Status( c_key_ ) != DIRICH ) {
                  supply += node->Read( c_key_ ) * node->Read( balance_key_ );
                  continue;
               }
             for ( uint32_t t{0U}; t<node->Parents(); ++t ) {
                  Element<3U>* const element( node->Parent(t) );
                  const uint32_t sector( node->ParentNodeNumber(t) );
                  for ( uint32_t i{0U}; i<element->FV()->FacetsPerSector( sector ); ++i ) {
                       const uint32_t facet( element->FV()->FacetSurroundingSector( sector, i ) );
                       const uint32_t inside( element->FV()->InsideNode( facet ) ), outside( element->FV()->OutsideNode( facet ) );
                       if ( element->N( sector == inside ? outside : inside )->Status( c_key_ ) == DIRICH ) continue;
                       supply += ( sector == inside ? 1. : -1. ) * element->Read( facet, 0U, solute_flux_key_ );
                    }
               }
          }
        return supply;
     }

  private:
    const char* const conductivity_ = "total mobility permeability product"; // an element scalar of the variables file
    unique_ptr<Model<3U> >                  model_;
    unique_ptr<DESAdvectionDiffusion<3U> >  scheme_;
    Index   c_key_, p_key_, pv_key_, rate_key_, balance_key_;
    INDEX<SCALAR,FACET_INTEGRATION_POINT>  flux_key_, solute_flux_key_;
    double  time_ = 0.;
    bool    des_ = false;
};

} // anonymous namespace




void DESAdvectionDiffusion_Test::run()
 {
    Test_Column();
    Test_PrismModel();
 }




/**
    Mass balance and agreement of DES and TDS in 1D, change of the flow field, TDS after DES.
*/
void DESAdvectionDiffusion_Test::Test_Column()
 {
    cout <<"\n\nDESAdvectionDiffusion_Test::Test_Column\n";
    const size_t intervals{ 8 }; // the front reaches x = 40 m
    const double injected{ column_velocity * intervals * column_interval }; // kg per m2 of cross-section

    State tds, des, des_legacy;
     {
        Column column;
        for ( size_t i{0}; i<intervals; ++i ) column.AdvanceTDS( column_interval );
        tds = column.Result();
     }
     {
        Column column;
        for ( size_t i{0}; i<intervals; ++i ) column.AdvanceDES( column_interval );
        des = column.Result();
     }
     {
        Column column;
        column.Scheme().SetSynchronizationFraction( 1. );
        for ( size_t i{0}; i<intervals; ++i ) column.AdvanceDES( column_interval );
        des_legacy = column.Result();
     }
    const ios_base::fmtflags old_flags{ cout.flags() };
    const streamsize         old_precision{ cout.precision() };
    cout.precision(6);
    cout << scientific
         <<"   mass injected "<< injected <<"; in place: TDS "<< tds.mass() <<", DES "<< des.mass() <<"\n"
         <<"   relative error of the mass balance: TDS "<< tds.mass() / injected - 1. <<", DES "<< des.mass() / injected - 1.
         <<", DES with synchronisation fraction 1: "<< des_legacy.mass() / injected - 1. <<"\n"
         <<"   mean difference between DES and TDS: "<< des.difference( tds ) <<", with synchronisation fraction 1: "
         << des_legacy.difference( tds ) <<"\n"
         <<"   concentration between "<< des.lowest() <<" and "<< des.highest() <<" (DES)\n";
    _test( fabs( tds.mass() / injected - 1. ) < mass_tolerance );
    _test( fabs( des.mass() / injected - 1. ) < mass_tolerance );
    _test( fabs( des_legacy.mass() / injected - 1. ) < mass_tolerance );
    _test( des.difference( tds ) < column_des_tds_tolerance );
    _test( des.difference( tds ) <= des_legacy.difference( tds ) );
    _test( des.lowest() >= -1.0e-12 && des.highest() <= 1. + 1.0e-12 );
    _test( tds.lowest() >= -1.0e-12 && tds.highest() <= 1. + 1.0e-12 );

    // the velocity doubles after half of the intervals; TDS takes over for the last interval
     {
        Column column;
        const size_t half{ intervals / 2 };
        for ( size_t i{0}; i<half; ++i ) column.AdvanceDES( column_interval );
        column.SetVelocity( 2. * column_velocity );
        column.Scheme().FlowChanged();
        for ( size_t i{half}; i+1<intervals; ++i ) column.AdvanceDES( column_interval );
        const State after_des{ column.Result() };
        column.AdvanceTDS( column_interval );
        const State after_tds{ column.Result() };
        const double expected_des{ column_velocity * column_interval * ( half + 2. * ( intervals - 1 - half ) ) };
        const double expected_tds{ expected_des + 2. * column_velocity * column_interval };
        cout <<"   velocity doubled after "<< half <<" intervals: relative error of the mass balance "
             << after_des.mass() / expected_des - 1. <<" (DES), "<< after_tds.mass() / expected_tds - 1. <<" (after a last interval with TDS)\n";
        _test( fabs( after_des.mass() / expected_des - 1. ) < mass_tolerance );
        _test( fabs( after_tds.mass() / expected_tds - 1. ) < mass_tolerance );
        _test( after_tds.lowest() >= -1.0e-12 && after_tds.highest() <= 1. + 1.0e-12 );
     }
    cout.flags( old_flags );
    cout.precision( old_precision );
 }




/**
    Mixed-element 3D model: balance of the fluid fluxes, conservation of the mass of a slug, DES against TDS,
    injection.
*/
void DESAdvectionDiffusion_Test::Test_PrismModel()
 {
    cout <<"\n\nDESAdvectionDiffusion_Test::Test_PrismModel\n";
    const ios_base::fmtflags old_flags{ cout.flags() };
    const streamsize         old_precision{ cout.precision() };
    cout.precision(3);
    cout << scientific;

    // 1. a slug in the interior, conservative facet fluxes: DES and TDS
    State des, tds, start;
    double des_seconds{0.}, tds_seconds{0.};
     {
        PrismModel model( false, true );
        const Imbalance imbalance{ model.FluxImbalance() };
        cout <<"   highest flux imbalance / throughflow of the interior finite volumes, conservative facet fluxes: "
             << imbalance.highest_simplex <<" ("<< imbalance.simplex_nodes <<" nodes with tetrahedra only), "
             << imbalance.highest_other <<" ("<< imbalance.other_nodes <<" nodes of prisms or pyramids)\n";
        _test( imbalance.simplex_nodes > 0 && imbalance.other_nodes > 0 );
        _test( imbalance.highest_simplex < flux_balance_tolerance );
        _test( imbalance.highest_other   < flux_balance_tolerance );

        start = model.Result();
        _test( start.mass() > 0. );
        const auto clock_start( chrono::steady_clock::now() );
        model.AdvanceDES( 0.5 * slug_time );
        model.AdvanceDES( 0.5 * slug_time );
        des_seconds = seconds_since( clock_start );
        des = model.Result();
        cout <<"   highest concentration on LEFT and RIGHT after "<< slug_time <<" s: "<< model.HighestAtFlowBoundaries() <<"\n";
        _test( model.HighestAtFlowBoundaries() < slug_boundary_tolerance ); // the system is closed for the solute
     }
     {
        PrismModel model( false, true );
        const auto clock_start( chrono::steady_clock::now() );
        model.AdvanceTDS( 0.5 * slug_time );
        model.AdvanceTDS( 0.5 * slug_time );
        tds_seconds = seconds_since( clock_start );
        tds = model.Result();
        _test( model.HighestAtFlowBoundaries() < slug_boundary_tolerance );
     }
    State des_legacy;
     {
        PrismModel model( false, true );
        model.Scheme().SetSynchronizationFraction( 1. );
        model.AdvanceDES( 0.5 * slug_time );
        model.AdvanceDES( 0.5 * slug_time );
        des_legacy = model.Result();
     }
    cout <<"   slug, conservative facet fluxes: mass at start "<< start.mass() <<"; relative change, DES "<< des.mass() / start.mass() - 1.
         <<", TDS "<< tds.mass() / start.mass() - 1. <<"\n"
         <<"   pore-volume weighted mean difference between DES and TDS: "<< des.difference( tds )
         <<" (with synchronisation fraction 1: "<< des_legacy.difference( tds ) <<", relative change of the mass "
         << des_legacy.mass() / start.mass() - 1. <<")\n   "
         <<"concentration between "<< des.lowest() <<" and "<< des.highest() <<" (DES)\n"
         <<"   wall-clock seconds: DES "<< des_seconds <<", TDS "<< tds_seconds <<", ratio "<< tds_seconds / des_seconds <<"\n";
    _test( fabs( des.mass() / start.mass() - 1. ) < mass_tolerance );
    _test( fabs( tds.mass() / start.mass() - 1. ) < mass_tolerance );
    _test( des.difference( tds ) < prism_des_tds_tolerance );
    _test( des.difference( tds ) < des_legacy.difference( tds ) ); // the default synchronisation fraction pays
    _test( fabs( des_legacy.mass() / start.mass() - 1. ) < mass_tolerance );
    _test( des.lowest() >= -1.0e-12 && des.highest() <= 1. + 1.0e-12 );
    _test( tds.lowest() >= -1.0e-12 && tds.highest() <= 1. + 1.0e-12 );
    _test( des_seconds < tds_seconds );

    // 2. the same slug with the fluxes from the velocity of the elements: the fluid fluxes do not balance at
    //    prisms and pyramids, and the mass of the solute changes
     {
        PrismModel model( false, false );
        const Imbalance imbalance{ model.FluxImbalance() };
        model.AdvanceDES( 0.5 * slug_time );
        model.AdvanceDES( 0.5 * slug_time );
        const State plain{ model.Result() };
        const double change{ plain.mass() / start.mass() - 1. };
        cout <<"   fluxes from the element velocity: highest flux imbalance / throughflow "<< imbalance.highest_simplex <<" (tetrahedra only), "
             << imbalance.highest_other <<" (prisms or pyramids); relative change of the mass of the slug "<< change <<"\n";
        _test( imbalance.highest_simplex < flux_balance_tolerance );
        _test( imbalance.highest_other > 1.0e-3 );              // this is what the conservative facet fluxes remove
        _test( fabs( change ) > 100. * mass_tolerance );        // and this is its consequence
        _test( plain.lowest() >= -1.0e-12 && plain.highest() <= 1. + 1.0e-12 );
     }

    // 3. injection across LEFT with DES
     {
        PrismModel model( true, true );
        model.AdvanceDES( 0.5 * injection_time );
        model.AdvanceDES( 0.5 * injection_time );
        const State injected{ model.Result() };
        const double rate{ model.RateOfChangeInPlace() }, supply{ model.SoluteSupply() };
        cout <<"   injection across LEFT for "<< injection_time <<" s: mass in place "<< injected.mass() <<", concentration between "
             << injected.lowest() <<" and "<< injected.highest() <<"\n"
             <<"   rate of change of the mass in place "<< rate <<", solute supplied "<< supply <<", relative difference "
             << rate / supply - 1. <<"\n";
        _test( injected.mass() > 0. );
        _test( injected.lowest() >= -1.0e-12 && injected.highest() <= 1. + 1.0e-12 );
        _test( supply > 0. );
        _test( fabs( rate / supply - 1. ) < rate_tolerance );
     }
    cout.flags( old_flags );
    cout.precision( old_precision );
 }

} // end csmp
