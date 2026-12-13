// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseTensorPermeability_Test.h"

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
#include "NumIntegral_dNT_op_dV.h"
#include "NumIntegral_NT_rhsop_N_dV.h"
#include "PDE_Integrator.h"
#include "Region.h"
#include "VSet.h"
#include "vsetMakers.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <functional>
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
const double viscosity_carbonic{ 0.5e-3 };  // Pa s
const double viscosity_aqueous{ 1.0e-3 };
const double inlet_pressure{ 2.0e6 };       // Pa; the outlet is at zero
const double inlet_saturation{ 0.9 };       // of the carbonic phase
const double courant_multiplier{ 0.3 };
const double pep_parameter{ 0.1 };
const double pi{ 3.14159265358979323846 };
const size_t blocks{ 10 };                  // per side, of the heterogeneous fields

const double equal_tolerance_tds{ 1.0e-9 };      // isotropic tensor against scalar, highest difference in saturation
const double equal_tolerance_des{ 1.0e-6 };      // the same with DES, where rounding can change the order of events
const double velocity_tolerance{ 1.0e-9 };       // relative, uniform rotated tensor
const double flux_balance_tolerance{ 1.0e-6 };   // imbalance / throughflow of a finite volume
const double mirror_tolerance_tds{ 1.0e-9 };     // highest difference in saturation between the mirror images
const double mirror_tolerance_des{ 1.0e-6 };
const double rate_tolerance{ 1.0e-8 };           // rate of change in place against the carbonic flux at the fixed nodes
const double thread_tolerance{ 1.0e-9 };            // 2 threads against 1 thread, highest difference in saturation
const double thread_tolerance_second_order{ 0.1 };  // the same with second order, gravity and capillary spreading: two
                                                    // identical runs differ by up to about 0.01, see Test_Threads()
const double des_tds_tolerance{ 0.02 };          // volume of carbonic phase in place, relative

enum Stepping { DES, TDS };
enum Boundary { LEFT_TO_RIGHT, LINEAR_PRESSURE, CLOSED };

// gravity cases: a closed box of 10 m
const double box_length{ 10. };                  // m
const double density_aqueous{ 1000. }, density_carbonic{ 200. }; // kg/m3
const double standard_gravity{ 9.8061 };         // m/s2
const double gravity_interval{ 5.0e5 };          // s
const size_t gravity_intervals{ 4 };
const double principal_tolerance_tds{ 1.0e-6 };  // tensor against the equivalent scalar problem, highest difference in saturation
const double principal_tolerance_des{ 1.0e-3 };  // with DES rounding changes the order of the events
const double layered_capillary_tolerance{ 2.0e-3 }; // kh = 10 kv with capillary spreading, see the test
const double oblique_tolerance_tds{ 1.5e-3 };    // about 4e-4 is observed (the time increments of the two problems differ)
const double oblique_tolerance_des{ 5.0e-3 };    // about 9e-4 is observed
const double rotation_tolerance_tds{ 1.0e-8 };   // rotated against unrotated problem
const double rotation_tolerance_des{ 1.0e-2 };

/// permeability tensor in 2D
struct Tensor2 { double xx, xy, yy; };

/// tensor with the principal values k1, k2 and the axis of k1 at 'angle' (radians) from the x axis
Tensor2 rotated( double k1, double k2, double angle )
{
    const double c{ cos(angle) }, s{ sin(angle) };
    return { k1*c*c + k2*s*s, ( k1 - k2 )*c*s, k1*s*s + k2*c*c };
}

size_t blockOf( double coordinate )
{
    const long b{ static_cast<long>( coordinate / model_length * static_cast<double>(blocks) ) };
    return static_cast<size_t>( min<long>( max<long>( b, 0 ), static_cast<long>(blocks) - 1 ) );
}

struct Setup {
    size_t   cells_per_side = 20;
    bool     skewed = false;
    bool     tensor = true;                               // false: the scalar 'permeability', taken from xx
    bool     capillarity = false;
    bool     second_order = false;
    size_t   threads = 1;                                 // for the rates of change (OpenMP)
    Boundary boundary = LEFT_TO_RIGHT;
    double   courant = courant_multiplier;
    double   length = model_length;                       // side of the square, m
    bool     gravity = false;
    double   acceleration = standard_gravity;             // m/s2
    double   dip[2] = { 0., -1. };                        // direction of gravity (unit vector)
    double   rotation = 0.;                               // the mesh is rotated about the origin by this angle (radians)
    function<double(double,double)> initial_sn = []( double, double ) { return 0.; }; // in unrotated coordinates
    function<Tensor2(double,double)> permeability = []( double, double ) { return Tensor2{ mean_permeability, 0., mean_permeability }; };
};

/// saturations of the free nodes, ordered by coordinates (the order of the nodes of a region is not the same in
/// every instance of a model), and what else the assertions need
struct Outcome {
    vector<double> x, y, sn;
    double in_place = 0.;                 // m2 (per unit thickness)
    double lowest = 1., highest = 0.;
    double rate_in_place = 0., carbonic_supply = 0.;   // m2/s
    double highest_imbalance = 0.;        // flux imbalance / throughflow, interior finite volumes
    double y_centroid = 0.;               // of the carbonic phase
    double y_inflow = 0.;                 // centroid of the total flux entering from the nodes of fixed saturation
    double mean_vy = 0.;                  // mean of the y component of 'total velocity' over the elements, m/s
    double highestDifference( const Outcome& other ) const
     {
        double d{0.};
        for ( size_t i{0}; i<sn.size(); ++i ) d = max( d, fabs( sn[i] - other.sn[i] ) );
        return d;
     }
};


class Square {
  public:
    typedef DES2PhaseSlightlyCompressibleTransport<2U,FlowFunctionsModule1> Transport;

    explicit Square( const Setup& setup ) : setup_( setup )
     {
        create_Square_VSet( vset_, setup_.cells_per_side, setup_.length, setup_.skewed );
        if ( setup_.rotation != 0. ) { // the same mesh, rotated about the origin (node numbering of create_SlitRectangle_VSet)
             const size_t n{ setup_.cells_per_side + 1 };
             const double h{ setup_.length / static_cast<double>( setup_.cells_per_side ) };
             deque<double> x( n*n ), y( n*n ), z( n*n, 0. );
             for ( size_t j{0}; j<n; ++j )
               for ( size_t i{0}; i<n; ++i ) {
                    x[ n*j + i ] = cos(setup_.rotation) * i * h - sin(setup_.rotation) * j * h;
                    y[ n*j + i ] = sin(setup_.rotation) * i * h + cos(setup_.rotation) * j * h;
                 }
             vset_.AddXYZ( x, y, z );
          }
        model_.reset( new Model<2U>( vset_, variables_file ) );
        const pair<const char*,double> properties[] = {
            { "permeability", mean_permeability },       { "vertical permeability", mean_permeability },
            { "porosity", porosity },                    { "thickness", 1. },
            { "fluid volume source", 0. },               { "nodal fluid volume source", 0. },
            { "fluid pressure", 0. },
            { "saturation carbonic phase", 0. },         { "saturation aqueous phase", 1. },
            { "viscosity carbonic phase", viscosity_carbonic },  { "viscosity aqueous phase", viscosity_aqueous },
            { "density carbonic phase", density_carbonic },  { "density aqueous phase", density_aqueous },
            { "residual saturation aqueous phase", 0. }, { "residual saturation carbonic phase", 0. },
            { "brooks corey parameter", 3. },            { "entry pressure", 300. },
            { "compressibility aqueous phase", 4.0e-10 },  { "compressibility carbonic phase", 1.0e-8 },
            { "compressibility rock", 1.0e-10 },
            { "acceleration gravity", setup_.acceleration } };
        for ( const auto& property : properties ) model_->InputPropertyValue( property.first, makeScalar(PLAIN,property.second) );

        auto& database( model_->Database() );
        sn_key_ = database.StorageKey("saturation carbonic phase");
        sw_key_ = database.StorageKey("saturation aqueous phase");
        p_key_  = database.StorageKey("fluid pressure");
        k_key_  = database.StorageKey("permeability");
        kk_key_ = INDEX<TENSOR,ELEMENT>( database.StorageKey("tensor permeability") );
        mob_key_ = database.StorageKey("total mobility permeability product");
        tensor_mob_key_ = INDEX<TENSOR,ELEMENT>( database.StorageKey("tensor total mobility permeability product") );
        const Index kv_key( database.StorageKey("vertical permeability") );
        gt_key_  = INDEX<VECTOR,ELEMENT>( database.StorageKey("gravity term") );
        const INDEX<VECTOR,ELEMENT> dip_key( database.StorageKey("dip vector") );
        VectorVariable<2U> dip(PLAIN,0.);
        dip(0) = setup_.dip[0];  dip(1) = setup_.dip[1];

        Region<2U>& domain( model_->Region("Model") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             double x{0.}, y{0.};
             for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) {
                  x += (*eit)->N(i)->Coordinate()[0] / (*eit)->Nodes();
                  y += (*eit)->N(i)->Coordinate()[1] / (*eit)->Nodes();
               }
             const Tensor2 k{ setup_.permeability( x, y ) };
             (*eit)->Store( dip_key, dip );
             (*eit)->Store( k_key_, makeScalar(PLAIN,k.xx) );
             (*eit)->Store( kv_key, makeScalar(PLAIN,k.xx) );
             TensorVariable<2U> kk(PLAIN,0.);
             kk(0,0) = k.xx;  kk(0,1) = k.xy;  kk(1,0) = k.xy;  kk(1,1) = k.yy;
             (*eit)->Store( kk_key_, kk );
          }
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             // the skewed mesh displaces all nodes a little, those on the boundary too: the sides are told by
             // the boundary flag of the node and the half of a cell next to the side
             const double x{ (*nit)->Coordinate()[0] };
             double xu, yu;
             Unrotated( *nit, xu, yu );
             const double sn_initial{ setup_.initial_sn( xu, yu ) };
             (*nit)->Store( sn_key_, makeScalar(PLAIN,sn_initial) );
             (*nit)->Store( sw_key_, makeScalar(PLAIN,1.-sn_initial) );
             if ( setup_.boundary == CLOSED ) { // no flow across the boundary; the pressure is fixed at the origin
                  if ( fabs(xu) + fabs(yu) < 1.0e-6 ) (*nit)->Store( p_key_, makeScalar(DIRICH,1.0e7) );
                  continue;
               }
             const double half_cell{ 0.5 * model_length / static_cast<double>( setup_.cells_per_side ) };
             const bool on_boundary{ (*nit)->AtBoundary() != NOT };
             const bool left{ on_boundary && x < half_cell }, right{ on_boundary && x > model_length - half_cell };
             if ( setup_.boundary == LINEAR_PRESSURE ) {
                  if ( on_boundary )
                    (*nit)->Store( p_key_, makeScalar( DIRICH, inlet_pressure * ( 1. - x / model_length ) ) );
               }
             else if ( left ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,inlet_pressure) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.-inlet_saturation) );
               }
             else if ( right ) {
                  (*nit)->Store( p_key_,  makeScalar(DIRICH,0.) );
                  (*nit)->Store( sn_key_, makeScalar(DIRICH,0.) );
                  (*nit)->Store( sw_key_, makeScalar(DIRICH,1.) );
               }
          }
        flow_functions_.reset( new FlowFunctionsModule1<2U>( database, model_->Read( database.StorageKey("acceleration gravity") ) ) );
        UpdateMobilities();
        SolvePressure();
        transport_.reset( new Transport( *model_, "Model", setup_.gravity, setup_.capillarity, setup_.courant, pep_parameter, 1.,
                                         setup_.tensor, setup_.second_order, *flow_functions_ ) );
     }

    Transport& Scheme() { return *transport_; }
    Model<2U>& TheModel() { return *model_; }

    void Run( Stepping stepping, size_t intervals, double interval )
     {
        des_ = stepping == DES;
        for ( size_t i{0}; i<intervals; ++i ) {
             UpdateMobilities();
             SolvePressure();
             if ( stepping == DES ) transport_->AdvectVariable_DES( interval, time_ + interval, setup_.threads );
             else                   transport_->AdvectVariable_TDS( interval, setup_.threads );
             time_ += interval;
          }
     }

    Outcome Result()
     {
        auto& database( model_->Database() );
        const Index pv_key( database.StorageKey("FV pore volume") ), rate_key( database.StorageKey("variation rate nonwetting phase") );
        const Index source_key( database.StorageKey("nodal fluid volume source") );
        Region<2U>& domain( model_->Region("Model") );
        vector<Node<2U>*> nodes;
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( sn_key_ ) != DIRICH ) nodes.push_back( *nit );
        if ( setup_.rotation == 0. )
          sort( nodes.begin(), nodes.end(), []( const Node<2U>* a, const Node<2U>* b ) {
                    if ( a->Coordinate()[0] != b->Coordinate()[0] ) return a->Coordinate()[0] < b->Coordinate()[0];
                    return a->Coordinate()[1] < b->Coordinate()[1]; } );
        else { // by the row and column of the node in the unrotated mesh
             const double h{ setup_.length / static_cast<double>( setup_.cells_per_side ) };
             const auto key = [this,h]( const Node<2U>* node ) {
                  double xu, yu;
                  Unrotated( node, xu, yu );
                  return make_pair( lround( xu / h ), lround( yu / h ) ); };
             sort( nodes.begin(), nodes.end(), [&key]( const Node<2U>* a, const Node<2U>* b ) { return key(a) < key(b); } );
          }
        Outcome outcome;
        double moment{0.};
        for ( Node<2U>* node : nodes ) {
             const double sn{ des_ ? transport_->SynchronizedSaturation( node, time_ ) : node->Read( sn_key_ ) };
             const double pv{ node->Read( pv_key ) };
             double xu, yu;
             Unrotated( node, xu, yu );
             outcome.x.push_back( xu );
             outcome.y.push_back( yu );
             outcome.sn.push_back( sn );
             outcome.in_place += sn * pv;
             moment += sn * pv * node->Coordinate()[1];
             outcome.lowest = min( outcome.lowest, sn );
             outcome.highest = max( outcome.highest, sn );
             outcome.rate_in_place += ( node->Read( source_key ) - node->Read( rate_key ) ) * pv;
             if ( !node->AtBoundary() ) {
                  double throughflow{0.};
                  const double balance{ transport_->ComputeFluxBalance( node, &throughflow ) };
                  if ( throughflow > 0. ) outcome.highest_imbalance = max( outcome.highest_imbalance, fabs(balance) / throughflow );
               }
          }
        outcome.y_centroid = outcome.in_place > 0. ? moment / outcome.in_place : 0.;

        const INDEX<VECTOR,ELEMENT> v_key( database.StorageKey("total velocity") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             VectorVariable<2U> v;
             (*eit)->Read( v_key, v );
             outcome.mean_vy += v(1) / static_cast<double>( domain.Cells() );
          }
        double entering{0.}, entering_moment{0.};

        // carbonic phase the free nodes receive from the nodes of fixed saturation, computed independently of
        // the scheme: total flux across each facet between them times the fractional flow upstream of it
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             Node<2U>* const node( *nit );
             if ( node->Status( sn_key_ ) != DIRICH ) continue;
             for ( uint32_t t{0U}; t<node->Parents(); ++t ) {
                  Element<2U>* const element( node->Parent(t) );
                  const uint32_t sector( node->ParentNodeNumber(t) );
                  for ( uint32_t i{0U}; i<element->FV()->FacetsPerSector( sector ); ++i ) {
                       const uint32_t facet( element->FV()->FacetSurroundingSector( sector, i ) );
                       const uint32_t inside( element->FV()->InsideNode( facet ) ), outside( element->FV()->OutsideNode( facet ) );
                       const Node<2U>* const other( element->N( sector == inside ? outside : inside ) );
                       if ( other->Status( sn_key_ ) == DIRICH ) continue;
                       const double leaving{ ( sector == inside ? 1. : -1. ) * transport_->FacetFlux( element, facet ) };
                       const double sn_upstream{ leaving > 0. ? node->Read( sn_key_ ) : other->Read( sn_key_ ) };
                       outcome.carbonic_supply += leaving * FractionalFlow( element, sn_upstream );
                       if ( leaving > 0. ) { entering += leaving;  entering_moment += leaving * node->Coordinate()[1]; }
                    }
               }
          }
        outcome.y_inflow = entering > 0. ? entering_moment / entering : 0.;
        return outcome;
     }

    /// highest relative deviation of 'total velocity' from - (1/viscosity of water) K grad p for a pressure that
    /// falls by inlet_pressure over the length of the model along x (single-phase state)
    double VelocityDeviation() const
     {
        const INDEX<VECTOR,ELEMENT> v_key( model_->Database().StorageKey("total velocity") );
        const Region<2U>& domain( model_->Region("Model") );
        double deviation{0.};
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             TensorVariable<2U> kk;
             (*eit)->Read( kk_key_, kk );
             const double gradient{ inlet_pressure / model_length };
             const double expected[2] = { kk(0,0) * gradient / viscosity_aqueous, kk(1,0) * gradient / viscosity_aqueous };
             VectorVariable<2U> v;
             (*eit)->Read( v_key, v );
             const double magnitude{ sqrt( expected[0]*expected[0] + expected[1]*expected[1] ) };
             for ( uint32_t k{0U}; k<2U; ++k ) deviation = max( deviation, fabs( v(k) - expected[k] ) / magnitude );
          }
        return deviation;
     }

    /// Highest relative difference between the mobility product and the gravity term this class computes
    /// (UpdateMobilities()) and those the scheme computes itself (ComputeFlowProperties()).
    void FlowPropertyDeviation( double& mobility_deviation, double& gravity_deviation )
     {
        UpdateMobilities();
        Region<2U>& domain( model_->Region("Model") );
        vector<double> mobility, gravity;
        const auto collect = [&]( vector<double>& m, vector<double>& g ) {
             for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
                  if ( setup_.tensor ) {
                       TensorVariable<2U> lt;
                       (*eit)->Read( tensor_mob_key_, lt );
                       for ( uint32_t i{0U}; i<2U; ++i ) for ( uint32_t j{0U}; j<2U; ++j ) m.push_back( lt(i,j) );
                    }
                  else m.push_back( (*eit)->Read( mob_key_ ) );
                  VectorVariable<2U> term;
                  (*eit)->Read( gt_key_, term );
                  g.push_back( term(0) );  g.push_back( term(1) );
               } };
        collect( mobility, gravity );
        transport_->ComputeFlowProperties();
        vector<double> scheme_mobility, scheme_gravity;
        collect( scheme_mobility, scheme_gravity );
        const auto deviation = []( const vector<double>& a, const vector<double>& b ) {
             double scale{0.}, d{0.};
             for ( size_t i{0}; i<a.size(); ++i ) { scale = max( scale, fabs(a[i]) );  d = max( d, fabs( a[i] - b[i] ) ); }
             return scale > 0. ? d / scale : d; };
        mobility_deviation = deviation( mobility, scheme_mobility );
        gravity_deviation  = deviation( gravity, scheme_gravity );
     }

    /// highest deviation of the nodal pressure from the linear profile, relative to inlet_pressure
    double PressureDeviation() const
     {
        const Region<2U>& domain( model_->Region("Model") );
        double deviation{0.};
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          deviation = max( deviation, fabs( (*nit)->Read( p_key_ ) / inlet_pressure - ( 1. - (*nit)->Coordinate()[0] / model_length ) ) );
        return deviation;
     }

  private:
    /// coordinates of the node before the rotation of the mesh
    void Unrotated( const Node<2U>* node, double& x, double& y ) const
     {
        const double c{ cos(setup_.rotation) }, s{ sin(setup_.rotation) };
        x =  c * node->Coordinate()[0] + s * node->Coordinate()[1];
        y = -s * node->Coordinate()[0] + c * node->Coordinate()[1];
     }

    double FractionalFlow( Element<2U>* element, double sn ) const
     {
        const double mobility_n{ flow_functions_->krn_at( element, 1. - sn ) / viscosity_carbonic };
        const double mobility_w{ flow_functions_->krw_at( element, 1. - sn ) / viscosity_aqueous };
        return mobility_n / ( mobility_n + mobility_w );
     }

    /// 'saturation aqueous phase' at the nodes and the total mobility permeability product of the elements, scalar
    /// and tensor (thickness = 1)
    void UpdateMobilities()
     {
        Region<2U>& domain( model_->Region("Model") );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( sw_key_ ) != DIRICH )
            (*nit)->Store( sw_key_, makeScalar( (*nit)->Status( sw_key_ ), 1. - (*nit)->Read( sn_key_ ) ) );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             // with DES the stored saturations lag behind the model time; the mobilities are those of the model time
             double sw{0.};
             for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) {
                  const Node<2U>* const node( (*eit)->N(i) );
                  sw += 1. - ( des_ && transport_ ? transport_->SynchronizedSaturation( node, time_ ) : node->Read( sn_key_ ) );
               }
             sw /= static_cast<double>( (*eit)->Nodes() );
             const double mobility_w{ flow_functions_->krw_at( *eit, sw ) / viscosity_aqueous };
             const double mobility_n{ flow_functions_->krn_at( *eit, sw ) / viscosity_carbonic };
             const double mobility{ mobility_w + mobility_n };
             const double k{ (*eit)->Read( k_key_ ) };
             (*eit)->Store( mob_key_, makeScalar( PLAIN, k * mobility ) );
             TensorVariable<2U> kk;
             (*eit)->Read( kk_key_, kk );
             // gravity term of the total velocity, v = - lambda_t K grad p + gravity term:
             // g ( lambda_w rho_w + lambda_n rho_n ) K dip
             VectorVariable<2U> term(PLAIN,0.);
             if ( setup_.gravity ) {
                  const double weight{ setup_.acceleration * ( mobility_w * density_aqueous + mobility_n * density_carbonic ) };
                  if ( setup_.tensor ) {
                       term(0) = weight * ( kk(0,0) * setup_.dip[0] + kk(0,1) * setup_.dip[1] );
                       term(1) = weight * ( kk(1,0) * setup_.dip[0] + kk(1,1) * setup_.dip[1] );
                    }
                  else { term(0) = weight * k * setup_.dip[0];  term(1) = weight * k * setup_.dip[1]; }
               }
             (*eit)->Store( gt_key_, term );
             kk *= mobility;
             (*eit)->Store( tensor_mob_key_, kk );
          }
     }

    /// Galerkin finite elements with the conductance the scheme uses
    void SolvePressure()
     {
        EigenSolver  solver; // direct solve
        PDE_Integrator<2U,Element>       pressure( solver );
        NumIntegral_dNT_lhsop_dN_dV<2U>  conductance( model_->Database(),
                                                      setup_.tensor ? "tensor total mobility permeability product" : "total mobility permeability product",
                                                      "fluid pressure", "fluid pressure" );
        NumIntegral_NT_rhsop_N_dV<2U>    source( model_->Database(), "fluid volume source", "fluid pressure" );
        NumIntegral_dNT_op_dV<2U>        gravity( model_->Database(), "gravity term", "fluid pressure" );
        pressure.Add( &conductance );
        pressure.Add( &source );
        if ( setup_.gravity ) pressure.Add( &gravity );
        model_->Apply( pressure );
     }

    const Setup                             setup_;
    VSet<2U>                                vset_;
    unique_ptr<Model<2U> >                  model_;
    unique_ptr<FlowFunctionsModule1<2U> >   flow_functions_;
    unique_ptr<Transport>                   transport_;
    Index  sn_key_, sw_key_, p_key_, k_key_, mob_key_;
    INDEX<TENSOR,ELEMENT>  kk_key_, tensor_mob_key_;
    INDEX<VECTOR,ELEMENT>  gt_key_;
    double time_ = 0.;
    bool   des_ = false;
};


/// log-normal scalar permeability per block
function<Tensor2(double,double)> heterogeneousIsotropic()
{
    auto factors( make_shared<vector<double> >( blocks * blocks ) );
    mt19937 generator( 20261209U );
    normal_distribution<double> normal( 0., 0.5 );
    for ( double& value : *factors ) value = normal( generator );
    return [factors]( double x, double y ) {
        const double k{ mean_permeability * pow( 10., (*factors)[ blockOf(x) + blocks * blockOf(y) ] ) };
        return Tensor2{ k, 0., k }; };
}

/// per block: principal permeabilities between 0.1 and 10 times the mean, anisotropy up to 30, any direction
function<Tensor2(double,double)> heterogeneousAnisotropic()
{
    auto tensors( make_shared<vector<Tensor2> >( blocks * blocks ) );
    mt19937 generator( 20261210U );
    uniform_real_distribution<double> log10_k1( -0.5, 1. ), log10_ratio( 0., 1.5 ), angle( 0., pi );
    for ( Tensor2& tensor : *tensors ) {
         const double k1{ mean_permeability * pow( 10., log10_k1( generator ) ) };
         tensor = rotated( k1, k1 / pow( 10., log10_ratio( generator ) ), angle( generator ) );
      }
    return [tensors]( double x, double y ) { return (*tensors)[ blockOf(x) + blocks * blockOf(y) ]; };
}

} // anonymous namespace




void DES2PhaseTensorPermeability_Test::run()
 {
    Test_IsotropicTensorEqualsScalar();
    Test_UniformRotatedTensor();
    Test_MirrorSymmetry();
    Test_HeterogeneousAnisotropicDisplacement();
    Test_GravityAlongPrincipalAxis();
    Test_ObliqueGravity();
    Test_RotatedProblem();
    Test_SecondOrderInSpace();
    Test_FlowPropertiesOfTheScheme();
    Test_Hexahedra();
    Test_PrismModel();
    Test_SecondOrderIn3D();
    Test_Threads();
 }




/**
    k times the unit tensor against the scalar k.
*/
void DES2PhaseTensorPermeability_Test::Test_IsotropicTensorEqualsScalar()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_IsotropicTensorEqualsScalar\n";
    const ios_base::fmtflags old_flags{ cout.flags() };
    const streamsize         old_precision{ cout.precision() };
    cout.precision(3);
    cout << scientific;
    const size_t intervals{ 4 };
    const double interval{ 5.0e4 };
    for ( const bool capillarity : { false, true } )
      for ( const bool skewed : { false, true } )
        for ( const Stepping stepping : { TDS, DES } ) {
             Setup setup;
             setup.capillarity = capillarity;
             setup.skewed = skewed;
             setup.permeability = heterogeneousIsotropic();
             Outcome outcome[2];
             for ( const bool tensor : { false, true } ) {
                  setup.tensor = tensor;
                  Square square( setup );
                  square.Run( stepping, intervals, interval );
                  outcome[ tensor ? 1 : 0 ] = square.Result();
               }
             const double difference{ outcome[0].highestDifference( outcome[1] ) };
             cout <<"   "<< ( stepping == DES ? "DES" : "TDS" ) <<", "<< ( skewed ? "skewed" : "rectangular" ) <<" mesh, "
                  << ( capillarity ? "with" : "without" ) <<" capillary spreading: carbonic phase in place "<< outcome[0].in_place
                  <<" m2 (scalar), "<< outcome[1].in_place <<" m2 (tensor); highest difference in saturation "<< difference <<"\n";
             _test( outcome[0].in_place > 0. );
             _test( difference < ( stepping == DES ? equal_tolerance_des : equal_tolerance_tds ) );
          }
    cout.flags( old_flags );
    cout.precision( old_precision );
 }




/**
    Uniform tensor, rotated against the mesh; linear pressure on the boundary.
*/
void DES2PhaseTensorPermeability_Test::Test_UniformRotatedTensor()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_UniformRotatedTensor\n";
    for ( const bool skewed : { false, true } ) {
         Setup setup;
         setup.skewed = skewed;
         setup.boundary = LINEAR_PRESSURE;
         setup.permeability = []( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, pi / 6. ); };
         Square square( setup );
         const double pressure_deviation{ square.PressureDeviation() }, velocity_deviation{ square.VelocityDeviation() };
         const Outcome outcome{ square.Result() };
         cout <<"   "<< ( skewed ? "skewed" : "rectangular" ) <<" mesh: highest deviation of the pressure from the linear profile "
              << pressure_deviation <<" (relative), of the velocity from - K grad p / viscosity "<< velocity_deviation
              <<" (relative); highest flux imbalance / throughflow "<< outcome.highest_imbalance <<"\n";
         _test( pressure_deviation < velocity_tolerance );
         _test( velocity_deviation < velocity_tolerance );
         _test( outcome.highest_imbalance < flux_balance_tolerance );
      }
 }




/**
    Tensor rotated by +30 and by -30 degrees: mirror images about y = L/2.
*/
void DES2PhaseTensorPermeability_Test::Test_MirrorSymmetry()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_MirrorSymmetry\n";
    const size_t intervals{ 4 };
    const double interval{ 2.0e4 };
    for ( const Stepping stepping : { TDS, DES } ) {
         Outcome outcome[2];
         for ( const int sign : { +1, -1 } ) {
              Setup setup;
              const double angle{ sign * pi / 6. };
              setup.permeability = [angle]( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, angle ); };
              Square square( setup );
              square.Run( stepping, intervals, interval );
              outcome[ sign > 0 ? 0 : 1 ] = square.Result();
           }
         // the node at (x,y) of one against the node at (x,L-y) of the other; the nodes are ordered by x, then y
         const size_t nodes{ outcome[0].sn.size() };
         double difference{0.};
         size_t i{0};
         while ( i < nodes ) {
              size_t end{ i };
              while ( end < nodes && outcome[0].x[end] == outcome[0].x[i] ) ++end;
              for ( size_t j{i}; j<end; ++j ) difference = max( difference, fabs( outcome[0].sn[j] - outcome[1].sn[ i + ( end - 1 - j ) ] ) );
              i = end;
           }
         cout <<"   "<< ( stepping == DES ? "DES" : "TDS" ) <<": carbonic phase in place "<< outcome[0].in_place <<" m2 (+30 degrees), "
              << outcome[1].in_place <<" m2 (-30 degrees); centroid at y = "<< outcome[0].y_centroid <<" m and "<< outcome[1].y_centroid
              <<" m; highest difference between the mirror images "<< difference <<"\n"
              <<"      +30 degrees: mean y component of the total velocity "<< outcome[0].mean_vy <<" m/s, centroid of the inflow at y = "
              << outcome[0].y_inflow <<" m\n";
         _test( outcome[0].in_place > 0. );
         _test( difference < ( stepping == DES ? mirror_tolerance_des : mirror_tolerance_tds ) );
         // +30 degrees: the axis of high permeability points up and to the right, and so does the flow. The top and
         // bottom sides are closed; therefore, the pressure rises with y inside the model, so that at x = 0, where it
         // is uniform, most of the fluid enters near the bottom (and leaves near the top at x = L). The carbonic
         // phase, which has not come far yet, is found below the middle.
         _test( outcome[0].mean_vy > 0. );
         _test( outcome[1].mean_vy < 0. );
         _test( outcome[0].y_inflow < 0.5 * model_length - 1. );
         _test( outcome[1].y_inflow > 0.5 * model_length + 1. );
         _test( outcome[0].y_centroid < 0.5 * model_length - 1. );
         _test( outcome[1].y_centroid > 0.5 * model_length + 1. );
      }
 }




/**
    Principal values and directions vary from block to block.
*/
void DES2PhaseTensorPermeability_Test::Test_HeterogeneousAnisotropicDisplacement()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_HeterogeneousAnisotropicDisplacement\n";
    const size_t intervals{ 5 };
    const double interval{ 4.0e4 };
    for ( const bool skewed : { false, true } ) {
         Setup setup;
         setup.cells_per_side = 40;
         setup.skewed = skewed;
         setup.permeability = heterogeneousAnisotropic();
         Outcome des, tds;
         double imbalance_without{0.};
          {
            Square square( setup );
            square.Run( DES, intervals, interval );
            des = square.Result();
            square.Scheme().SetConservativeFacetFluxes( false );
            imbalance_without = square.Result().highest_imbalance;
          }
          {
            Square square( setup );
            square.Run( TDS, intervals, interval );
            tds = square.Result();
          }
         cout <<"   "<< ( skewed ? "skewed" : "rectangular" ) <<" mesh: highest flux imbalance / throughflow "<< des.highest_imbalance
              <<" (with the velocity at the barycentre instead: "<< imbalance_without <<")\n"
              <<"      saturation between "<< des.lowest <<" and "<< des.highest <<" (DES), "<< tds.lowest <<" and "<< tds.highest <<" (TDS)\n"
              <<"      carbonic phase in place "<< des.in_place <<" m2 (DES), "<< tds.in_place <<" m2 (TDS)\n"
              <<"      rate of change in place "<< des.rate_in_place <<" m2/s, carbonic phase supplied "<< des.carbonic_supply
              <<" m2/s, relative difference "<< des.rate_in_place / des.carbonic_supply - 1. <<" (DES), "
              << tds.rate_in_place / tds.carbonic_supply - 1. <<" (TDS)\n";
         _test( des.highest_imbalance < flux_balance_tolerance );
         _test( tds.highest_imbalance < flux_balance_tolerance );
         _test( imbalance_without > 1.0e-3 );
         _test( des.lowest >= -1.0e-9 && des.highest <= inlet_saturation + 1.0e-9 );
         _test( tds.lowest >= -1.0e-9 && tds.highest <= inlet_saturation + 1.0e-9 );
         _test( des.in_place > 0. );
         _test( fabs( des.rate_in_place / des.carbonic_supply - 1. ) < rate_tolerance );
         _test( fabs( tds.rate_in_place / tds.carbonic_supply - 1. ) < rate_tolerance );
         _test( fabs( des.in_place / tds.in_place - 1. ) < des_tds_tolerance );

         // with capillary spreading (K grad Sn dpc/dS in the fluxes): bounds, and DES against TDS. The supply
         // computed above does not include the capillary flux, so the rates are not compared here.
         setup.capillarity = true;
         Outcome des_pc, tds_pc;
          {
            Square square( setup );
            square.Run( DES, intervals, interval );
            des_pc = square.Result();
          }
          {
            Square square( setup );
            square.Run( TDS, intervals, interval );
            tds_pc = square.Result();
          }
         cout <<"      with capillary spreading: saturation between "<< des_pc.lowest <<" and "<< des_pc.highest <<" (DES), "
              << tds_pc.lowest <<" and "<< tds_pc.highest <<" (TDS); carbonic phase in place "<< des_pc.in_place <<" m2 (DES), "
              << tds_pc.in_place <<" m2 (TDS); highest difference in saturation from the run without "<< des_pc.highestDifference( des ) <<"\n";
         _test( des_pc.lowest >= -1.0e-9 && des_pc.highest <= inlet_saturation + 1.0e-9 );
         _test( tds_pc.lowest >= -1.0e-9 && tds_pc.highest <= inlet_saturation + 1.0e-9 );
         _test( fabs( des_pc.in_place / tds_pc.in_place - 1. ) < des_tds_tolerance );
         _test( des_pc.highestDifference( des ) > 0. ); // the capillary term acts
      }
 }



namespace {

/// a closed box in which the phases segregate: 20 x 20 cells, saturation 0.5 everywhere unless set otherwise
Setup closedBox( bool capillarity )
{
    Setup setup;
    setup.length = box_length;
    setup.boundary = CLOSED;
    setup.gravity = true;
    setup.capillarity = capillarity;
    setup.initial_sn = []( double, double ) { return 0.5; };
    return setup;
}

Outcome runBox( const Setup& setup, Stepping stepping )
{
    Square square( setup );
    square.Run( stepping, gravity_intervals, gravity_interval );
    return square.Result();
}

/// spread of the saturation, to show that something has happened
double range( const Outcome& outcome ) { return outcome.highest - outcome.lowest; }

} // anonymous namespace




/**
    Gravity along a principal axis of the tensor, with and without capillary spreading.
    - k times the unit tensor against the scalar k;
    - horizontal permeability ten times the vertical one: the saturation varies with height only, so that the
      result must be that of the scalar problem with the vertical permeability.
*/
void DES2PhaseTensorPermeability_Test::Test_GravityAlongPrincipalAxis()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_GravityAlongPrincipalAxis\n";
    for ( const bool capillarity : { false, true } )
      for ( const Stepping stepping : { TDS, DES } ) {
           Setup scalar{ closedBox( capillarity ) };
           scalar.tensor = false;
           const Outcome reference{ runBox( scalar, stepping ) };

           Setup isotropic{ closedBox( capillarity ) };
           const Outcome with_unit_tensor{ runBox( isotropic, stepping ) };

           Setup layered{ closedBox( capillarity ) };
           layered.permeability = []( double, double ) { return Tensor2{ 10. * mean_permeability, 0., mean_permeability }; };
           const Outcome with_layered_tensor{ runBox( layered, stepping ) };

           cout <<"   "<< ( stepping == DES ? "DES" : "TDS" ) <<", "<< ( capillarity ? "with" : "without" )
                <<" capillary spreading: saturation between "<< reference.lowest <<" and "<< reference.highest
                <<" (scalar); highest difference in saturation: unit tensor "<< reference.highestDifference( with_unit_tensor )
                <<", kh = 10 kv "<< reference.highestDifference( with_layered_tensor )
                <<"; relative change of the volume in place "<< with_layered_tensor.in_place / ( 0.5 * porosity * box_length * box_length ) - 1. <<"\n";
           const double tolerance{ stepping == DES ? principal_tolerance_des : principal_tolerance_tds };
           _test( range( reference ) > 0.1 ); // the phases have begun to segregate
           _test( reference.highestDifference( with_unit_tensor ) < tolerance );
           if ( !capillarity ) _test( reference.highestDifference( with_layered_tensor ) < tolerance );
           else {
                // With capillary spreading the time increment of the layered case is shorter, because the horizontal
                // permeability enters the limit of the capillary term although nothing varies horizontally. The two
                // results then differ by their errors in time: the difference must be small and must shrink with
                // the Courant number.
                Setup scalar_fine{ scalar }, layered_fine{ layered };
                scalar_fine.courant = layered_fine.courant = courant_multiplier / 4.;
                const double fine{ runBox( scalar_fine, stepping ).highestDifference( runBox( layered_fine, stepping ) ) };
                cout <<"      kh = 10 kv with a quarter of the Courant number: highest difference in saturation "<< fine <<"\n";
                _test( reference.highestDifference( with_layered_tensor ) < layered_capillary_tolerance );
                _test( fine < 0.5 * reference.highestDifference( with_layered_tensor ) );
             }
           _test( fabs( with_layered_tensor.in_place / ( 0.5 * porosity * box_length * box_length ) - 1. ) < 1.0e-9 );
        }
 }




/**
    Gravity at 30 degrees from a principal axis. The tensor is diag( k, 1e-6 k ) or diag( 1e-6 k, k ): flow is
    possible along one mesh axis only, and the buoyancy flux is K g, i.e. the component of gravity along that axis
    times k. The result must be that of the scalar problem with the permeability k and with gravity along that axis
    at the strength of the component.

    (Until December 2026 the scheme took the buoyancy flux parallel to gravity with the magnitude of K g. That
    applies the component twice, and adds a flux along the axis of negligible permeability; the saturations of
    this test were then wrong by up to 0.85.)
*/
void DES2PhaseTensorPermeability_Test::Test_ObliqueGravity()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_ObliqueGravity\n";
    const double angle{ pi / 6. }; // of gravity from the negative y direction, towards positive x
    for ( const bool along_x : { true, false } )
      for ( const Stepping stepping : { TDS, DES } ) {
           Setup tensor{ closedBox( false ) };
           tensor.dip[0] = sin(angle);  tensor.dip[1] = -cos(angle);
           tensor.permeability = [along_x]( double, double ) {
               return along_x ? Tensor2{ mean_permeability, 0., 1.0e-6 * mean_permeability }
                              : Tensor2{ 1.0e-6 * mean_permeability, 0., mean_permeability }; };
           const Outcome with_tensor{ runBox( tensor, stepping ) };

           Setup scalar{ closedBox( false ) };
           scalar.tensor = false;
           scalar.dip[0] = along_x ? 1. : 0.;  scalar.dip[1] = along_x ? 0. : -1.;
           scalar.acceleration = standard_gravity * ( along_x ? sin(angle) : cos(angle) );
           const Outcome reference{ runBox( scalar, stepping ) };

           cout <<"   "<< ( stepping == DES ? "DES" : "TDS" ) <<", flow along "<< ( along_x ? "x" : "y" ) <<" only: saturation between "
                << reference.lowest <<" and "<< reference.highest <<" (scalar), "<< with_tensor.lowest <<" and "<< with_tensor.highest
                <<" (tensor); highest difference in saturation "<< reference.highestDifference( with_tensor ) <<"\n";
           _test( range( reference ) > 0.1 );
           _test( reference.highestDifference( with_tensor ) < ( stepping == DES ? oblique_tolerance_des : oblique_tolerance_tds ) );
        }
 }




/**
    The same physical problem in two orientations: a patch of high saturation in a closed box, a tensor whose axis
    of high permeability is 30 degrees from the sides of the box, gravity along a side, capillary spreading. In
    the second run the mesh, the tensor and gravity are rotated together by 25 degrees, so that the tensor and
    gravity have other components and the facets other normals. The saturations must be the same node by node.
*/
void DES2PhaseTensorPermeability_Test::Test_RotatedProblem()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_RotatedProblem\n";
    const double tilt{ pi / 6. }, rotation{ 25. * pi / 180. };
    for ( const bool capillarity : { false, true } )
      for ( const Stepping stepping : { TDS, DES } ) {
           Outcome outcome[2];
           for ( const bool rotate : { false, true } ) {
                Setup setup{ closedBox( capillarity ) };
                const double angle{ rotate ? rotation : 0. };
                setup.rotation = angle;
                setup.dip[0] = sin(angle);  setup.dip[1] = -cos(angle); // ( 0, -1 ) rotated by the angle
                setup.permeability = [tilt,angle]( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, tilt + angle ); };
                setup.initial_sn = []( double x, double y ) {
                    const double dx{ x - 0.35 * box_length }, dy{ y - 0.4 * box_length };
                    return dx*dx + dy*dy < 0.04 * box_length * box_length ? 0.7 : 0.2; };
                outcome[ rotate ? 1 : 0 ] = runBox( setup, stepping );
             }
           const double difference{ outcome[0].highestDifference( outcome[1] ) };
           cout <<"   "<< ( stepping == DES ? "DES" : "TDS" ) <<", "<< ( capillarity ? "with" : "without" )
                <<" capillary spreading: saturation between "<< outcome[0].lowest <<" and "<< outcome[0].highest
                <<"; carbonic phase in place "<< outcome[0].in_place <<" m2 and "<< outcome[1].in_place
                <<" m2 (rotated); highest difference in saturation "<< difference <<"\n";
           _test( outcome[0].sn.size() == outcome[1].sn.size() );
           _test( difference < ( stepping == DES ? rotation_tolerance_des : rotation_tolerance_tds ) );
        }
 }


/**
    Second order in space with a tensor: the comparisons of the other tests, with time-driven stepping. (With DES
    and second order, differences at rounding level grow to a few percent at single nodes of a front, so that only
    the volume in place is compared.)
*/
void DES2PhaseTensorPermeability_Test::Test_SecondOrderInSpace()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_SecondOrderInSpace\n";
    // displacement: unit tensor against scalar
    for ( const Stepping stepping : { TDS, DES } ) {
         Setup setup;
         setup.second_order = true;
         setup.permeability = heterogeneousIsotropic();
         Outcome outcome[2];
         for ( const bool tensor : { false, true } ) {
              setup.tensor = tensor;
              Square square( setup );
              square.Run( stepping, 4, 5.0e4 );
              outcome[ tensor ? 1 : 0 ] = square.Result();
           }
         cout <<"   displacement, "<< ( stepping == DES ? "DES" : "TDS" ) <<": carbonic phase in place "<< outcome[0].in_place <<" m2 (scalar), "
              << outcome[1].in_place <<" m2 (unit tensor); highest difference in saturation "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
         _test( outcome[0].in_place > 0. );
         if ( stepping == TDS ) _test( outcome[0].highestDifference( outcome[1] ) < equal_tolerance_tds );
         else                   _test( fabs( outcome[1].in_place / outcome[0].in_place - 1. ) < 1.0e-3 );
      }
    // segregation with capillary spreading: unit tensor against scalar
     {
        Setup scalar{ closedBox( true ) };
        scalar.second_order = true;
        scalar.tensor = false;
        Setup tensor{ closedBox( true ) };
        tensor.second_order = true;
        const Outcome reference{ runBox( scalar, TDS ) }, with_tensor{ runBox( tensor, TDS ) };
        cout <<"   segregation with capillary spreading, TDS: saturation between "<< reference.lowest <<" and "<< reference.highest
             <<"; highest difference in saturation, unit tensor against scalar "<< reference.highestDifference( with_tensor ) <<"\n";
        _test( range( reference ) > 0.1 );
        _test( reference.highestDifference( with_tensor ) < principal_tolerance_des );
     }
    // gravity oblique to the principal axes, flow along x only
     {
        const double angle{ pi / 6. };
        Setup tensor{ closedBox( false ) };
        tensor.second_order = true;
        tensor.dip[0] = sin(angle);  tensor.dip[1] = -cos(angle);
        tensor.permeability = []( double, double ) { return Tensor2{ mean_permeability, 0., 1.0e-6 * mean_permeability }; };
        Setup scalar{ closedBox( false ) };
        scalar.second_order = true;
        scalar.tensor = false;
        scalar.dip[0] = 1.;  scalar.dip[1] = 0.;
        scalar.acceleration = standard_gravity * sin(angle);
        const Outcome reference{ runBox( scalar, TDS ) }, with_tensor{ runBox( tensor, TDS ) };
        cout <<"   oblique gravity, flow along x only, TDS: saturation between "<< reference.lowest <<" and "<< reference.highest
             <<"; highest difference in saturation "<< reference.highestDifference( with_tensor ) <<"\n";
        _test( range( reference ) > 0.1 );
        _test( reference.highestDifference( with_tensor ) < oblique_tolerance_des );
     }
    // Rotated problem with gravity and capillary spreading. Unlike with first order, the two orientations do not
    // agree to rounding error: second order amplifies differences at rounding level (see Test_Threads(), where
    // two identical runs differ as well). The difference must be small and must shrink with the Courant number.
    double rotation_difference[2];
    for ( const int refinement : { 0, 1 } ) {
        const double tilt{ pi / 6. }, rotation{ 25. * pi / 180. };
        Outcome outcome[2];
        for ( const bool rotate : { false, true } ) {
             Setup setup{ closedBox( true ) };
             setup.second_order = true;
             if ( refinement == 1 ) setup.courant = courant_multiplier / 8.;
             const double angle{ rotate ? rotation : 0. };
             setup.rotation = angle;
             setup.dip[0] = sin(angle);  setup.dip[1] = -cos(angle);
             setup.permeability = [tilt,angle]( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, tilt + angle ); };
             setup.initial_sn = []( double x, double y ) {
                 const double dx{ x - 0.35 * box_length }, dy{ y - 0.4 * box_length };
                 return dx*dx + dy*dy < 0.04 * box_length * box_length ? 0.7 : 0.2; };
             outcome[ rotate ? 1 : 0 ] = runBox( setup, TDS );
          }
        rotation_difference[refinement] = outcome[0].highestDifference( outcome[1] );
        cout <<"   rotated problem, TDS"<< ( refinement == 1 ? ", an eighth of the Courant number" : "" ) <<": saturation between "
             << outcome[0].lowest <<" and "<< outcome[0].highest <<"; highest difference in saturation "<< rotation_difference[refinement] <<"\n";
     }
    _test( rotation_difference[0] < 0.1 );
    _test( rotation_difference[1] < max( 0.5 * rotation_difference[0], 2.0e-3 ) );
 }




/**
    What the scheme computes itself for a pressure solve against what this test computes.
*/
void DES2PhaseTensorPermeability_Test::Test_FlowPropertiesOfTheScheme()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_FlowPropertiesOfTheScheme\n";
    for ( const bool tensor : { false, true } ) {
         Setup setup{ closedBox( false ) };
         setup.tensor = tensor;
         setup.permeability = []( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, pi / 6. ); };
         setup.initial_sn = []( double x, double y ) { return 0.1 + 0.07 * x + 0.01 * y; };
         Square square( setup );
         double mobility_deviation{1.}, gravity_deviation{1.};
         square.FlowPropertyDeviation( mobility_deviation, gravity_deviation );
         cout <<"   "<< ( tensor ? "tensor" : "scalar" ) <<" permeability: highest relative difference of the mobility product "
              << mobility_deviation <<", of the gravity term "<< gravity_deviation <<"\n";
         _test( mobility_deviation < 1.0e-12 );
         _test( gravity_deviation < 1.0e-12 );
      }
 }




namespace {

// ---------------------------------------------------------------------------------------------------------------
// 3D
// ---------------------------------------------------------------------------------------------------------------

typedef array<array<double,3>,3> Matrix3;
typedef array<double,3> Vector3;

Matrix3 diagonal3( double a, double b, double c ) { return {{ {{ a, 0., 0. }}, {{ 0., b, 0. }}, {{ 0., 0., c }} }}; }

Matrix3 product( const Matrix3& a, const Matrix3& b )
{
    Matrix3 c{};
    for ( size_t i{0}; i<3; ++i ) for ( size_t j{0}; j<3; ++j ) for ( size_t k{0}; k<3; ++k ) c[i][j] += a[i][k] * b[k][j];
    return c;
}

Matrix3 transposed( const Matrix3& a )
{
    Matrix3 t{};
    for ( size_t i{0}; i<3; ++i ) for ( size_t j{0}; j<3; ++j ) t[i][j] = a[j][i];
    return t;
}

Vector3 applied( const Matrix3& a, const Vector3& v )
{
    Vector3 r{};
    for ( size_t i{0}; i<3; ++i ) for ( size_t j{0}; j<3; ++j ) r[i] += a[i][j] * v[j];
    return r;
}

/// rotation by 'angle' (radians) about the axis (ax,ay,az)
Matrix3 rotationAbout( double ax, double ay, double az, double angle )
{
    const double length{ sqrt( ax*ax + ay*ay + az*az ) };
    const double x{ ax/length }, y{ ay/length }, z{ az/length }, c{ cos(angle) }, s{ sin(angle) }, C{ 1. - c };
    return {{ {{ c + x*x*C,   x*y*C - z*s, x*z*C + y*s }},
              {{ y*x*C + z*s, c + y*y*C,   y*z*C - x*s }},
              {{ z*x*C - y*s, z*y*C + x*s, c + z*z*C   }} }};
}

/// tensor with the principal values k1, k2, k3 along the columns of the rotation q
Matrix3 tensorWithAxes( const Matrix3& q, double k1, double k2, double k3 )
{
    return product( product( q, diagonal3( k1, k2, k3 ) ), transposed( q ) );
}

/// principal axes oblique to all coordinate axes
Matrix3 obliqueAxes() { return rotationAbout( 1., 2., 3., 40. * pi / 180. ); }

const double cube_length{ 3. };                 // m; create_Hexahedra_VSet makes 3 x 3 x 3 unit cubes
const double cube_interval{ 1.0e5 };            // s
const size_t cube_intervals{ 4 };
const char*  prism_model_name{ "prism_test" };
const char*  prism_variables_file{ "DES2PhaseTransportPrismModel_Test-variables.txt" };
const double prism_inlet_pressure_threshold{ 1.9e6 }; // Pa; LEFT is at 2 MPa, RIGHT at 1.5 MPa (configuration file)

typedef DES2PhaseSlightlyCompressibleTransport<3U,FlowFunctionsModule1> Transport3;

void setFluidProperties( Model<3U>& model, double acceleration )
{
    const pair<const char*,double> properties[] = {
        { "thickness", 1. },
        { "fluid volume source", 0. },               { "nodal fluid volume source", 0. },
        { "saturation carbonic phase", 0. },         { "saturation aqueous phase", 1. },
        { "viscosity carbonic phase", viscosity_carbonic },  { "viscosity aqueous phase", viscosity_aqueous },
        { "density carbonic phase", density_carbonic },  { "density aqueous phase", density_aqueous },
        { "residual saturation aqueous phase", 0. }, { "residual saturation carbonic phase", 0. },
        { "brooks corey parameter", 3. },            { "entry pressure", 300. },
        { "acceleration gravity", acceleration } };
    for ( const auto& property : properties ) model.InputPropertyValue( property.first, makeScalar(PLAIN,property.second) );
}

/// Mobility products (scalar and tensor) and gravity term K dip g ( lambda_w rho_w + lambda_n rho_n ) of all
/// elements; with DES the mobilities are those of the model time. thickness = 1.
void updateFlowProperties( Model<3U>& model, FlowFunctionsModule1<3U>& flow_functions, const Transport3* transport, bool des, double time,
                           bool tensor, bool gravity, double acceleration, const Vector3& dip )
{
    auto& database( model.Database() );
    const Index sn_key( database.StorageKey("saturation carbonic phase") ), sw_key( database.StorageKey("saturation aqueous phase") );
    const Index k_key( database.StorageKey("permeability") ), mob_key( database.StorageKey("total mobility permeability product") );
    const INDEX<TENSOR,ELEMENT> kk_key( database.StorageKey("tensor permeability") );
    const INDEX<TENSOR,ELEMENT> tensor_mob_key( database.StorageKey("tensor total mobility permeability product") );
    const INDEX<VECTOR,ELEMENT> gt_key( database.StorageKey("gravity term") );
    Region<3U>& domain( model.Region("Model") );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      if ( (*nit)->Status( sw_key ) != DIRICH )
        (*nit)->Store( sw_key, makeScalar( (*nit)->Status( sw_key ), 1. - (*nit)->Read( sn_key ) ) );
    for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
         double sw{0.};
         for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) {
              const Node<3U>* const node( (*eit)->N(i) );
              sw += 1. - ( des && transport ? transport->SynchronizedSaturation( node, time ) : node->Read( sn_key ) );
           }
         sw /= static_cast<double>( (*eit)->Nodes() );
         const double mobility_w{ flow_functions.krw_at( *eit, sw ) / viscosity_aqueous };
         const double mobility_n{ flow_functions.krn_at( *eit, sw ) / viscosity_carbonic };
         const double k{ (*eit)->Read( k_key ) };
         (*eit)->Store( mob_key, makeScalar( PLAIN, k * ( mobility_w + mobility_n ) ) );
         TensorVariable<3U> kk;
         (*eit)->Read( kk_key, kk );
         VectorVariable<3U> term(PLAIN,0.);
         if ( gravity ) {
              const double weight{ acceleration * ( mobility_w * density_aqueous + mobility_n * density_carbonic ) };
              for ( uint32_t i{0U}; i<3U; ++i ) {
                   if ( tensor ) for ( uint32_t j{0U}; j<3U; ++j ) term(i) += weight * kk(i,j) * dip[j];
                   else term(i) = weight * k * dip[i];
                }
           }
         (*eit)->Store( gt_key, term );
         kk *= mobility_w + mobility_n;
         (*eit)->Store( tensor_mob_key, kk );
      }
}

/// Galerkin finite elements with the conductance the scheme uses, and the gravity term on the right-hand side
void solvePressure( Model<3U>& model, bool tensor, bool gravity )
{
    EigenSolver  solver; // direct solve
    PDE_Integrator<3U,Element>       pressure( solver );
    NumIntegral_dNT_lhsop_dN_dV<3U>  conductance( model.Database(),
                                                  tensor ? "tensor total mobility permeability product" : "total mobility permeability product",
                                                  "fluid pressure", "fluid pressure" );
    NumIntegral_NT_rhsop_N_dV<3U>    source( model.Database(), "fluid volume source", "fluid pressure" );
    NumIntegral_dNT_op_dV<3U>        gravity_term( model.Database(), "gravity term", "fluid pressure" );
    pressure.Add( &conductance );
    pressure.Add( &source );
    if ( gravity ) pressure.Add( &gravity_term );
    model.Apply( pressure );
}

void storeTensor( Element<3U>* element, const Matrix3& k, Model<3U>& model )
{
    const INDEX<TENSOR,ELEMENT> kk_key( model.Database().StorageKey("tensor permeability") );
    TensorVariable<3U> kk(PLAIN,0.);
    for ( uint32_t i{0U}; i<3U; ++i ) for ( uint32_t j{0U}; j<3U; ++j ) kk(i,j) = k[i][j];
    element->Store( kk_key, kk );
}

/// saturation statistics, volume in place, rate of change in place, carbonic supply from the nodes of fixed
/// saturation and flux imbalance of the interior finite volumes; the saturations are appended in the order of 'nodes'
void evaluate( Model<3U>& model, Transport3& transport, FlowFunctionsModule1<3U>& flow_functions, const vector<Node<3U>*>& nodes,
               bool des, double time, Outcome& outcome )
{
    auto& database( model.Database() );
    const Index sn_key( database.StorageKey("saturation carbonic phase") ), pv_key( database.StorageKey("FV pore volume") );
    const Index rate_key( database.StorageKey("variation rate nonwetting phase") ), source_key( database.StorageKey("nodal fluid volume source") );
    for ( Node<3U>* node : nodes ) {
         const double sn{ des ? transport.SynchronizedSaturation( node, time ) : node->Read( sn_key ) };
         const double pv{ node->Read( pv_key ) };
         outcome.sn.push_back( sn );
         outcome.in_place += sn * pv;
         outcome.lowest = min( outcome.lowest, sn );
         outcome.highest = max( outcome.highest, sn );
         outcome.rate_in_place += ( node->Read( source_key ) - node->Read( rate_key ) ) * pv;
         if ( !node->AtBoundary() ) {
              double throughflow{0.};
              const double balance{ transport.ComputeFluxBalance( node, &throughflow ) };
              if ( throughflow > 0. ) outcome.highest_imbalance = max( outcome.highest_imbalance, fabs(balance) / throughflow );
           }
      }
    const auto fractional_flow = [&flow_functions]( Element<3U>* element, double sn ) {
         const double mobility_n{ flow_functions.krn_at( element, 1. - sn ) / viscosity_carbonic };
         const double mobility_w{ flow_functions.krw_at( element, 1. - sn ) / viscosity_aqueous };
         return mobility_n / ( mobility_n + mobility_w ); };
    Region<3U>& domain( model.Region("Model") );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
         Node<3U>* const node( *nit );
         if ( node->Status( sn_key ) != DIRICH ) continue;
         for ( uint32_t t{0U}; t<node->Parents(); ++t ) {
              Element<3U>* const element( node->Parent(t) );
              const uint32_t sector( node->ParentNodeNumber(t) );
              for ( uint32_t i{0U}; i<element->FV()->FacetsPerSector( sector ); ++i ) {
                   const uint32_t facet( element->FV()->FacetSurroundingSector( sector, i ) );
                   const uint32_t inside( element->FV()->InsideNode( facet ) ), outside( element->FV()->OutsideNode( facet ) );
                   const Node<3U>* const other( element->N( sector == inside ? outside : inside ) );
                   if ( other->Status( sn_key ) == DIRICH ) continue;
                   const double leaving{ ( sector == inside ? 1. : -1. ) * transport.FacetFlux( element, facet ) };
                   outcome.carbonic_supply += leaving * fractional_flow( element, leaving > 0. ? node->Read( sn_key ) : other->Read( sn_key ) );
                }
           }
      }
}

/// highest relative deviation of 'total velocity' from - K grad p / viscosity of water for a pressure gradient of
/// 'gradient' Pa/m along the negative x direction (single-phase state)
double velocityDeviation( Model<3U>& model, double gradient )
{
    const INDEX<VECTOR,ELEMENT> v_key( model.Database().StorageKey("total velocity") );
    const INDEX<TENSOR,ELEMENT> kk_key( model.Database().StorageKey("tensor permeability") );
    const Region<3U>& domain( model.Region("Model") );
    double deviation{0.};
    for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
         TensorVariable<3U> kk;
         (*eit)->Read( kk_key, kk );
         VectorVariable<3U> v;
         (*eit)->Read( v_key, v );
         double expected[3], magnitude{0.};
         for ( uint32_t k{0U}; k<3U; ++k ) { expected[k] = kk(k,0) * gradient / viscosity_aqueous;  magnitude += expected[k] * expected[k]; }
         for ( uint32_t k{0U}; k<3U; ++k ) deviation = max( deviation, fabs( v(k) - expected[k] ) / sqrt(magnitude) );
      }
    return deviation;
}


struct Setup3 {
    bool     skewed = false;
    bool     tensor = true;
    bool     capillarity = false;
    bool     gravity = false;
    bool     second_order = false;
    size_t   threads = 1;                                 // for the rates of change (OpenMP)
    double   courant = courant_multiplier;
    Boundary boundary = CLOSED;
    double   acceleration = standard_gravity;
    Vector3  dip{{ 0., -1., 0. }};                        // direction of gravity; y is elevation
    bool     rotated = false;
    Matrix3  rotation = diagonal3( 1., 1., 1. );          // of the mesh about the origin
    function<Matrix3(double,double,double)> permeability =
        []( double, double, double ) { return diagonal3( mean_permeability, mean_permeability, mean_permeability ); };
    function<double(double,double,double)>  initial_sn = []( double, double, double ) { return 0.; }; // in unrotated coordinates
};


/// a cube of 3 x 3 x 3 hexahedra
class Cube {
  public:
    explicit Cube( const Setup3& setup ) : setup_( setup )
     {
        create_Hexahedra_VSet( vset_, setup_.skewed );
        if ( setup_.rotated ) { // the same mesh, rotated about the origin (node numbering of create_Hexahedra_VSet)
             deque<double> x( 64 ), y( 64 ), z( 64 );
             for ( size_t k{0}; k<4; ++k ) for ( size_t j{0}; j<4; ++j ) for ( size_t i{0}; i<4; ++i ) {
                  const Vector3 r{ applied( setup_.rotation, Vector3{{ static_cast<double>(i), static_cast<double>(j), static_cast<double>(k) }} ) };
                  x[ 16*k + 4*j + i ] = r[0];  y[ 16*k + 4*j + i ] = r[1];  z[ 16*k + 4*j + i ] = r[2];
               }
             vset_.AddXYZ( x, y, z );
          }
        model_.reset( new Model<3U>( vset_, variables_file ) );
        setFluidProperties( *model_, setup_.acceleration );
        model_->InputPropertyValue( "porosity", makeScalar(PLAIN,porosity) );
        model_->InputPropertyValue( "fluid pressure", makeScalar(PLAIN,0.) );
        model_->InputPropertyValue( "permeability", makeScalar(PLAIN,mean_permeability) );
        model_->InputPropertyValue( "vertical permeability", makeScalar(PLAIN,mean_permeability) );

        auto& database( model_->Database() );
        const Index sn_key( database.StorageKey("saturation carbonic phase") ), sw_key( database.StorageKey("saturation aqueous phase") );
        const Index p_key( database.StorageKey("fluid pressure") ), k_key( database.StorageKey("permeability") );
        const Index kv_key( database.StorageKey("vertical permeability") );
        const INDEX<VECTOR,ELEMENT> dip_key( database.StorageKey("dip vector") );
        VectorVariable<3U> dip(PLAIN,0.);
        for ( uint32_t k{0U}; k<3U; ++k ) dip(k) = setup_.dip[k];

        Region<3U>& domain( model_->Region("Model") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             Vector3 centre{};
             for ( uint32_t i{0U}; i<(*eit)->Nodes(); ++i ) {
                  const Vector3 u{ Unrotated( (*eit)->N(i) ) };
                  for ( size_t k{0}; k<3; ++k ) centre[k] += u[k] / (*eit)->Nodes();
               }
             const Matrix3 k{ setup_.permeability( centre[0], centre[1], centre[2] ) };
             (*eit)->Store( k_key,  makeScalar(PLAIN,k[0][0]) );
             (*eit)->Store( kv_key, makeScalar(PLAIN,k[0][0]) );
             storeTensor( *eit, k, *model_ );
             (*eit)->Store( dip_key, dip );
          }
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const Vector3 u{ Unrotated( *nit ) };
             const double sn_initial{ setup_.initial_sn( u[0], u[1], u[2] ) };
             (*nit)->Store( sn_key, makeScalar(PLAIN,sn_initial) );
             (*nit)->Store( sw_key, makeScalar(PLAIN,1.-sn_initial) );
             const bool on_boundary{ (*nit)->AtBoundary() != NOT };
             if ( setup_.boundary == CLOSED ) { // the pressure is fixed at the origin
                  if ( fabs(u[0]) + fabs(u[1]) + fabs(u[2]) < 1.0e-6 ) (*nit)->Store( p_key, makeScalar(DIRICH,1.0e7) );
               }
             else if ( setup_.boundary == LINEAR_PRESSURE ) {
                  if ( on_boundary ) (*nit)->Store( p_key, makeScalar( DIRICH, inlet_pressure * ( 1. - (*nit)->Coordinate()[0] / cube_length ) ) );
               }
             else if ( on_boundary && u[0] < 0.5 ) {
                  (*nit)->Store( p_key,  makeScalar(DIRICH,inlet_pressure) );
                  (*nit)->Store( sn_key, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key, makeScalar(DIRICH,1.-inlet_saturation) );
               }
             else if ( on_boundary && u[0] > cube_length - 0.5 ) {
                  (*nit)->Store( p_key,  makeScalar(DIRICH,0.) );
                  (*nit)->Store( sn_key, makeScalar(DIRICH,0.) );
                  (*nit)->Store( sw_key, makeScalar(DIRICH,1.) );
               }
          }
        flow_functions_.reset( new FlowFunctionsModule1<3U>( database, setup_.acceleration ) );
        updateFlowProperties( *model_, *flow_functions_, nullptr, false, 0., setup_.tensor, setup_.gravity, setup_.acceleration, setup_.dip );
        solvePressure( *model_, setup_.tensor, setup_.gravity );
        transport_.reset( new Transport3( *model_, "Model", setup_.gravity, setup_.capillarity, setup_.courant, pep_parameter, 1.,
                                          setup_.tensor, setup_.second_order, *flow_functions_ ) );
     }

    void Run( Stepping stepping, size_t intervals, double interval )
     {
        des_ = stepping == DES;
        for ( size_t i{0}; i<intervals; ++i ) {
             updateFlowProperties( *model_, *flow_functions_, transport_.get(), des_, time_, setup_.tensor, setup_.gravity, setup_.acceleration, setup_.dip );
             solvePressure( *model_, setup_.tensor, setup_.gravity );
             if ( des_ ) transport_->AdvectVariable_DES( interval, time_ + interval, setup_.threads );
             else        transport_->AdvectVariable_TDS( interval, setup_.threads );
             time_ += interval;
          }
     }

    /// the free nodes in the order of their position in the unrotated mesh
    Outcome Result()
     {
        const Index sn_key( model_->Database().StorageKey("saturation carbonic phase") );
        Region<3U>& domain( model_->Region("Model") );
        vector<Node<3U>*> nodes;
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( sn_key ) != DIRICH ) nodes.push_back( *nit );
        const auto key = [this]( const Node<3U>* node ) {
             const Vector3 u{ Unrotated( node ) };
             return array<long,3>{{ lround(u[0]), lround(u[1]), lround(u[2]) }}; };
        sort( nodes.begin(), nodes.end(), [&key]( const Node<3U>* a, const Node<3U>* b ) { return key(a) < key(b); } );
        Outcome outcome;
        evaluate( *model_, *transport_, *flow_functions_, nodes, des_, time_, outcome );
        return outcome;
     }

    double VelocityDeviation() { return velocityDeviation( *model_, inlet_pressure / cube_length ); }

  private:
    Vector3 Unrotated( const Node<3U>* node ) const
     {
        const Vector3 x{{ node->Coordinate()[0], node->Coordinate()[1], node->Coordinate()[2] }};
        return setup_.rotated ? applied( transposed( setup_.rotation ), x ) : x;
     }

    const Setup3                            setup_;
    VSet<3U>                                vset_;
    unique_ptr<Model<3U> >                  model_;
    unique_ptr<FlowFunctionsModule1<3U> >   flow_functions_;
    unique_ptr<Transport3>                  transport_;
    double time_ = 0.;
    bool   des_ = false;
};

Outcome runCube( const Setup3& setup, Stepping stepping )
{
    Cube cube( setup );
    cube.Run( stepping, cube_intervals, cube_interval );
    return cube.Result();
}


/// the prism_test model with a permeability tensor
class PrismTensorModel {
  public:
    /// @param boundary  LEFT_TO_RIGHT: the pressures of the configuration file on LEFT and RIGHT, carbonic phase
    ///                  injected across LEFT; LINEAR_PRESSURE: a pressure linear in x on the whole boundary
    /// @param permeability  tensor of an element from the scalar permeability of the configuration file
    PrismTensorModel( Boundary boundary, bool tensor, const function<Matrix3(double)>& permeability,
                      bool second_order=false, size_t threads=1 ) : tensor_( tensor ), threads_( threads )
     {
        model_.reset( new ANSYS_Model3D( prism_model_name, prism_variables_file, true /* binary .dat file */ ) );
        setFluidProperties( *model_, standard_gravity );
        InputDataManager<3U>   configuration;
        ComputationalSettings  run_settings;
        configuration.ConfigureFromFile( *model_, prism_model_name, false, true, true, true, true, true, run_settings );

        auto& database( model_->Database() );
        const Index sn_key( database.StorageKey("saturation carbonic phase") ), sw_key( database.StorageKey("saturation aqueous phase") );
        const Index p_key( database.StorageKey("fluid pressure") ), k_key( database.StorageKey("permeability") );
        const Index kv_key( database.StorageKey("vertical permeability") );
        Region<3U>& domain( model_->Region("Model") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit ) {
             const Matrix3 k{ permeability( (*eit)->Read( k_key ) ) };
             (*eit)->Store( kv_key, makeScalar( PLAIN, (*eit)->Read( k_key ) ) );
             storeTensor( *eit, k, *model_ );
          }
        double x_min{ 1.0e300 }, x_max{ -1.0e300 };
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             x_min = min( x_min, (*nit)->Coordinate()[0] );
             x_max = max( x_max, (*nit)->Coordinate()[0] );
          }
        length_ = x_max - x_min;
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             if ( boundary == LINEAR_PRESSURE ) {
                  if ( (*nit)->AtBoundary() != NOT )
                    (*nit)->Store( p_key, makeScalar( DIRICH, inlet_pressure * ( 1. - ( (*nit)->Coordinate()[0] - x_min ) / length_ ) ) );
               }
             else if ( (*nit)->Status( p_key ) == DIRICH && (*nit)->Read( p_key ) > prism_inlet_pressure_threshold ) {
                  (*nit)->Store( sn_key, makeScalar(DIRICH,inlet_saturation) );
                  (*nit)->Store( sw_key, makeScalar(DIRICH,1.-inlet_saturation) );
               }
          }
        flow_functions_.reset( new FlowFunctionsModule1<3U>( database, standard_gravity ) );
        const Vector3 dip{{ 0., -1., 0. }};
        updateFlowProperties( *model_, *flow_functions_, nullptr, false, 0., tensor_, false, standard_gravity, dip );
        solvePressure( *model_, tensor_, false );
        transport_.reset( new Transport3( *model_, "Model", false, false, courant_multiplier, pep_parameter, 1., tensor_, second_order,
                                          *flow_functions_ ) );
     }

    Transport3& Scheme() { return *transport_; }

    void RunDES( size_t intervals, double interval )
     {
        const Vector3 dip{{ 0., -1., 0. }};
        for ( size_t i{0}; i<intervals; ++i ) {
             updateFlowProperties( *model_, *flow_functions_, transport_.get(), true, time_, tensor_, false, standard_gravity, dip );
             solvePressure( *model_, tensor_, false );
             transport_->AdvectVariable_DES( interval, time_ + interval, threads_ );
             time_ += interval;
          }
        des_ = true;
     }

    /// the free nodes in the order of their coordinates
    Outcome Result()
     {
        const Index sn_key( model_->Database().StorageKey("saturation carbonic phase") );
        Region<3U>& domain( model_->Region("Model") );
        vector<Node<3U>*> nodes;
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( (*nit)->Status( sn_key ) != DIRICH ) nodes.push_back( *nit );
        sort( nodes.begin(), nodes.end(), []( const Node<3U>* a, const Node<3U>* b ) {
                  for ( uint32_t k{0U}; k<3U; ++k )
                    if ( a->Coordinate()[k] != b->Coordinate()[k] ) return a->Coordinate()[k] < b->Coordinate()[k];
                  return false; } );
        Outcome outcome;
        evaluate( *model_, *transport_, *flow_functions_, nodes, des_, time_, outcome );
        return outcome;
     }

    double VelocityDeviation() { return velocityDeviation( *model_, inlet_pressure / length_ ); }

  private:
    const bool                              tensor_;
    const size_t                            threads_;
    unique_ptr<Model<3U> >                  model_;
    unique_ptr<FlowFunctionsModule1<3U> >   flow_functions_;
    unique_ptr<Transport3>                  transport_;
    double length_ = 0., time_ = 0.;
    bool   des_ = false;
};

} // anonymous namespace




/**
    3D, hexahedra.
*/
void DES2PhaseTensorPermeability_Test::Test_Hexahedra()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_Hexahedra\n";

    // 1. unit tensor against scalar: displacement along x; segregation with capillary spreading
    for ( const Stepping stepping : { TDS, DES } ) {
         Setup3 displacement;
         displacement.boundary = LEFT_TO_RIGHT;
         Setup3 segregation;
         segregation.gravity = segregation.capillarity = true;
         segregation.initial_sn = []( double, double, double ) { return 0.5; };
         int test{0};
         for ( Setup3 setup : { displacement, segregation } ) {
              const double interval{ test == 0 ? 100. : cube_interval };
              Outcome outcome[2];
              for ( const bool tensor : { false, true } ) {
                   setup.tensor = tensor;
                   Cube cube( setup );
                   cube.Run( stepping, cube_intervals, interval );
                   outcome[ tensor ? 1 : 0 ] = cube.Result();
                }
              cout <<"   "<< ( test == 0 ? "displacement" : "segregation with capillary spreading" ) <<", "<< ( stepping == DES ? "DES" : "TDS" )
                   <<": saturation between "<< outcome[0].lowest <<" and "<< outcome[0].highest
                   <<"; highest difference in saturation, unit tensor against scalar "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
              _test( range( outcome[0] ) > 0.05 );
              _test( outcome[0].highestDifference( outcome[1] ) < ( stepping == DES ? principal_tolerance_des : principal_tolerance_tds ) );
              ++test;
           }
      }

    // 2. uniform tensor with principal axes oblique to all mesh axes, linear pressure on the boundary
    for ( const bool skewed : { false, true } ) {
         Setup3 setup;
         setup.skewed = skewed;
         setup.boundary = LINEAR_PRESSURE;
         setup.permeability = []( double, double, double ) {
             return tensorWithAxes( obliqueAxes(), mean_permeability, 0.3 * mean_permeability, 0.1 * mean_permeability ); };
         Cube cube( setup );
         const double deviation{ cube.VelocityDeviation() };
         const Outcome outcome{ cube.Result() };
         cout <<"   uniform oblique tensor, "<< ( skewed ? "skewed" : "regular" ) <<" mesh: highest deviation of the velocity from - K grad p / viscosity "
              << deviation <<" (relative); highest flux imbalance / throughflow "<< outcome.highest_imbalance <<"\n";
         _test( deviation < velocity_tolerance );
         _test( outcome.highest_imbalance < flux_balance_tolerance );
      }

    // 3. gravity at 30 degrees from the vertical in the x-y plane; flow is possible along x only
     {
        const double angle{ pi / 6. };
        Setup3 tensor;
        tensor.gravity = true;
        tensor.initial_sn = []( double, double, double ) { return 0.5; };
        tensor.dip = Vector3{{ sin(angle), -cos(angle), 0. }};
        tensor.permeability = []( double, double, double ) { return diagonal3( mean_permeability, 1.0e-6 * mean_permeability, 1.0e-6 * mean_permeability ); };
        Setup3 scalar;
        scalar.tensor = false;
        scalar.gravity = true;
        scalar.initial_sn = tensor.initial_sn;
        scalar.dip = Vector3{{ 1., 0., 0. }};
        scalar.acceleration = standard_gravity * sin(angle);
        const Outcome reference{ runCube( scalar, TDS ) }, with_tensor{ runCube( tensor, TDS ) };
        cout <<"   oblique gravity, flow along x only, TDS: saturation between "<< reference.lowest <<" and "<< reference.highest
             <<" (scalar), "<< with_tensor.lowest <<" and "<< with_tensor.highest <<" (tensor); highest difference in saturation "
             << reference.highestDifference( with_tensor ) <<"\n";
        _test( range( reference ) > 0.05 );
        _test( reference.highestDifference( with_tensor ) < oblique_tolerance_des );
     }

    // 4. the same problem in two orientations: oblique tensor, gravity, capillary spreading, a region of high saturation
    for ( const Stepping stepping : { TDS, DES } ) {
         const Matrix3 rotation{ rotationAbout( 2., -1., 1.5, 25. * pi / 180. ) };
         Outcome outcome[2];
         for ( const bool rotate : { false, true } ) {
              Setup3 setup;
              setup.gravity = setup.capillarity = true;
              const Matrix3 r{ rotate ? rotation : diagonal3( 1., 1., 1. ) };
              setup.rotated = rotate;
              setup.rotation = r;
              setup.dip = applied( r, Vector3{{ 0., -1., 0. }} );
              setup.permeability = [r]( double, double, double ) {
                  return tensorWithAxes( product( r, obliqueAxes() ), mean_permeability, 0.3 * mean_permeability, 0.1 * mean_permeability ); };
              setup.initial_sn = []( double x, double y, double z ) { return x + y + 0.5 * z < 3.2 ? 0.7 : 0.2; };
              outcome[ rotate ? 1 : 0 ] = runCube( setup, stepping );
           }
         cout <<"   rotated problem, "<< ( stepping == DES ? "DES" : "TDS" ) <<": saturation between "<< outcome[0].lowest <<" and "<< outcome[0].highest
              <<"; carbonic phase in place "<< outcome[0].in_place <<" m3 and "<< outcome[1].in_place
              <<" m3 (rotated); highest difference in saturation "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
         _test( outcome[0].sn.size() == outcome[1].sn.size() );
         _test( outcome[0].highestDifference( outcome[1] ) < ( stepping == DES ? rotation_tolerance_des : rotation_tolerance_tds ) );
      }
 }




/**
    3D, tetrahedra, prisms and pyramids.
*/
void DES2PhaseTensorPermeability_Test::Test_PrismModel()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_PrismModel\n";
    const Matrix3 axes( obliqueAxes() );

    // 1. uniform oblique tensor, linear pressure on the boundary
     {
        PrismTensorModel model( LINEAR_PRESSURE, true, [&axes]( double ) {
            return tensorWithAxes( axes, mean_permeability, 0.3 * mean_permeability, 0.1 * mean_permeability ); } );
        const double deviation{ model.VelocityDeviation() };
        const Outcome outcome{ model.Result() };
        cout <<"   uniform oblique tensor: highest deviation of the velocity from - K grad p / viscosity "<< deviation
             <<" (relative); highest flux imbalance / throughflow "<< outcome.highest_imbalance <<"\n";
        _test( deviation < 1.0e-7 );
        _test( outcome.highest_imbalance < flux_balance_tolerance );
     }

    // 2. unit tensor against scalar, displacement with DES
     {
        Outcome outcome[2];
        for ( const bool tensor : { false, true } ) {
             PrismTensorModel model( LEFT_TO_RIGHT, tensor, []( double k ) { return diagonal3( k, k, k ); } );
             model.RunDES( 2, 100. );
             outcome[ tensor ? 1 : 0 ] = model.Result();
          }
        cout <<"   displacement, DES: carbonic phase in place "<< outcome[0].in_place <<" m3 (scalar), "<< outcome[1].in_place
             <<" m3 (unit tensor); highest difference in saturation "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
        _test( outcome[0].in_place > 0. );
        _test( outcome[0].highestDifference( outcome[1] ) < principal_tolerance_des );
     }

    // 3. anisotropic matrix (oblique axes), isotropic fractures
     {
        PrismTensorModel model( LEFT_TO_RIGHT, true, [&axes]( double k ) {
            return k > 5.0e-11 ? diagonal3( k, k, k ) : tensorWithAxes( axes, 3. * k, k, 0.3 * k ); } );
        // one interval: after a new pressure the finite volumes keep the fluxes of the old one until their next
        // event, so that the rate of change and the supply computed here from the new pressure differ slightly
        model.RunDES( 1, 400. );
        const Outcome outcome{ model.Result() };
        model.Scheme().SetConservativeFacetFluxes( false );
        const double imbalance_without{ model.Result().highest_imbalance };
        cout <<"   anisotropic matrix, isotropic fractures, DES: highest flux imbalance / throughflow "<< outcome.highest_imbalance
             <<" (with the velocity at the barycentre instead: "<< imbalance_without <<"); saturation between "<< outcome.lowest <<" and "
             << outcome.highest <<"\n      rate of change in place "<< outcome.rate_in_place <<" m3/s, carbonic phase supplied "
             << outcome.carbonic_supply <<" m3/s, relative difference "<< outcome.rate_in_place / outcome.carbonic_supply - 1. <<"\n";
        _test( outcome.highest_imbalance < flux_balance_tolerance );
        _test( imbalance_without > 1.0e-3 );
        _test( outcome.lowest >= -1.0e-9 && outcome.highest <= inlet_saturation + 1.0e-9 );
        _test( outcome.in_place > 0. );
        _test( fabs( outcome.rate_in_place / outcome.carbonic_supply - 1. ) < rate_tolerance );
     }
 }



namespace {

/// the rotated problem of Test_Hexahedra(): oblique tensor, gravity, capillary spreading, a region of high saturation
Setup3 obliqueCubeProblem( bool rotate )
{
    Setup3 setup;
    setup.gravity = setup.capillarity = true;
    const Matrix3 r{ rotate ? rotationAbout( 2., -1., 1.5, 25. * pi / 180. ) : diagonal3( 1., 1., 1. ) };
    setup.rotated = rotate;
    setup.rotation = r;
    setup.dip = applied( r, Vector3{{ 0., -1., 0. }} );
    setup.permeability = [r]( double, double, double ) {
        return tensorWithAxes( product( r, obliqueAxes() ), mean_permeability, 0.3 * mean_permeability, 0.1 * mean_permeability ); };
    setup.initial_sn = []( double x, double y, double z ) { return x + y + 0.5 * z < 3.2 ? 0.7 : 0.2; };
    return setup;
}

/// the rotated problem of Test_RotatedProblem(), unrotated: tensor at 30 degrees, gravity, capillary spreading
Setup obliqueBoxProblem()
{
    Setup setup{ closedBox( true ) };
    setup.permeability = []( double, double ) { return rotated( mean_permeability, 0.1 * mean_permeability, pi / 6. ); };
    setup.initial_sn = []( double x, double y ) {
        const double dx{ x - 0.35 * box_length }, dy{ y - 0.4 * box_length };
        return dx*dx + dy*dy < 0.04 * box_length * box_length ? 0.7 : 0.2; };
    return setup;
}

} // anonymous namespace




/**
    Second order in space with a tensor in 3D: the comparisons of Test_Hexahedra() and Test_PrismModel().
*/
void DES2PhaseTensorPermeability_Test::Test_SecondOrderIn3D()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_SecondOrderIn3D\n";

    // 1. hexahedra, unit tensor against scalar: displacement along x; segregation with capillary spreading
     {
        Setup3 displacement;
        displacement.boundary = LEFT_TO_RIGHT;
        Setup3 segregation;
        segregation.gravity = segregation.capillarity = true;
        segregation.initial_sn = []( double, double, double ) { return 0.5; };
        int test{0};
        for ( Setup3 setup : { displacement, segregation } ) {
             setup.second_order = true;
             Outcome outcome[2];
             for ( const bool tensor : { false, true } ) {
                  setup.tensor = tensor;
                  Cube cube( setup );
                  cube.Run( TDS, cube_intervals, test == 0 ? 100. : cube_interval );
                  outcome[ tensor ? 1 : 0 ] = cube.Result();
               }
             cout <<"   hexahedra, "<< ( test == 0 ? "displacement" : "segregation with capillary spreading" ) <<", TDS: saturation between "
                  << outcome[0].lowest <<" and "<< outcome[0].highest <<"; highest difference in saturation, unit tensor against scalar "
                  << outcome[0].highestDifference( outcome[1] ) <<"\n";
             _test( range( outcome[0] ) > 0.05 );
             _test( outcome[0].highestDifference( outcome[1] ) < principal_tolerance_des );
             ++test;
          }
     }

    // 2. hexahedra, gravity at 30 degrees from the vertical, flow along x only
     {
        const double angle{ pi / 6. };
        Setup3 tensor;
        tensor.second_order = true;
        tensor.gravity = true;
        tensor.initial_sn = []( double, double, double ) { return 0.5; };
        tensor.dip = Vector3{{ sin(angle), -cos(angle), 0. }};
        tensor.permeability = []( double, double, double ) { return diagonal3( mean_permeability, 1.0e-6 * mean_permeability, 1.0e-6 * mean_permeability ); };
        Setup3 scalar;
        scalar.second_order = true;
        scalar.tensor = false;
        scalar.gravity = true;
        scalar.initial_sn = tensor.initial_sn;
        scalar.dip = Vector3{{ 1., 0., 0. }};
        scalar.acceleration = standard_gravity * sin(angle);
        const Outcome reference{ runCube( scalar, TDS ) }, with_tensor{ runCube( tensor, TDS ) };
        cout <<"   hexahedra, oblique gravity, flow along x only, TDS: saturation between "<< reference.lowest <<" and "<< reference.highest
             <<"; highest difference in saturation "<< reference.highestDifference( with_tensor ) <<"\n";
        _test( range( reference ) > 0.05 );
        _test( reference.highestDifference( with_tensor ) < oblique_tolerance_des );
     }

    // 3. hexahedra, the rotated problem. As in 2D, the two orientations need not agree to rounding error with
    //    second order; the difference must be small and must not grow when the Courant number is reduced.
     {
        double difference[2];
        for ( const int refinement : { 0, 1 } ) {
             Outcome outcome[2];
             for ( const bool rotate : { false, true } ) {
                  Setup3 setup{ obliqueCubeProblem( rotate ) };
                  setup.second_order = true;
                  if ( refinement == 1 ) setup.courant = courant_multiplier / 8.;
                  outcome[ rotate ? 1 : 0 ] = runCube( setup, TDS );
               }
             difference[refinement] = outcome[0].highestDifference( outcome[1] );
             cout <<"   hexahedra, rotated problem, TDS"<< ( refinement == 1 ? ", an eighth of the Courant number" : "" ) <<": saturation between "
                  << outcome[0].lowest <<" and "<< outcome[0].highest <<"; highest difference in saturation "<< difference[refinement] <<"\n";
          }
        _test( difference[0] < 0.1 );
        _test( difference[1] < max( 0.5 * difference[0], 2.0e-3 ) );
     }

    // 4. prism_test model, unit tensor against scalar, displacement with DES: volume in place (see
    //    Test_SecondOrderInSpace() for why not the saturations)
     {
        Outcome outcome[2];
        for ( const bool tensor : { false, true } ) {
             PrismTensorModel model( LEFT_TO_RIGHT, tensor, []( double k ) { return diagonal3( k, k, k ); }, true );
             model.RunDES( 2, 100. );
             outcome[ tensor ? 1 : 0 ] = model.Result();
          }
        cout <<"   prism model, displacement, DES: carbonic phase in place "<< outcome[0].in_place <<" m3 (scalar), "<< outcome[1].in_place
             <<" m3 (unit tensor); highest difference in saturation "<< outcome[0].highestDifference( outcome[1] )
             <<"; saturation between "<< outcome[1].lowest <<" and "<< outcome[1].highest <<"\n";
        _test( outcome[0].in_place > 0. );
        _test( fabs( outcome[1].in_place / outcome[0].in_place - 1. ) < 1.0e-3 );
        _test( outcome[1].lowest >= -1.0e-9 && outcome[1].highest <= inlet_saturation + 1.0e-9 );
     }

    // 5. prism_test model, anisotropic matrix and isotropic fractures, DES: bounds and conservation
     {
        const Matrix3 axes( obliqueAxes() );
        PrismTensorModel model( LEFT_TO_RIGHT, true, [&axes]( double k ) {
            return k > 5.0e-11 ? diagonal3( k, k, k ) : tensorWithAxes( axes, 3. * k, k, 0.3 * k ); }, true );
        model.RunDES( 1, 400. );
        const Outcome outcome{ model.Result() };
        cout <<"   prism model, anisotropic matrix, DES: saturation between "<< outcome.lowest <<" and "<< outcome.highest
             <<"; rate of change in place "<< outcome.rate_in_place <<" m3/s, carbonic phase supplied "<< outcome.carbonic_supply <<" m3/s\n";
        _test( outcome.in_place > 0. );
        _test( outcome.lowest >= -1.0e-9 && outcome.highest <= inlet_saturation + 1.0e-9 );
        // the supply computed here is that of first order (fractional flow at the saturation of the upstream node);
        // second order reconstructs the saturation at the facets, so that the two agree only roughly
        _test( fabs( outcome.rate_in_place / outcome.carbonic_supply - 1. ) < 0.2 );
     }
 }




/**
    The rates of change computed by two threads (OpenMP) against one thread, with a tensor permeability: the
    result must not depend on the number of threads. Without OpenMP the scheme runs with one thread whatever is
    asked for, and the test compares a run with itself.

    @note Two runs are never the same bit by bit, with any number of threads: the order of nodes and elements
    differs from one instance of a model to the next, and with it the rounding errors of sums. With first order in
    space the saturations of two identical runs agree to about 1e-10. Second order in space amplifies these
    differences: with gravity or capillary spreading two identical runs with one thread differ by 1e-6 to 3e-3
    in the saturation (printed below as the reference). The comparison of the numbers of threads cannot be sharper
    than that.
*/
void DES2PhaseTensorPermeability_Test::Test_Threads()
 {
#if defined(_OPENMP)
    const bool openmp{ true };
#else
    const bool openmp{ false };
#endif
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_Threads ("<< ( openmp ? "with OpenMP" : "compiled without OpenMP: one thread only" ) <<")\n";
    const size_t threads{ 2 };

    // 2D: heterogeneous anisotropic displacement; oblique tensor with gravity and capillary spreading
    for ( const bool second_order : { false, true } )
      for ( const Stepping stepping : { TDS, DES } ) {
           Outcome displacement[2], segregation[2];
           for ( const size_t n : { size_t{1}, threads } ) {
                Setup a;
                a.cells_per_side = 40;
                a.permeability = heterogeneousAnisotropic();
                a.second_order = second_order;
                a.threads = n;
                Square square( a );
                square.Run( stepping, 3, 4.0e4 );
                displacement[ n == 1 ? 0 : 1 ] = square.Result();
                Setup b{ obliqueBoxProblem() };
                b.second_order = second_order;
                b.threads = n;
                segregation[ n == 1 ? 0 : 1 ] = runBox( b, stepping );
             }
           // reference: the run with one thread once more
           Setup again{ obliqueBoxProblem() };
           again.second_order = second_order;
           const double repeated{ segregation[0].highestDifference( runBox( again, stepping ) ) };
           cout <<"   2D, "<< ( stepping == DES ? "DES" : "TDS" ) <<", "<< ( second_order ? "second" : "first" )
                <<" order: highest difference in saturation between 1 and "<< threads <<" threads: displacement "
                << displacement[0].highestDifference( displacement[1] ) <<", gravity and capillary spreading "
                << segregation[0].highestDifference( segregation[1] ) <<" (two runs with 1 thread: "<< repeated <<")\n";
           _test( displacement[0].in_place > 0. );
           _test( displacement[0].highestDifference( displacement[1] ) < thread_tolerance );
           _test( segregation[0].highestDifference( segregation[1] ) < ( second_order ? thread_tolerance_second_order : thread_tolerance ) );
           _test( fabs( segregation[1].in_place / segregation[0].in_place - 1. ) < 1.0e-9 ); // the volume is conserved in any case
        }

    // 3D: hexahedra, oblique tensor with gravity and capillary spreading; prism model, anisotropic matrix
    for ( const Stepping stepping : { TDS, DES } ) {
         Outcome outcome[2];
         for ( const size_t n : { size_t{1}, threads } ) {
              Setup3 setup{ obliqueCubeProblem( false ) };
              setup.threads = n;
              outcome[ n == 1 ? 0 : 1 ] = runCube( setup, stepping );
           }
         cout <<"   hexahedra, "<< ( stepping == DES ? "DES" : "TDS" ) <<": highest difference in saturation between 1 and "<< threads
              <<" threads "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
         _test( outcome[0].highestDifference( outcome[1] ) < thread_tolerance );
      }
     {
        const Matrix3 axes( obliqueAxes() );
        Outcome outcome[2];
        for ( const size_t n : { size_t{1}, threads } ) {
             PrismTensorModel model( LEFT_TO_RIGHT, true, [&axes]( double k ) {
                 return k > 5.0e-11 ? diagonal3( k, k, k ) : tensorWithAxes( axes, 3. * k, k, 0.3 * k ); }, false, n );
             model.RunDES( 2, 200. );
             outcome[ n == 1 ? 0 : 1 ] = model.Result();
          }
        cout <<"   prism model, DES: carbonic phase in place "<< outcome[0].in_place <<" m3 and "<< outcome[1].in_place
             <<" m3; highest difference in saturation between 1 and "<< threads <<" threads "<< outcome[0].highestDifference( outcome[1] ) <<"\n";
        _test( outcome[0].in_place > 0. );
        _test( outcome[0].highestDifference( outcome[1] ) < thread_tolerance );
     }
 }

} // end csmp
