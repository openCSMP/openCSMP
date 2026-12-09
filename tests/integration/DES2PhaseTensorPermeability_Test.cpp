// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "DES2PhaseTensorPermeability_Test.h"

#include "DES2PhaseSlightlyCompressibleTransport.h"

#include "DES2PhaseTransport.h"
#include "EigenSolver.h"
#include "Element.h"
#include "FlowFunctionsModule.h"
#include "Index.h"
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
        const bool second_order_in_space{ false };
        transport_.reset( new Transport( *model_, "Model", setup_.gravity, setup_.capillarity, setup_.courant, pep_parameter, 1.,
                                         setup_.tensor, second_order_in_space, *flow_functions_ ) );
     }

    Transport& Scheme() { return *transport_; }
    Model<2U>& TheModel() { return *model_; }

    void Run( Stepping stepping, size_t intervals, double interval )
     {
        des_ = stepping == DES;
        for ( size_t i{0}; i<intervals; ++i ) {
             UpdateMobilities();
             SolvePressure();
             if ( stepping == DES ) transport_->AdvectVariable_DES( interval, time_ + interval, 1 );
             else                   transport_->AdvectVariable_TDS( interval, 1 );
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
 }




/**
    k times the unit tensor against the scalar k.
*/
void DES2PhaseTensorPermeability_Test::Test_IsotropicTensorEqualsScalar()
 {
    cout <<"\n\nDES2PhaseTensorPermeability_Test::Test_IsotropicTensorEqualsScalar\n";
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

} // end csmp
