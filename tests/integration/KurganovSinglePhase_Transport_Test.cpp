// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "KurganovSinglePhase_Transport_Test.h"

// is being tested
#include "KurganovSinglePhase_Transport.h"

#include "Model.h"
#include "Model1D.h"
#include "Element.h"
#include "VSet.h"
#include "vsetMakers.h"
#include "VTU_Interface.h"
#include "Region.h"
#include "Node.h"
#include "Index.h"
#include "Exception.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <list>
#include <map>
#include <memory>
#include <utility>
#include <vector>

using namespace std;

namespace csmp {

namespace {

typedef KurganovSinglePhase_Transport<1U>  Transport;
typedef function<double(double)>           Function;
typedef vector<pair<double,double> >       Profile;   ///< ( x, concentration ) sorted by x

const double model_length{ 1. };
const double porosity{ 0.25 };
const double darcy_velocity{ 0.5 };                            // volumetric flow per unit cross-sectional area
const double tracer_velocity{ darcy_velocity / porosity };     // = 2
const size_t cells{ 100 };                                     // default mesh
const double round_off{ 1.0e-12 };
const double pi{ acos(-1.) };

/**
    Line model of unit length with uniform properties and a uniform velocity. With a positive velocity the flow is
    from x=0 to x=1.

    Concentration profiles are specified through their primitive (antiderivative) P, so that the average over
    a finite volume [a,b] is obtained exactly as ( P(b) - P(a) ) / ( b - a ).
*/
struct LineModel {
    Model1D<1U>   model;
    Region<1U>&   domain;
    const Index   c_key;
    const double  velocity;
    const double  dx;

    explicit LineModel( size_t elements=cells, double velocity_=darcy_velocity )
      : model( "KurganovLine", "VariableSet_TracerTransfer-variables.txt", model_length, elements ),
        domain( model.Region("Model") ),
        c_key( model.Database().StorageKey("concentration") ),
        velocity( velocity_ ),
        dx( model_length / static_cast<double>(elements) )
     {
        model.InputPropertyValue( "porosity",  makeScalar(ANY,porosity) );
        model.InputPropertyValue( "thickness", makeScalar(ANY,1.) );
        const VectorVariable<1U> v( ANY, velocity );
        model.InputPropertyValue( "velocity", v );
     }

    /// average over the finite volume of the node at x, of the profile displaced by 'shift'
    double Average( const Function& primitive, double x, double shift=0. ) const
     {
        const double a{ max( 0., x - 0.5*dx ) }, b{ min( model_length, x + 0.5*dx ) };
        return ( primitive( b - shift ) - primitive( a - shift ) ) / ( b - a );
     }

    /// assigns finite-volume averages to 'concentration'; the node at the inflow boundary gets a fixed (Dirichlet) value
    void Assign( const Function& primitive, double inlet_concentration )
     {
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0] };
             const bool   at_inlet{ velocity >= 0. ? x < 1.0e-12 : x > model_length - 1.0e-12 };
             if ( at_inlet ) (*nit)->Store( c_key, makeScalar(DIRICH,inlet_concentration) );
             else            (*nit)->Store( c_key, makeScalar(ANY,Average(primitive,x)) );
          }
     }

    /// assigns finite-volume averages to the variable; no value is fixed
    void AssignFree( const Function& primitive, const char* variable="concentration" )
     {
        const Index key( model.Database().StorageKey(variable) );
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          (*nit)->Store( key, makeScalar(ANY,Average(primitive,(*nit)->Coordinate()[0])) );
     }

    /// velocity as a function of x, evaluated at the centre of each element
    void SetVelocity( const Function& v )
     {
        const Index v_key( model.Database().StorageKey("velocity") );
        for ( auto eit=domain.CellsBegin(); eit!=domain.CellsEnd(); ++eit )
          (*eit)->Store( v_key, VectorVariable<1U>( ANY, v( (*eit)->BaryCenter()[0] ) ) );
     }

    Node<1U>* NodeAt( double x ) const
     {
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          if ( fabs( (*nit)->Coordinate()[0] - x ) < 1.0e-9 ) return *nit;
        return nullptr;
     }

    Profile Concentration( const char* variable="concentration" ) const
     {
        const Index key( model.Database().StorageKey(variable) );
        Profile result;
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
          result.emplace_back( (*nit)->Coordinate()[0], (*nit)->Read( key ) );
        sort( result.begin(), result.end() );
        return result;
     }

    /// errors with respect to the exact solution, the initial profile displaced by 'shift': L1 norm (first) and
    /// maximum norm (second), evaluated on the finite volumes in the interior
    pair<double,double> Errors( const Function& primitive, double shift, const char* variable="concentration" ) const
     {
        double l1{0.}, linf{0.};
        const Profile profile( Concentration(variable) );
        for ( size_t i{1}; i+1<profile.size(); ++i ) {
             const double error{ fabs( profile[i].second - Average( primitive, profile[i].first, shift ) ) };
             l1  += error * dx;
             linf = max( linf, error );
          }
        return make_pair( l1, linf );
     }
};

// primitives of the test profiles
/// step from 1 to 0 at x = 0.2
const Function step  = []( double x ) { return min( x, 0.2 ); };
/// uniform concentration
Function uniform( double c ) { return [c]( double x ) { return c * x; }; }
/// c = x
const Function linear = []( double x ) { return 0.5 * x * x; };
/// linear decrease from 1 to 0 between x = 0.2 and x = 0.2 + width
Function ramp( double width )
 {
    return [width]( double x ) {
        if ( x < 0.2 ) return x;
        if ( x < 0.2 + width ) return 0.2 + ( x - 0.2 ) - 0.5 * ( x - 0.2 ) * ( x - 0.2 ) / width;
        return 0.2 + 0.5 * width;
     };
 }
/// smooth monotone front 0.5 ( 1 - tanh( (x-centre)/width ) )
Function front( double centre, double width )
 {
    return [centre,width]( double x ) { return 0.5 * ( x - width * log( cosh( ( x - centre ) / width ) ) ); };
 }
/// Gaussian pulse of unit height
Function pulse( double centre, double sigma )
 {
    return [centre,sigma]( double x ) { return sigma * sqrt( 0.5*pi ) * erf( ( x - centre ) / ( sigma * sqrt(2.) ) ); };
 }

enum Scheme { FIRST_ORDER, SECOND_ORDER_THETA1, SECOND_ORDER, THIRD_ORDER, THIRD_ORDER_EXTREMA_LIMITED };

void configure( Transport& transport, Scheme scheme )
 {
    typedef Transport::Reconstruction   R;
    typedef Transport::TimeIntegration  T;
    switch ( scheme ) {
      case FIRST_ORDER :
        transport.SetReconstruction( R::PIECEWISE_CONSTANT );  transport.SetTimeIntegration( T::FORWARD_EULER );  break;
      case SECOND_ORDER_THETA1 :
        transport.SetReconstruction( R::MINMOD, 1. );          transport.SetTimeIntegration( T::SSP_RK2 );        break;
      case SECOND_ORDER :
        transport.SetReconstruction( R::MINMOD, 2. );          transport.SetTimeIntegration( T::SSP_RK2 );        break;
      case THIRD_ORDER :                 // as in Kurganov & Petrova: minmod interpolant with theta = 1
        transport.SetReconstruction( R::PIECEWISE_QUADRATIC, 1. );  transport.SetTimeIntegration( T::SSP_RK3 );   break;
      case THIRD_ORDER_EXTREMA_LIMITED : // with their limiter (4.4) at extrema, alpha = 10
        transport.SetReconstruction( R::PIECEWISE_QUADRATIC, 1. );  transport.SetTimeIntegration( T::SSP_RK3 );
        transport.SetExtremaLimiter( 10. );                                                                       break;
    }
 }

double totalVariation( const Profile& profile )
 {
    double tv{0.};
    for ( size_t i{1}; i<profile.size(); ++i ) tv += fabs( profile[i].second - profile[i-1].second );
    return tv;
 }

/// distance between the points where a decreasing front passes 90% and 10% of its height
double frontWidth( const Profile& profile )
 {
    double x90{0.}, x10{0.};
    for ( size_t i{1}; i<profile.size(); ++i ) {
         if ( profile[i-1].second >= 0.9 && profile[i].second < 0.9 ) x90 = profile[i].first;
         if ( profile[i-1].second >= 0.1 && profile[i].second < 0.1 ) x10 = profile[i].first;
      }
    return x10 - x90;
 }


// ---------------------------------------------------------------------------------------------------------------------
// two and three space dimensions, heat, flow transients and sources
// ---------------------------------------------------------------------------------------------------------------------

typedef KurganovSinglePhase_Transport<2U>  Transport2D;
typedef KurganovSinglePhase_Transport<3U>  Transport3D;

const bool verbose{ KurganovSinglePhase_Transport_Test::verbose_ };

/// prints a measured quantity on which a threshold of the tests is based
void note( const char* what, double value )
 {
    if ( verbose ) cout <<"\n   [KurganovSinglePhase_Transport_Test] "<< what <<" = "<< value << flush;
 }

/**
    Writes the variables to the file 'KurganovSinglePhase_Transport_Test-<name>_Model_(REGION)_<stage>.vtu' in the
    working directory, for inspection with ParaView, which loads the stages of a case as a time series.
    Stage 0 is the initial state. Only if the test is verbose.
*/
template<uint32_t dim>
void output( const Model<dim>& model, const string& name, int stage, const list<string>& variables={ "concentration" } )
 {
    if ( !verbose ) return;
    VTU_Interface<dim> vtu( model );
    vtu.OmitZeroInFileName( false );
    vtu.OutputDataToVTU( "KurganovSinglePhase_Transport_Test-" + name, variables, "Model", stage );
 }

/// adds a scalar variable to the model, with the value zero everywhere
template<class MODEL>
void createVariable( MODEL& model, const char* name, const char* notation, PLACEMENT placement )
 {
    model.CreateProperty( name, notation, "-", SCALAR, placement );
    model.InputPropertyValue( name, makeScalar(PLAIN,0.) );
 }

/// what the transported quantity in the model has changed by, minus what the transport scheme has recorded as supplied
template<class T>
double balanceDefect( const T& transport, double initial_content )
 {
    return ( transport.TracerContent() - initial_content )
           - ( transport.CumulativeTracerInflow() - transport.CumulativeTracerOutflow() + transport.CumulativeSourceInput() );
 }

struct Statistics { double minimum, maximum, l1, linf; };

/**
    Square of n x n quadrilateral elements with uniform porosity and unit thickness.

    If 'skewed', the nodes are displaced at random by up to 20% of the node spacing (the mesh maker displaces by up to
    0.2 length units; therefore, the side length then is n). So that the same numbers apply to both meshes,
    positions are passed to and from the member functions in units of the side length, and velocities in side
    lengths per unit time.
*/
struct PlaneModel {
    typedef function<double(double,double)>              Field;
    typedef function<pair<double,double>(double,double)> VectorField;

    VSet<2U>               vset;
    unique_ptr<Model<2U> > model;
    Region<2U>*            domain;
    const size_t           n;
    const double           side;
    Index                  c_key, v_key;

    explicit PlaneModel( size_t n_, bool skewed=false )
      : n( n_ ), side( skewed ? static_cast<double>(n_) : 1. )
     {
        create_Square_VSet( vset, n, side, skewed );
        model.reset( new Model<2U>( vset, "VariableSet_TracerTransfer-variables.txt" ) );
        domain = &model->Region("Model");
        c_key  = model->Database().StorageKey("concentration");
        v_key  = model->Database().StorageKey("velocity");
        model->InputPropertyValue( "porosity",  makeScalar(ANY,porosity) );
        model->InputPropertyValue( "thickness", makeScalar(ANY,1.) );
     }

    /// velocity evaluated at the centre of each element
    void SetVelocity( const VectorField& v )
     {
        for ( auto eit=domain->CellsBegin(); eit!=domain->CellsEnd(); ++eit ) {
             const Point<2U> centre( (*eit)->BaryCenter() );
             const auto      value( v( centre[0]/side, centre[1]/side ) );
             (*eit)->Store( v_key, VectorVariable<2U>( ANY, ANY, value.first*side, value.second*side ) );
          }
     }

    /// values at the nodes; fixed (Dirichlet) where 'is_fixed' is true
    void Assign( const Field& c, const function<bool(double,double)>& is_fixed=nullptr )
     {
        for ( auto nit=domain->NodesBegin(); nit!=domain->NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0]/side }, y{ (*nit)->Coordinate()[1]/side };
             (*nit)->Store( c_key, makeScalar( ( is_fixed && is_fixed(x,y) ) ? DIRICH : ANY, c(x,y) ) );
          }
     }

    Node<2U>* NodeAt( double x, double y ) const
     {
        for ( auto nit=domain->NodesBegin(); nit!=domain->NodesEnd(); ++nit )
          if ( fabs( (*nit)->Coordinate()[0]/side - x ) < 1.0e-9 && fabs( (*nit)->Coordinate()[1]/side - y ) < 1.0e-9 ) return *nit;
        return nullptr;
     }

    /// extrema over all nodes; mean and maximum deviation from 'exact' over the nodes in the interior
    Statistics Evaluate( const Field& exact ) const
     {
        Statistics result{ numeric_limits<double>::max(), -numeric_limits<double>::max(), 0., 0. };
        size_t count{0};
        const double margin{ 0.5/static_cast<double>(n) };
        for ( auto nit=domain->NodesBegin(); nit!=domain->NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0]/side }, y{ (*nit)->Coordinate()[1]/side };
             const double c{ (*nit)->Read( c_key ) };
             result.minimum = min( result.minimum, c );
             result.maximum = max( result.maximum, c );
             if ( x < margin || x > 1.-margin || y < margin || y > 1.-margin ) continue;
             const double error{ fabs( c - exact(x,y) ) };
             result.l1  += error;
             result.linf = max( result.linf, error );
             ++count;
          }
        result.l1 /= static_cast<double>(count);
        return result;
     }

    /// values by grid position ( i, j ); regular mesh only
    map<pair<long,long>,double> Grid() const
     {
        map<pair<long,long>,double> result;
        for ( auto nit=domain->NodesBegin(); nit!=domain->NodesEnd(); ++nit )
          result[ make_pair( lround( (*nit)->Coordinate()[0]*static_cast<double>(n) ),
                             lround( (*nit)->Coordinate()[1]*static_cast<double>(n) ) ) ] = (*nit)->Read( c_key );
        return result;
     }
};

/// Gaussian pulse of unit height in the plane
PlaneModel::Field pulse2D( double x0, double y0, double sigma )
 {
    return [x0,y0,sigma]( double x, double y ) {
        return exp( -0.5 * ( ( x - x0 )*( x - x0 ) + ( y - y0 )*( y - y0 ) ) / ( sigma*sigma ) ); };
 }

void firstOrder( Transport2D& transport )
 {
    transport.SetReconstruction( Transport2D::Reconstruction::PIECEWISE_CONSTANT );
    transport.SetTimeIntegration( Transport2D::TimeIntegration::FORWARD_EULER );
 }

} // anonymous namespace



void KurganovSinglePhase_Transport_Test::run()
 {
    Test_Minmod();
    Test_Settings();
    Test_Initialisation();
    Test_NoFlow();
    Test_UniformConcentrationIsPreserved();
    Test_TracerBalance();
    Test_ReversedFlow();
    Test_TotalVariationDiminishing();
    Test_ThirdOrderAtDiscontinuity();
    Test_OrderOfAccuracy();
    Test_GradientPreservation();

    // progressively more demanding: reconstruction for any dimension, heat, sources, transient flow, 2D, 3D
    Test_LeastSquaresReconstruction();
    Test_HeatTransport();
    Test_SourcesWithoutFlow();
    Test_InjectionAndWithdrawal();
    Test_ReversingFlow();
    Test_ExpandingFluid();
    Test_HeterogeneousPorosity();
    Test_2D_Settings();
    Test_2D_FlowAlongAxis();
    Test_2D_DiagonalFlow();
    Test_2D_SharpFront();
    Test_2D_Rotation();
    Test_2D_DistortedMesh();
    Test_2D_RadialInjection();
    Test_3D_Hexahedra();
    Test_3D_Tetrahedra();
 }



/// KNP (2.8): smallest magnitude if all arguments have the same sign, zero otherwise
void KurganovSinglePhase_Transport_Test::Test_Minmod()
 {
    _test( Transport::Minmod(  1.,  2.,  3. ) ==  1. );
    _test( Transport::Minmod(  3.,  2.,  0.5 ) == 0.5 );
    _test( Transport::Minmod( -1., -2., -3. ) == -1. );
    _test( Transport::Minmod( -3., -0.5, -2. ) == -0.5 );
    _test( Transport::Minmod(  1., -2.,  3. ) ==  0. );
    _test( Transport::Minmod( -1.,  2.,  3. ) ==  0. );
    _test( Transport::Minmod(  1.,  2.,  0. ) ==  0. );
    _test( Transport::Minmod(  0.,  0.,  0. ) ==  0. );
 }



void KurganovSinglePhase_Transport_Test::Test_Settings()
 {
    LineModel line( 10 );
    line.Assign( uniform(0.), 0. );
    Transport transport( line.model, "Model" );

    // defaults: second order in space and time, the CFL number used by KNP, no limiter at extrema
    _test( transport.GetReconstruction()  == Transport::Reconstruction::MINMOD );
    _test( transport.GetTimeIntegration() == Transport::TimeIntegration::SSP_RK2 );
    _equal( transport.Theta(), 2., 0. );
    _equal( transport.CFL(), 0.475, 0. );
    _equal( transport.ExtremaLimiter(), 0., 0. );

    transport.SetReconstruction( Transport::Reconstruction::PIECEWISE_QUADRATIC, 1.5 );
    _test( transport.GetReconstruction() == Transport::Reconstruction::PIECEWISE_QUADRATIC );
    _equal( transport.Theta(), 1.5, 0. );
    transport.SetCFL( 0.25 );
    _equal( transport.CFL(), 0.25, 0. );
    transport.SetExtremaLimiter( 10. );
    _equal( transport.ExtremaLimiter(), 10., 0. );

    // inadmissible settings are refused
    size_t exceptions{0};
    try { transport.SetReconstruction( Transport::Reconstruction::MINMOD, 0.9 ); } catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetReconstruction( Transport::Reconstruction::MINMOD, 2.1 ); } catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetCFL( 0. ); }             catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetCFL( 1.5 ); }            catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetExtremaLimiter( 0.5 ); } catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetExtremaLimiter( -1. ); } catch ( const csmp::Exception& ) { ++exceptions; }
    _test( exceptions == 6 );
    _test( transport.GetReconstruction() == Transport::Reconstruction::PIECEWISE_QUADRATIC );
    _equal( transport.Theta(), 1.5, 0. );
    _equal( transport.CFL(), 0.25, 0. );
    _equal( transport.ExtremaLimiter(), 10., 0. );
 }



/// pore volumes, volumetric flows and the time increment
void KurganovSinglePhase_Transport_Test::Test_Initialisation()
 {
    LineModel line;
    line.Assign( uniform(0.), 1. );
    Transport transport( line.model, "Model" );
    const double dx{ line.dx };

    // pore volumes: porosity * dx in the interior, half of that in the two finite volumes at the ends
    const Index pv_key( line.model.Database().StorageKey("FV pore volume") );
    double total_pore_volume{0.};
    for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.NodesEnd(); ++nit ) {
         const double x{ (*nit)->Coordinate()[0] };
         const bool   at_end{ x < 1.0e-12 || x > model_length - 1.0e-12 };
         _equal( (*nit)->Read( pv_key ), ( at_end ? 0.5 : 1. ) * porosity * dx, round_off );
         total_pore_volume += (*nit)->Read( pv_key );
      }
    _equal( total_pore_volume, porosity * model_length, round_off );

    // flow through a unit cross section
    _equal( transport.IncomingVolumetricFlow(), darcy_velocity, round_off );
    _equal( transport.OutgoingVolumetricFlow(), darcy_velocity, round_off );
    // the balance of the facet flows is zero in the interior, the 'facet flux' is that of the velocity field
    const Index fb_key( line.model.Database().StorageKey("flux balance") );
    const Index ff_key( line.model.Database().StorageKey("facet flux") );
    for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.PerimeterNodesBegin(); ++nit )
      _equal( (*nit)->Read( fb_key ), 0., round_off );
    for ( auto eit=line.domain.CellsBegin(); eit!=line.domain.CellsEnd(); ++eit )
      _equal( fabs( (*eit)->Read( 0U, 0U, ff_key ) ), darcy_velocity, round_off );

    // time increment: the half finite volume at the outflow boundary is emptied first
    _equal( transport.TimeIncrement(), transport.CFL() * ( 0.5 * porosity * dx ) / darcy_velocity, round_off );
    transport.SetCFL( 0.2 );
    _equal( transport.TimeIncrement(), 0.2 * ( 0.5 * porosity * dx ) / darcy_velocity, round_off );

    // tracer content of the initial state: only the inlet finite volume contains tracer
    _equal( transport.TracerContent(), 0.5 * porosity * dx, round_off );
 }



void KurganovSinglePhase_Transport_Test::Test_NoFlow()
 {
    LineModel line( cells, 0. );
    line.Assign( step, 1. );
    const Profile initial( line.Concentration() );
    Transport transport( line.model, "Model" );

    _equal( transport.IncomingVolumetricFlow(), 0., 0. );
    _equal( transport.OutgoingVolumetricFlow(), 0., 0. );
    _test( transport.TimeIncrement() == numeric_limits<double>::max() );
    _test( transport.AdvectVariable( 1. ) == 0 );
    _test( line.Concentration() == initial );
 }



/// a uniform state must not change, whatever the scheme
void KurganovSinglePhase_Transport_Test::Test_UniformConcentrationIsPreserved()
 {
    for ( const Scheme scheme : { FIRST_ORDER, SECOND_ORDER_THETA1, SECOND_ORDER, THIRD_ORDER, THIRD_ORDER_EXTREMA_LIMITED } )
      {
         LineModel line;
         line.Assign( uniform(0.7), 0.7 );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );
         _test( transport.AdvectVariable( 2. * model_length / tracer_velocity ) > 0 );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 0.7, round_off );
      }
 }



/// change of the tracer content = inflow - outflow; flushing with tracer, then with tracer-free fluid
void KurganovSinglePhase_Transport_Test::Test_TracerBalance()
 {
    for ( const Scheme scheme : { FIRST_ORDER, SECOND_ORDER, THIRD_ORDER } )
      {
         LineModel line;
         line.Assign( step, 1. );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );
         const double initial_content{ transport.TracerContent() };

         // 1. the front has not yet reached the outflow boundary
         const double time_interval{ 0.5 / tracer_velocity };
         transport.AdvectVariable( time_interval );
         _equal( transport.CumulativeTracerInflow(), darcy_velocity * 1. * time_interval, round_off ); // q * inlet concentration * t
         _equal( transport.CumulativeTracerOutflow(), 0., 1.0e-7 ); // the diffuse tail of the first-order front arrives early
         _equal( transport.TracerContent() - initial_content,
                 transport.CumulativeTracerInflow() - transport.CumulativeTracerOutflow(), round_off );

         // 2. three pore volumes later the model is filled with tracer: there is no build-up at the outflow boundary
         transport.AdvectVariable( 3. * model_length / tracer_velocity );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 1., 1.0e-9 );
         _equal( transport.TracerContent(), porosity * model_length, 1.0e-9 );
         _equal( transport.TracerContent() - initial_content,
                 transport.CumulativeTracerInflow() - transport.CumulativeTracerOutflow(), 100. * round_off );

         // 3. switching the supply off: the tracer is flushed out completely
         line.Assign( uniform(1.), 0. );
         transport.ResetCumulativeTracerFlows();
         const double content_before_flushing{ transport.TracerContent() };
         transport.AdvectVariable( 3. * model_length / tracer_velocity );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 0., 1.0e-9 );
         _equal( transport.CumulativeTracerInflow(), 0., 0. );
         _equal( transport.CumulativeTracerOutflow(), content_before_flushing - transport.TracerContent(), 100. * round_off );
      }
 }



/// flow from x=1 to x=0 must give the mirror image of the result for flow from x=0 to x=1 (both one-sided speeds are used)
void KurganovSinglePhase_Transport_Test::Test_ReversedFlow()
 {
    const Function forward_pulse( pulse( 0.3, 0.05 ) ), backward_pulse( pulse( 0.7, 0.05 ) );
    for ( const Scheme scheme : { SECOND_ORDER, THIRD_ORDER } )
      {
         LineModel forward( cells, darcy_velocity ), backward( cells, -darcy_velocity );
         forward.Assign( forward_pulse, 0. );
         backward.Assign( backward_pulse, 0. );
         Transport transport_forward( forward.model, "Model" ), transport_backward( backward.model, "Model" );
         configure( transport_forward, scheme );
         configure( transport_backward, scheme );

         _equal( transport_backward.IncomingVolumetricFlow(), darcy_velocity, round_off );
         _equal( transport_backward.OutgoingVolumetricFlow(), darcy_velocity, round_off );

         const double time_interval{ 0.4 / tracer_velocity };
         _test( transport_forward.AdvectVariable( time_interval ) == transport_backward.AdvectVariable( time_interval ) );
         const Profile profile_forward( forward.Concentration() ), profile_backward( backward.Concentration() );
         _test( profile_forward.size() == profile_backward.size() );
         for ( size_t i{0}; i<profile_forward.size(); ++i )
           _equal( profile_forward[i].second, profile_backward[ profile_backward.size()-1-i ].second, round_off );
         // the pulse has moved
         _test( forward.Errors( forward_pulse, 0. ).second > 0.5 );
      }
 }



/**
    Transport of a step from 1 to 0 over half of the model length (50 cells) with the first- and second-order schemes.
    At all times: values within [0,1], total variation not larger than before (TVD), profile monotone.
    The front of the second-order scheme is about three times sharper than that of the first-order scheme.
*/
void KurganovSinglePhase_Transport_Test::Test_TotalVariationDiminishing()
 {
    const size_t intervals{ 50 };
    double front_width[3] = { 0., 0., 0. };
    int    s{0};
    for ( const Scheme scheme : { FIRST_ORDER, SECOND_ORDER_THETA1, SECOND_ORDER } )
      {
         LineModel line;
         const double dx{ line.dx };
         line.Assign( step, 1. );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );

         double previous_tv{ totalVariation( line.Concentration() ) };
         _equal( previous_tv, 1., round_off );
         for ( size_t i{0}; i<intervals; ++i ) {
              transport.AdvectVariable( 0.5 / tracer_velocity / static_cast<double>(intervals) );
              const Profile profile( line.Concentration() );
              const double tv{ totalVariation( profile ) };
              _test( tv <= previous_tv + round_off );
              previous_tv = tv;
              bool within_bounds{true}, monotone{true};
              for ( size_t k{0}; k<profile.size(); ++k ) {
                   if ( profile[k].second < -round_off || profile[k].second > 1. + round_off ) within_bounds = false;
                   if ( k > 0 && profile[k].second > profile[k-1].second + round_off ) monotone = false;
                }
              _test( within_bounds );
              _test( monotone );
           }
         const Profile profile( line.Concentration() );
         front_width[s++] = frontWidth( profile );

         // the front is where it should be, at x = 0.2 + 0.5
         for ( const auto& p : profile ) {
              if ( p.first < 0.7 - 10.*dx ) _test( p.second > 0.9 );
              if ( p.first > 0.7 + 10.*dx ) _test( p.second < 0.1 );
           }
      }
    // 10%-90% width in cells (observed): 16 (first order), 8 (theta=1) and 5 (theta=2)
    const double dx{ model_length / static_cast<double>(cells) };
    _test( front_width[0] >= 14. * dx );
    _test( front_width[1] <=  9. * dx );
    _test( front_width[2] <=  6. * dx );
    _test( front_width[2] < front_width[1] && front_width[1] < front_width[0] );
    _test( front_width[0] > 2.5 * front_width[2] );
 }



/**
    The third-order reconstruction does not limit the parabolas at local extrema of the data. It does not create new
    extrema, but it is not TVD: next to a discontinuity the solution over- and undershoots (Kurganov & Petrova, fig. 4.1).
    This test records the size of the effect for the step of the previous test, and its reduction by the limiter (4.4).
    The front is as sharp as with the second-order scheme (theta = 2).
*/
void KurganovSinglePhase_Transport_Test::Test_ThirdOrderAtDiscontinuity()
 {
    double overshoot[2] = { 0., 0. }, undershoot[2] = { 0., 0. };
    int    s{0};
    for ( const Scheme scheme : { THIRD_ORDER, THIRD_ORDER_EXTREMA_LIMITED } )
      {
         LineModel line;
         line.Assign( step, 1. );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );
         const string name( scheme == THIRD_ORDER ? "1D_step-third_order" : "1D_step-third_order_extrema_limited" );
         output( line.model, name, 0 );
         for ( size_t i{0}; i<50; ++i ) {
              transport.AdvectVariable( 0.5 / tracer_velocity / 50. );
              for ( const auto& p : line.Concentration() ) {
                   overshoot[s]  = max( overshoot[s],  p.second - 1. );
                   undershoot[s] = max( undershoot[s], -p.second );
                }
              if ( (i+1) % 10 == 0 ) output( line.model, name, static_cast<int>( (i+1)/10 ) );
           }
         _test( frontWidth( line.Concentration() ) <= 6. * line.dx );
         ++s;
      }
    // observed: overshoot 5.8% and 0.8%, undershoot 0.14% and 0.12% of the step height
    _test( overshoot[0] > 0.01 );    // the effect exists
    _test( overshoot[0] < 0.07 );
    _test( undershoot[0] < 0.005 );
    _test( overshoot[1] < 0.01 );    // and the limiter at the extrema reduces it considerably
    _test( undershoot[1] < 0.005 );
    _test( overshoot[1] < 0.2 * overshoot[0] );
 }



/**
    Observed order of accuracy from the errors on meshes of 50, 100 and 200 cells after transport over 0.2 model lengths.
    The two profiles are placed such that their tails are negligible at both model boundaries.

    1. Gaussian pulse (standard deviation 0.07, i.e. 7 cells on the middle mesh)
       - third order:  rates of 2.75 and 2.85 in the L1 norm, 2.83 and 2.92 in the maximum norm.
       - second order: the minmod limiter sets the slope to zero at the maximum ('clipping'), which is a local reduction
         to first order: rates of 1.74 and 1.85 in the L1 norm, about 1.5 in the maximum norm.
       - first order:  rates below 1.
    2. Smooth monotone front (tanh profile of width 0.045)
       - second order: rates of 1.69 and 1.97 (L1). The mesh of 50 cells does not resolve this front well.
       - third order:  rates of 1.91 and 2.56 (L1). The limiter of the parabolas is active on the front;
         without it the rates are 2.48 and 2.85.
*/
void KurganovSinglePhase_Transport_Test::Test_OrderOfAccuracy()
 {
    const double distance{ 0.2 };
    const double time_interval{ distance / tracer_velocity };
    const Function profiles[2] = { pulse( 0.4, 0.07 ), front( 0.4, 0.045 ) };
    const double   inlet[2]    = { 0., 1. };
    const size_t   meshes[3]   = { 50, 100, 200 };
    const Scheme   schemes[3]  = { FIRST_ORDER, SECOND_ORDER, THIRD_ORDER };

    pair<double,double> errors[2][3][3]; // [profile][scheme][mesh]
    for ( int p{0}; p<2; ++p )
      for ( int s{0}; s<3; ++s )
        for ( int m{0}; m<3; ++m )
          {
             LineModel line( meshes[m] );
             line.Assign( profiles[p], inlet[p] );
             Transport transport( line.model, "Model" );
             configure( transport, schemes[s] );
             transport.AdvectVariable( time_interval );
             errors[p][s][m] = line.Errors( profiles[p], distance );
          }
    const auto rate = []( double coarse, double fine ) { return log2( coarse / fine ); };
    const int  PULSE{0}, FRONT{1}, O1{0}, O2{1}, O3{2};

    // 1. pulse
    // third order
    _test( rate( errors[PULSE][O3][0].first,  errors[PULSE][O3][1].first )  > 2.6 );
    _test( rate( errors[PULSE][O3][1].first,  errors[PULSE][O3][2].first )  > 2.7 );
    _test( rate( errors[PULSE][O3][0].second, errors[PULSE][O3][1].second ) > 2.6 );
    _test( rate( errors[PULSE][O3][1].second, errors[PULSE][O3][2].second ) > 2.8 );
    // second order
    _test( rate( errors[PULSE][O2][0].first,  errors[PULSE][O2][1].first )  > 1.6 );
    _test( rate( errors[PULSE][O2][1].first,  errors[PULSE][O2][2].first )  > 1.75 );
    _test( rate( errors[PULSE][O2][1].second, errors[PULSE][O2][2].second ) > 1.3 );
    // first order
    _test( rate( errors[PULSE][O1][1].first,  errors[PULSE][O1][2].first )  > 0.8 );
    _test( rate( errors[PULSE][O1][1].first,  errors[PULSE][O1][2].first )  < 1. );
    // errors on the mesh of 100 cells (observed, L1: 2.3e-2, 1.9e-3, 3.3e-4; maximum: 0.13, 0.019, 0.0020)
    _test( errors[PULSE][O1][1].first  > 10. * errors[PULSE][O2][1].first );
    _test( errors[PULSE][O2][1].first  >  5. * errors[PULSE][O3][1].first );
    _test( errors[PULSE][O3][1].first  < 4.0e-4 );
    _test( errors[PULSE][O3][1].second < 2.5e-3 );
    _test( errors[PULSE][O2][1].second < 2.0e-2 );

    // 2. monotone front
    _test( rate( errors[FRONT][O3][1].first,  errors[FRONT][O3][2].first )  > 2.4 );
    _test( rate( errors[FRONT][O3][1].second, errors[FRONT][O3][2].second ) > 2.3 );
    _test( rate( errors[FRONT][O2][1].first,  errors[FRONT][O2][2].first )  > 1.9 );
    _test( rate( errors[FRONT][O2][1].second, errors[FRONT][O2][2].second ) > 1.7 );
    _test( rate( errors[FRONT][O1][1].first,  errors[FRONT][O1][2].first )  < 1. );
    // each increase of the order reduces the error on every mesh
    for ( int m{0}; m<3; ++m ) {
         _test( errors[FRONT][O3][m].first < errors[FRONT][O2][m].first );
         _test( errors[FRONT][O2][m].first < errors[FRONT][O1][m].first );
      }
 }



/**
    1. A linear profile is transported without any change of its gradient because the reconstructions are exact for it.
       This is checked downstream of the kink that the constant inlet concentration introduces.
    2. A ramp from 1 to 0 across 20 cells, transported over 50 cells. Gradient in the centre of the ramp relative to the
       initial one (observed): 0.89 (first order), 0.98 (second order), 1.00 (third order).
       Next to the two kinks of the ramp the higher-order schemes steepen the profile, by up to 11% and 8%.
*/
void KurganovSinglePhase_Transport_Test::Test_GradientPreservation()
 {
    // 1. linear profile c = x, displaced by 0.2
    for ( const Scheme scheme : { SECOND_ORDER, THIRD_ORDER } )
      {
         LineModel line;
         line.Assign( linear, 0. );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );
         transport.AdvectVariable( 0.2 / tracer_velocity );
         const Profile profile( line.Concentration() );
         for ( size_t i{1}; i<profile.size(); ++i ) {
              const double x{ profile[i].first };
              if ( x < 0.5 || x > 0.975 ) continue; // away from the kink at x=0.2 and from the outflow boundary
              _equal( profile[i].second, x - 0.2, 1.0e-8 );
              _equal( ( profile[i].second - profile[i-1].second ) / ( x - profile[i-1].first ), 1., 1.0e-6 );
           }
      }

    // 2. ramp
    const double width{ 0.2 };
    const double centre{ 0.2 + 0.5 + 0.5 * width }; // of the ramp after the transport
    double centre_gradient[3] = { 0., 0., 0. }, steepest_gradient[3] = { 0., 0., 0. };
    int    s{0};
    for ( const Scheme scheme : { FIRST_ORDER, SECOND_ORDER, THIRD_ORDER } )
      {
         LineModel line;
         const double dx{ line.dx };
         line.Assign( ramp(width), 1. );
         Transport transport( line.model, "Model" );
         configure( transport, scheme );
         transport.AdvectVariable( 0.5 / tracer_velocity );
         const Profile profile( line.Concentration() );
         for ( size_t i{1}; i<profile.size(); ++i ) {
              // gradient relative to that of the initial ramp
              const double gradient{ -( profile[i].second - profile[i-1].second ) / dx * width };
              const double x_mid{ 0.5 * ( profile[i].first + profile[i-1].first ) };
              if ( fabs( x_mid - centre ) < 0.51 * dx ) centre_gradient[s] = gradient;
              steepest_gradient[s] = max( steepest_gradient[s], gradient );
           }
         ++s;
      }
    _test( centre_gradient[0] < 0.92 );      // first order
    _test( steepest_gradient[0] < 0.92 );
    _equal( centre_gradient[1], 1., 0.03 );  // second order
    _equal( centre_gradient[2], 1., 0.01 );  // third order
    // steepening next to the kinks
    _test( steepest_gradient[1] < 1.13 );
    _test( steepest_gradient[2] < 1.09 );
 }

// ---------------------------------------------------------------------------------------------------------------------
// reconstruction for any dimension, in 1D
// ---------------------------------------------------------------------------------------------------------------------

/**
    LIMITED_LEAST_SQUARES is the reconstruction for two and three dimensions. On a line it must have the properties
    established above for the minmod reconstruction: bounds, TVD, second order for a monotone front, sharp fronts.
*/
void KurganovSinglePhase_Transport_Test::Test_LeastSquaresReconstruction()
 {
    typedef Transport::Reconstruction R;

    // 1. step: bounds, total variation, width of the front
    double width_first_order{0.}, width_minmod{0.}, width_least_squares{0.};
    for ( const R reconstruction : { R::PIECEWISE_CONSTANT, R::MINMOD, R::LIMITED_LEAST_SQUARES } )
      {
         LineModel line;
         line.Assign( step, 1. );
         Transport transport( line.model, "Model" );
         transport.SetReconstruction( reconstruction );
         _test( transport.GetReconstruction() == reconstruction );
         transport.SetVerbose( verbose );
         const string name( reconstruction == R::PIECEWISE_CONSTANT ? "1D_step-first_order"
                            : reconstruction == R::MINMOD ? "1D_step-minmod" : "1D_step-least_squares" );
         output( line.model, name, 0 );
         const double initial_variation{ totalVariation( line.Concentration() ) };
         for ( int interval{0}; interval<5; ++interval ) {
              transport.AdvectVariable( 0.1 / tracer_velocity );
              output( line.model, name, interval+1 );
              const Profile profile( line.Concentration() );
              _test( totalVariation( profile ) <= initial_variation + round_off );
              for ( const auto& p : profile ) _test( p.second >= -round_off && p.second <= 1. + round_off );
           }
         const double width{ frontWidth( line.Concentration() ) };
         if      ( reconstruction == R::PIECEWISE_CONSTANT ) width_first_order   = width;
         else if ( reconstruction == R::MINMOD )             width_minmod        = width;
         else                                                width_least_squares = width;
      }
    note( "1D step, front width in cells, first order", width_first_order*cells );
    note( "1D step, front width in cells, minmod", width_minmod*cells );
    note( "1D step, front width in cells, least squares", width_least_squares*cells );
    _test( width_least_squares < 0.5 * width_first_order );
    _test( width_least_squares <= width_minmod + 2.5/cells );

    // 2. smooth monotone front: second order
    const Function profile( front( 0.4, 0.045 ) );
    const double   distance{ 0.2 };
    vector<double> l1;
    for ( const size_t n : { 50U, 100U, 200U } )
      {
         LineModel line( n );
         line.Assign( profile, 1. );
         Transport transport( line.model, "Model" );
         transport.SetReconstruction( R::LIMITED_LEAST_SQUARES );
         transport.AdvectVariable( distance / tracer_velocity );
         l1.push_back( line.Errors( profile, distance ).first );
      }
    note( "1D front, least squares, L1 error with 100 cells", l1[1] );
    note( "1D front, least squares, order 50-100", log2( l1[0]/l1[1] ) );
    note( "1D front, least squares, order 100-200", log2( l1[1]/l1[2] ) );
    _test( log2( l1[0]/l1[1] ) > 1.5 );
    _test( log2( l1[1]/l1[2] ) > 1.8 );
 }


// ---------------------------------------------------------------------------------------------------------------------
// heat
// ---------------------------------------------------------------------------------------------------------------------

/**
    Heat: the storage coefficient is the volumetric heat capacity of the fluid-saturated rock, the flux coefficient
    that of the fluid. The thermal front travels with the velocity

        ( rho c )_fluid * darcy velocity / ( rho c )_bulk,

    i.e. it lags behind a tracer front. 'temperature' is added to the variables of the model; 'concentration'
    must be left alone.
*/
void KurganovSinglePhase_Transport_Test::Test_HeatTransport()
 {
    const double fluid_heat_capacity{ 4.2e6 };  // J m-3 K-1
    const double bulk_heat_capacity{  2.8e6 };
    const double thermal_velocity{ fluid_heat_capacity * darcy_velocity / bulk_heat_capacity }; // 0.75, the tracer has 2
    const char*  temperature{ "temperature" };

    const Function profile( front( 0.4, 0.045 ) );
    const double   distance{ 0.2 };

    // 1. reference: the tracer, displaced by the same distance
    double tracer_error{0.};
    size_t tracer_steps{0};
    {
      LineModel line;
      line.Assign( profile, 1. );
      Transport transport( line.model, "Model" );
      tracer_steps = transport.AdvectVariable( distance / tracer_velocity );
      tracer_error = line.Errors( profile, distance ).first;
    }

    // 2. heat
    LineModel line;
    line.Assign( uniform(0.3), 0.3 ); // 'concentration'
    const Profile concentration_before( line.Concentration() );
    createVariable( line.model, temperature, "T", NODE );
    const Index t_key( line.model.Database().StorageKey(temperature) );
    for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.NodesEnd(); ++nit ) {
         const double x{ (*nit)->Coordinate()[0] };
         (*nit)->Store( t_key, makeScalar( x < 1.0e-12 ? DIRICH : ANY, x < 1.0e-12 ? 1. : line.Average(profile,x) ) );
      }
    Transport transport( line.model, "Model" );
    transport.SetTransportedVariable( temperature );
    transport.SetCoefficients( [bulk_heat_capacity]( const Element<1U>& ) { return bulk_heat_capacity; },
                               [fluid_heat_capacity]( const Element<1U>& ) { return fluid_heat_capacity; } );

    // capacity of the finite volumes; heat content
    double capacity{0.};
    for ( size_t j{0}; j<line.domain.Nodes(); ++j ) capacity += transport.Capacity(j);
    _equal( capacity, bulk_heat_capacity * model_length, 1.0e-9 * capacity );
    const double initial_content{ transport.TracerContent() };

    // the time increment follows from the thermal velocity
    {
      LineModel tracer_line;
      tracer_line.Assign( uniform(0.), 0. );
      Transport tracer_transport( tracer_line.model, "Model" );
      _equal( transport.TimeIncrement(), tracer_transport.TimeIncrement() * tracer_velocity / thermal_velocity,
              1.0e-12 * transport.TimeIncrement() );
    }

    const double time_interval{ distance / thermal_velocity };
    const size_t steps{ transport.AdvectVariable( time_interval ) };
    _test( steps == tracer_steps ); // same Courant number, same displacement

    // the front is where it should be, as accurately as the tracer front
    const double error{ line.Errors( profile, distance, temperature ).first };
    note( "1D heat, L1 error", error );
    note( "1D tracer, L1 error for the same displacement", tracer_error );
    _equal( error, tracer_error, 1.0e-9 );

    // heat balance: the inlet supplies ( rho c )_fluid * q * T_inlet
    _equal( transport.CumulativeTracerInflow(), fluid_heat_capacity * darcy_velocity * 1. * time_interval,
            1.0e-9 * transport.CumulativeTracerInflow() );
    _equal( balanceDefect( transport, initial_content ), 0., 1.0e-9 * initial_content );

    // 'concentration' has not been touched
    _test( line.Concentration() == concentration_before );

    // empty coefficient functions are refused
    size_t exceptions{0};
    try { transport.SetCoefficients( Transport::ElementCoefficient(), []( const Element<1U>& ) { return 1.; } ); }
    catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetCoefficients( []( const Element<1U>& ) { return 1.; }, Transport::ElementCoefficient() ); }
    catch ( const csmp::Exception& ) { ++exceptions; }
    _test( exceptions == 2 );
 }


// ---------------------------------------------------------------------------------------------------------------------
// sources
// ---------------------------------------------------------------------------------------------------------------------

/**
    Sources of the transported quantity are distributed variables, placed on the nodes (rate into the finite volume)
    or on the elements (rate per unit bulk volume), which are read whenever AdvectVariable() is called.
    Without flow, a source raises the value of a finite volume at the rate 'supply / capacity'. There is no limit
    on the time increment: a single step covers the time interval.
*/
void KurganovSinglePhase_Transport_Test::Test_SourcesWithoutFlow()
 {
    LineModel line( cells, 0. );
    createVariable( line.model, "nodal tracer source", "nqc", NODE );
    createVariable( line.model, "tracer source",       "qc",  ELEMENT );
    const Index node_key( line.model.Database().StorageKey("nodal tracer source") );
    const Index element_key( line.model.Database().StorageKey("tracer source") );

    line.AssignFree( uniform(0.2) );
    Transport transport( line.model, "Model" );
    _test( transport.TimeIncrement() == numeric_limits<double>::max() );
    _test( transport.AdvectVariable( 1. ) == 0 ); // nothing to do

    // 1. NODE variable
    Node<1U>* const interior{ line.NodeAt( 0.5 ) };
    Node<1U>* const boundary{ line.NodeAt( 1.0 ) };
    _test( interior != nullptr && boundary != nullptr );
    const double rate{ 0.003 }, time_interval{ 2. };
    interior->Store( node_key, makeScalar(PLAIN, 2.*rate) );
    boundary->Store( node_key, makeScalar(PLAIN,-0.5*rate) );  // a sink
    _test( transport.AdvectVariable( 1. ) == 0 );              // the variable has not been named yet
    transport.SetSourceVariable( "nodal tracer source" );
    const double initial_content{ transport.TracerContent() };

    for ( const auto integration : { Transport::TimeIntegration::FORWARD_EULER, Transport::TimeIntegration::SSP_RK2,
                                     Transport::TimeIntegration::SSP_RK3 } )
      {
         line.AssignFree( uniform(0.2) );
         transport.ResetCumulativeTracerFlows();
         transport.SetTimeIntegration( integration );
         _test( transport.AdvectVariable( time_interval ) == 1 );

         _equal( transport.Capacity( interior->Idx() ), porosity * line.dx,       round_off );
         _equal( transport.Capacity( boundary->Idx() ), porosity * line.dx * 0.5, round_off );
         for ( const auto& p : line.Concentration() ) {
              double expected{ 0.2 };
              if ( fabs( p.first - 0.5 ) < 1.0e-9 ) expected += 2.*rate   * time_interval / ( porosity * line.dx );
              if ( fabs( p.first - 1.0 ) < 1.0e-9 ) expected -= 0.5*rate  * time_interval / ( porosity * line.dx * 0.5 );
              _equal( p.second, expected, round_off );
           }
         _equal( transport.CumulativeSourceInput(), 1.5 * rate * time_interval, round_off );
         _equal( transport.CumulativeTracerInflow(), 0., 0. );
         _equal( transport.CumulativeTracerOutflow(), 0., 0. );
         _equal( balanceDefect( transport, initial_content ), 0., round_off );
      }

    // 2. the rates change with time: each call uses the current values
    line.AssignFree( uniform(0.) );
    transport.ResetCumulativeTracerFlows();
    double expected_at_interior{0.};
    for ( int interval{1}; interval<=4; ++interval ) {
         const double current_rate{ rate * interval * ( interval % 2 == 0 ? -1. : 1. ) }; // alternates in sign
         interior->Store( node_key, makeScalar(PLAIN,current_rate) );
         boundary->Store( node_key, makeScalar(PLAIN,0.) );
         _test( transport.AdvectVariable( 0.5 ) == 1 );
         expected_at_interior += current_rate * 0.5 / ( porosity * line.dx );
         _equal( interior->Read( line.c_key ), expected_at_interior, round_off );
      }
    _equal( transport.CumulativeSourceInput(), rate * 0.5 * ( 1. - 2. + 3. - 4. ), round_off );
    _equal( boundary->Read( line.c_key ), 0., 0. );

    // 3. ELEMENT variable: uniform rate per unit volume in the elements between x = 0.3 and x = 0.5
    const double density{ 0.05 };
    for ( auto eit=line.domain.CellsBegin(); eit!=line.domain.CellsEnd(); ++eit ) {
         const double x{ (*eit)->BaryCenter()[0] };
         (*eit)->Store( element_key, makeScalar( PLAIN, ( x > 0.3 && x < 0.5 ) ? density : 0. ) );
      }
    line.AssignFree( uniform(0.) );
    transport.SetSourceVariable( "tracer source" );
    transport.ResetCumulativeTracerFlows();
    _test( transport.AdvectVariable( time_interval ) == 1 );
    for ( const auto& p : line.Concentration() ) {
         double expected{0.};  // an element supplies half of what it receives to each of its two finite volumes
         if      ( p.first > 0.3 + 1.0e-9 && p.first < 0.5 - 1.0e-9 )                     expected = density * time_interval / porosity;
         else if ( fabs( p.first - 0.3 ) < 1.0e-9 || fabs( p.first - 0.5 ) < 1.0e-9 )     expected = 0.5 * density * time_interval / porosity;
         _equal( p.second, expected, round_off );
      }
    _equal( transport.CumulativeSourceInput(), density * 0.2 * time_interval, round_off );
    _equal( transport.TracerContent(), density * 0.2 * time_interval, round_off );

    // 4. an empty name switches the sources off
    transport.SetSourceVariable( "" );
    _test( transport.AdvectVariable( 1. ) == 0 );

    // source variables must be scalars on nodes or elements
    size_t exceptions{0};
    try { transport.SetSourceVariable( "velocity" ); }              catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetFluidSourceVariable( "facet area" ); }       catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetInjectedValueVariable( "sector volume" ); }  catch ( const csmp::Exception& ) { ++exceptions; }
    _test( exceptions == 3 );
 }



/**
    Injection at x = 0.5 into a line that is open at both ends: the velocity is -Q/2 to the left and +Q/2 to the right
    of the injector. The balance of the flows across the facets of the finite volume of the injector is Q.

    1. Without a declared source, the fluid that appears there has the value of the finite volume: a uniform value
       remains uniform.
    2. With the fluid source in 'nodal fluid volume source' and the value 1 of the injected fluid in another nodal
       variable, two fronts travel outwards with the tracer velocity; what the model gains is Q * 1 * time.
       The value of the injected fluid then changes, and the model fills with the new value. The same with
       the fluid source and the injected value as element variables.
    3. Withdrawal: the velocity is reversed. Fluid leaves with the value of the finite volume of the sink, and both
       ends are inflow boundaries.
*/
void KurganovSinglePhase_Transport_Test::Test_InjectionAndWithdrawal()
 {
    const double Q{ 2. * darcy_velocity }; // per unit cross-sectional area
    const Function away_from_centre = []( double x ) { return x < 0.5 ? -darcy_velocity : darcy_velocity; };
    const Function towards_centre   = []( double x ) { return x < 0.5 ? darcy_velocity : -darcy_velocity; };

    // 1. no declared source
    {
      LineModel line;
      line.SetVelocity( away_from_centre );
      line.AssignFree( uniform(0.6) );
      Transport transport( line.model, "Model" );
      _equal( transport.IncomingVolumetricFlow(), 0., round_off );
      _equal( transport.OutgoingVolumetricFlow(), Q, round_off );
      const double initial_content{ transport.TracerContent() };
      const double time_interval{ 0.3 / tracer_velocity };
      _test( transport.AdvectVariable( time_interval ) > 0 );
      for ( const auto& p : line.Concentration() ) _equal( p.second, 0.6, round_off );
      _equal( transport.CumulativeTracerOutflow(), Q * 0.6 * time_interval, round_off );
      _equal( transport.CumulativeSourceInput(),   Q * 0.6 * time_interval, round_off ); // the fluid that appeared
      _equal( balanceDefect( transport, initial_content ), 0., round_off );
    }

    // 2. injection of fluid with the value 1 into fluid with the value 0
    for ( const auto reconstruction : { Transport::Reconstruction::PIECEWISE_CONSTANT, Transport::Reconstruction::MINMOD,
                                        Transport::Reconstruction::LIMITED_LEAST_SQUARES } )
      {
         LineModel line;
         line.SetVelocity( away_from_centre );
         line.AssignFree( uniform(0.) );
         createVariable( line.model, "injected concentration", "cinj", NODE );
         const Index q_key( line.model.Database().StorageKey("nodal fluid volume source") );
         const Index injected_key( line.model.Database().StorageKey("injected concentration") );
         line.model.InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
         line.NodeAt(0.5)->Store( q_key, makeScalar(PLAIN,Q) );
         line.NodeAt(0.5)->Store( injected_key, makeScalar(PLAIN,1.) );

         Transport transport( line.model, "Model" );
         transport.SetReconstruction( reconstruction );
         const double flow_only_increment{ transport.TimeIncrement() };
         transport.SetFluidSourceVariable( "nodal fluid volume source" );
         _equal( transport.TimeIncrement(), flow_only_increment, 0. ); // without a value of the injected fluid: no effect
         transport.SetInjectedValueVariable( "injected concentration" );
         _test( transport.TimeIncrement() <= flow_only_increment );    // the injected fluid displaces the fluid of the finite volume

         const double time_interval{ 0.3 / tracer_velocity }; // the fronts get to x = 0.2 and x = 0.8
         transport.AdvectVariable( time_interval );
         const Profile profile( line.Concentration() );
         double error{0.};
         for ( size_t i{0}; i<profile.size(); ++i ) {
              _test( profile[i].second >= -round_off && profile[i].second <= 1. + round_off );
              _equal( profile[i].second, profile[ profile.size()-1-i ].second, round_off ); // symmetry
              error += fabs( profile[i].second - ( fabs( profile[i].first - 0.5 ) < 0.3 ? 1. : 0. ) ) * line.dx;
           }
         note( "1D injection, L1 error", error );
         _test( error < ( reconstruction == Transport::Reconstruction::PIECEWISE_CONSTANT ? 0.12 : 0.04 ) );
         _equal( transport.CumulativeSourceInput(), Q * 1. * time_interval, 1.0e-9 );
         _equal( transport.CumulativeTracerOutflow(), 0., 1.0e-5 ); // the diffuse tail of the first-order front arrives early
         _equal( transport.TracerContent() + transport.CumulativeTracerOutflow(), Q * 1. * time_interval, 1.0e-9 );
         _equal( balanceDefect( transport, 0. ), 0., round_off );

         // later, the model is filled with the injected fluid
         transport.AdvectVariable( 3. * model_length / tracer_velocity );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 1., 1.0e-9 );

         // the injected value changes
         line.NodeAt(0.5)->Store( injected_key, makeScalar(PLAIN,0.4) );
         transport.AdvectVariable( 3. * model_length / tracer_velocity );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 0.4, 1.0e-9 );

         // injection stops: the flow continues to bring in fluid at the injector, now with the value found there
         line.NodeAt(0.5)->Store( q_key, makeScalar(PLAIN,0.) );
         transport.AdvectVariable( 0.5 * model_length / tracer_velocity );
         for ( const auto& p : line.Concentration() ) _equal( p.second, 0.4, 1.0e-9 );
      }

    // 2b. element variables: the fluid source is spread over the two elements next to x = 0.5
    {
      LineModel line;
      line.SetVelocity( away_from_centre );
      line.AssignFree( uniform(0.) );
      createVariable( line.model, "injected concentration", "cinj", ELEMENT );
      const Index q_key( line.model.Database().StorageKey("fluid volume source") );
      const Index injected_key( line.model.Database().StorageKey("injected concentration") );
      for ( auto eit=line.domain.CellsBegin(); eit!=line.domain.CellsEnd(); ++eit ) {
           const bool next_to_centre{ fabs( (*eit)->BaryCenter()[0] - 0.5 ) < line.dx };
           (*eit)->Store( q_key, makeScalar( PLAIN, next_to_centre ? Q / ( 2. * line.dx ) : 0. ) );
           (*eit)->Store( injected_key, makeScalar( PLAIN, 1. ) );
        }
      Transport transport( line.model, "Model" );
      transport.SetFluidSourceVariable( "fluid volume source" );
      transport.SetInjectedValueVariable( "injected concentration" );
      transport.AdvectVariable( 0.3 / tracer_velocity );
      const Profile profile( line.Concentration() );
      for ( size_t i{0}; i<profile.size(); ++i ) {
           _test( profile[i].second >= -round_off && profile[i].second <= 1. + round_off );
           _equal( profile[i].second, profile[ profile.size()-1-i ].second, round_off ); // symmetry
        }
      _test( profile[ profile.size()/2 ].second > 0.99 );  // at the injector
      _test( profile[ 5 ].second < 0.01 );                 // ahead of the front
      _equal( balanceDefect( transport, 0. ), 0., round_off );
      transport.AdvectVariable( 3. * model_length / tracer_velocity );
      for ( const auto& p : line.Concentration() ) _equal( p.second, 1., 1.0e-9 );
    }

    // 3. withdrawal
    {
      LineModel line;
      line.SetVelocity( towards_centre );
      line.AssignFree( uniform(0.6) );
      createVariable( line.model, "injected concentration", "cinj", NODE );
      line.model.InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
      line.NodeAt(0.5)->Store( line.model.Database().StorageKey("nodal fluid volume source"), makeScalar(PLAIN,-Q) );
      Transport transport( line.model, "Model" );
      transport.SetFluidSourceVariable( "nodal fluid volume source" ); // a sink needs no treatment
      transport.SetInjectedValueVariable( "injected concentration" );
      _equal( transport.IncomingVolumetricFlow(), Q, round_off );
      _equal( transport.OutgoingVolumetricFlow(), 0., round_off );
      const double initial_content{ transport.TracerContent() };
      const double time_interval{ 0.3 / tracer_velocity };
      transport.AdvectVariable( time_interval );
      for ( const auto& p : line.Concentration() ) _equal( p.second, 0.6, round_off );
      _equal( transport.CumulativeTracerInflow(),  Q * 0.6 * time_interval, round_off );
      _equal( transport.CumulativeSourceInput(),  -Q * 0.6 * time_interval, round_off ); // withdrawn
      _equal( balanceDefect( transport, initial_content ), 0., round_off );

      // fixed values at both ends: the sink withdraws whatever arrives; the model fills with the boundary value
      for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.NodesEnd(); ++nit )
        if ( (*nit)->AtBoundary() != NOT ) (*nit)->Store( line.c_key, makeScalar(DIRICH,1.) );
      transport.AdvectVariable( 3. * model_length / tracer_velocity );
      for ( const auto& p : line.Concentration() ) _equal( p.second, 1., 1.0e-9 );
    }
 }


// ---------------------------------------------------------------------------------------------------------------------
// flow transients
// ---------------------------------------------------------------------------------------------------------------------

/**
    The velocity changes between calls of AdvectVariable(), which works with the current 'velocity'.
    UpdateVolumetricFlows() is only needed to query the time increment or the flows before the next call.
    A pulse is carried to the right, at two different speeds, and back to where it started.
*/
void KurganovSinglePhase_Transport_Test::Test_ReversingFlow()
 {
    const Function profile( pulse( 0.4, 0.07 ) );
    double errors[2] = { 0., 0. };
    int    i{0};
    for ( const auto reconstruction : { Transport::Reconstruction::PIECEWISE_CONSTANT, Transport::Reconstruction::MINMOD } )
      {
         LineModel line;
         line.AssignFree( profile );
         Transport transport( line.model, "Model" );
         transport.SetReconstruction( reconstruction );
         const double initial_content{ transport.TracerContent() };
         const double increment{ transport.TimeIncrement() };

         transport.AdvectVariable( 0.1 / tracer_velocity );            // 0.1 to the right

         line.SetVelocity( []( double ) { return 2. * darcy_velocity; } );
         _equal( transport.TimeIncrement(), increment, 0. );          // not yet known
         transport.UpdateVolumetricFlows();
         _equal( transport.TimeIncrement(), 0.5 * increment, round_off );
         _equal( transport.IncomingVolumetricFlow(), 2. * darcy_velocity, round_off );
         transport.AdvectVariable( 0.1 / ( 2. * tracer_velocity ) );   // another 0.1 to the right, twice as fast
         _test( line.Errors( profile, 0.2 ).first < ( i == 0 ? 0.1 : 0.003 ) );
         if ( i == 1 ) note( "1D reversing flow, L1 error at the turning point", line.Errors( profile, 0.2 ).first );

         line.SetVelocity( []( double ) { return -darcy_velocity; } );
         transport.AdvectVariable( 0.2 / tracer_velocity );            // 0.2 to the left
         _equal( transport.TimeIncrement(), increment, round_off );

         errors[i] = line.Errors( profile, 0. ).first;
         for ( const auto& p : line.Concentration() ) _test( p.second >= -round_off && p.second <= 1. + round_off );
         _equal( transport.TracerContent(), initial_content, 1.0e-6 ); // the pulse has stayed away from the boundaries
         _equal( balanceDefect( transport, initial_content ), 0., round_off );
         ++i;
      }
    note( "1D reversing flow, L1 error, first order", errors[0] );
    note( "1D reversing flow, L1 error, second order", errors[1] );
    _test( errors[1] < 0.003 );
    _test( errors[1] < 0.25 * errors[0] );
 }



/**
    Flow that is not divergence-free, as during a pressure transient: the velocity v0 ( 1 + a x ) increases along the
    line because the fluid expands (a > 0), or decreases because fluid goes into storage (a < 0). The fluid volume
    that appears or disappears in a finite volume has the value of that finite volume. Therefore,

    - a uniform value remains uniform, although more (or less) fluid leaves each finite volume than enters it,
    - a profile is carried along the characteristics dx/dt = v0 ( 1 + a x ) / porosity without change of its values:
      c( x, t ) = c0( x0 ),  x0 = ( ( 1 + a x ) exp( -a v0 t / porosity ) - 1 ) / a.
*/
void KurganovSinglePhase_Transport_Test::Test_ExpandingFluid()
 {
    const double v0{ 0.25 };
    for ( const double a : { 1., -0.5 } )
      {
         const Function velocity = [v0,a]( double x ) { return v0 * ( 1. + a * x ); };

         // 1. uniform value
         {
           LineModel line;
           line.SetVelocity( velocity );
           line.AssignFree( uniform(0.6) );
           Transport transport( line.model, "Model" );
           const double initial_content{ transport.TracerContent() };
           // the flows at the two ends differ
           _equal( transport.IncomingVolumetricFlow(), v0 * ( 1. + a * 0.5 * line.dx ), round_off );
           _equal( transport.OutgoingVolumetricFlow(), v0 * ( 1. + a * ( 1. - 0.5 * line.dx ) ), round_off );
           transport.AdvectVariable( 0.5 );
           for ( const auto& p : line.Concentration() ) _equal( p.second, 0.6, round_off );
           _equal( transport.TracerContent(), initial_content, round_off );
           // what appeared (a > 0) or went into storage (a < 0) is recorded as a source
           _equal( transport.CumulativeSourceInput(),
                   0.6 * ( transport.OutgoingVolumetricFlow() - transport.IncomingVolumetricFlow() ) * 0.5, round_off );
           _equal( balanceDefect( transport, initial_content ), 0., round_off );
         }

         // 2. smooth front, compared with the solution along the characteristics
         const double time_interval{ 0.25 };
         const auto   initial = []( double x ) { return 0.5 * ( 1. - tanh( ( x - 0.35 ) / 0.045 ) ); };
         vector<double> l1;
         for ( const size_t n : { 50U, 100U, 200U } )
           {
              LineModel line( n );
              line.SetVelocity( velocity );
              for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.NodesEnd(); ++nit ) {
                   const double x{ (*nit)->Coordinate()[0] };
                   (*nit)->Store( line.c_key, makeScalar( x < 1.0e-12 ? DIRICH : ANY, initial(x) ) );
                }
              Transport transport( line.model, "Model" );
              const double initial_content{ transport.TracerContent() };
              transport.AdvectVariable( time_interval );
              double error{0.};
              const Profile profile( line.Concentration() );
              for ( size_t i{1}; i+1<profile.size(); ++i ) {
                   const double x0{ ( ( 1. + a * profile[i].first ) * exp( -a * v0 * time_interval / porosity ) - 1. ) / a };
                   error += fabs( profile[i].second - initial(x0) ) * line.dx;
                   _test( profile[i].second >= -round_off && profile[i].second <= 1. + round_off );
                }
              l1.push_back( error );
              _equal( balanceDefect( transport, initial_content ), 0., round_off );
           }
         note( "1D expanding fluid, a", a );
         note( "   L1 error with 100 cells", l1[1] );
         note( "   order 50-100", log2( l1[0]/l1[1] ) );
         note( "   order 100-200", log2( l1[1]/l1[2] ) );
         _test( l1[1] < 0.004 );
         _test( log2( l1[0]/l1[1] ) > 1.4 );
         _test( log2( l1[1]/l1[2] ) > 1.4 );
      }
 }


// ---------------------------------------------------------------------------------------------------------------------
// material properties that vary from element to element
// ---------------------------------------------------------------------------------------------------------------------

/**
    The finite volumes are those of the FE-FVM of Paluszny, Matthai & Hohmeyer (Geofluids 7, 2007): each element is
    divided into sectors by facets that connect the midpoints of its edges (faces) with its barycentre. A finite
    volume is the union of the sectors around a node, so that it straddles material interfaces, while every facet
    lies inside an element, where porosity and velocity are constant.

    1. Line: the porosity halves at x = 0.5. The capacity of the finite volume at the interface is the sum of its
       two sectors, the front travels twice as fast in the second half, and the tracer is conserved. Exact solution
       along the characteristics.
    2. Plane: two layers of different porosity, flow parallel to the layering. Away from the interface the fronts
       travel as in line models with the porosity of the respective layer.
*/
void KurganovSinglePhase_Transport_Test::Test_HeterogeneousPorosity()
 {
    const double porosity_2{ 0.5 * porosity };

    // 1. line
    {
      const auto   initial = []( double x ) { return 0.5 * ( 1. - tanh( ( x - 0.3 ) / 0.045 ) ); };
      const double time_interval{ 0.175 };  // the front gets to x = 0.5 + 4 * ( 0.175 - 0.1 ) = 0.8
      vector<double> l1;
      for ( const size_t n : { 50U, 100U, 200U } )
        {
           LineModel line( n );
           const Index phi_key( line.model.Database().StorageKey("porosity") );
           for ( auto eit=line.domain.CellsBegin(); eit!=line.domain.CellsEnd(); ++eit )
             (*eit)->Store( phi_key, makeScalar( PLAIN, (*eit)->BaryCenter()[0] < 0.5 ? porosity : porosity_2 ) );
           for ( auto nit=line.domain.NodesBegin(); nit!=line.domain.NodesEnd(); ++nit ) {
                const double x{ (*nit)->Coordinate()[0] };
                (*nit)->Store( line.c_key, makeScalar( x < 1.0e-12 ? DIRICH : ANY, initial(x) ) );
             }
           Transport transport( line.model, "Model" );

           // capacities: one sector of each material at the interface
           _equal( transport.Capacity( line.NodeAt(0.5)->Idx() ), 0.5 * line.dx * ( porosity + porosity_2 ), round_off );
           _equal( transport.Capacity( line.NodeAt(0.5 - line.dx)->Idx() ), line.dx * porosity,   round_off );
           _equal( transport.Capacity( line.NodeAt(0.5 + line.dx)->Idx() ), line.dx * porosity_2, round_off );
           // the time increment is set by the faster half
           _equal( transport.TimeIncrement(), transport.CFL() * porosity_2 * 0.5 * line.dx / darcy_velocity, round_off );

           const double initial_content{ transport.TracerContent() };
           const double initial_variation{ totalVariation( line.Concentration() ) };
           if ( n == 100U ) output( line.model, "1D_two_porosities", 0, { "concentration", "porosity" } );
           transport.AdvectVariable( time_interval );
           if ( n == 100U ) output( line.model, "1D_two_porosities", 1, { "concentration", "porosity" } );
           const Profile profile( line.Concentration() );
           _test( totalVariation( profile ) <= initial_variation + round_off );
           double error{0.};
           for ( size_t i{1}; i+1<profile.size(); ++i ) {
                const double x{ profile[i].first };
                // where the fluid now at x was at time zero
                const double time_in_second_half{ x > 0.5 ? ( x - 0.5 ) * porosity_2 / darcy_velocity : 0. };
                const double x0{ time_in_second_half < time_interval
                                 ? min( x, 0.5 ) - ( time_interval - time_in_second_half ) * darcy_velocity / porosity
                                 : x - time_interval * darcy_velocity / porosity_2 };
                error += fabs( profile[i].second - initial(x0) ) * line.dx;
                _test( profile[i].second >= -round_off && profile[i].second <= 1. + round_off );
             }
           l1.push_back( error );
           _equal( transport.CumulativeTracerInflow(), darcy_velocity * initial(0.) * time_interval, round_off );
           _equal( balanceDefect( transport, initial_content ), 0., round_off );
        }
      note( "1D two porosities, L1 error with 100 cells", l1[1] );
      note( "1D two porosities, order 50-100", log2( l1[0]/l1[1] ) );
      note( "1D two porosities, order 100-200", log2( l1[1]/l1[2] ) );
      _test( l1[1] < 0.005 );
      _test( log2( l1[0]/l1[1] ) > 1.5 );
      _test( log2( l1[1]/l1[2] ) > 1.5 );
    }

    // 2. plane, layers
    {
      const size_t n{ 40 };
      const double time_interval{ 0.25 / tracer_velocity };  // fronts at x = 0.45 and at x = 0.7
      Profile reference[2];
      for ( int layer{0}; layer<2; ++layer ) {
           LineModel line( n );
           line.model.InputPropertyValue( "porosity", makeScalar( PLAIN, layer == 0 ? porosity : porosity_2 ) );
           line.Assign( step, 1. );
           Transport transport( line.model, "Model" );
           transport.SetReconstruction( Transport::Reconstruction::LIMITED_LEAST_SQUARES );
           transport.SetCFL( layer == 0 ? 0.5 * 0.475 : 0.475 );  // the time increment of the plane model
           transport.AdvectVariable( time_interval );
           reference[layer] = line.Concentration();
        }

      PlaneModel plane( n );
      const Index phi_key( plane.model->Database().StorageKey("porosity") );
      for ( auto eit=plane.domain->CellsBegin(); eit!=plane.domain->CellsEnd(); ++eit )
        (*eit)->Store( phi_key, makeScalar( PLAIN, (*eit)->BaryCenter()[1] < 0.5 ? porosity : porosity_2 ) );
      plane.SetVelocity( []( double, double ) { return make_pair( darcy_velocity, 0. ); } );
      LineModel averaging( n );
      plane.Assign( [&averaging]( double x, double ) { return x < 1.0e-12 ? 1. : averaging.Average( step, x ); },
                    []( double x, double ) { return x < 1.0e-12; } );
      Transport2D transport( *plane.model, "Model" );

      // capacities in the two layers and in the row of finite volumes on the interface
      const double h{ 1./static_cast<double>(n) };
      _equal( transport.Capacity( plane.NodeAt( 0.5, 0.25 )->Idx() ), h * h * porosity,   round_off );
      _equal( transport.Capacity( plane.NodeAt( 0.5, 0.75 )->Idx() ), h * h * porosity_2, round_off );
      _equal( transport.Capacity( plane.NodeAt( 0.5, 0.5  )->Idx() ), h * h * 0.5 * ( porosity + porosity_2 ), round_off );

      const double initial_content{ transport.TracerContent() };
      transport.SetVerbose( verbose );
      output( *plane.model, "2D_layers", 0, { "concentration", "porosity" } );
      transport.AdvectVariable( time_interval );
      output( *plane.model, "2D_layers", 1, { "concentration", "porosity" } );
      // The rows of finite volumes interact through the reconstruction only (there is no flow across the layering):
      // the limiter of a finite volume takes the values in the adjacent rows into account. The deviation from the
      // line models therefore decays with the distance from the interface.
      double near{0.}, far{0.}, minimum{1.}, maximum{0.};
      const long middle{ static_cast<long>(n)/2 };
      for ( const auto& value : plane.Grid() ) {
           const long i{ value.first.first }, j{ value.first.second };
           minimum = min( minimum, value.second );
           maximum = max( maximum, value.second );
           const double deviation{ fabs( value.second - reference[ j < middle ? 0 : 1 ][i].second ) };
           if ( labs( j - middle ) >= 10 )     far  = max( far,  deviation );
           else if ( labs( j - middle ) >= 3 ) near = max( near, deviation );
        }
      note( "2D layers, largest deviation from the line models, 3 to 9 rows from the interface", near );
      note( "2D layers, largest deviation from the line models, 10 or more rows from the interface", far );
      _test( near < 0.005 );
      _test( far  < 1.0e-8 );
      _test( minimum >= -round_off && maximum <= 1. + round_off );
      _equal( transport.CumulativeTracerInflow(), darcy_velocity * 1. * time_interval, round_off );
      _equal( balanceDefect( transport, initial_content ), 0., round_off );
    }
 }



// ---------------------------------------------------------------------------------------------------------------------
// two space dimensions
// ---------------------------------------------------------------------------------------------------------------------

void KurganovSinglePhase_Transport_Test::Test_2D_Settings()
 {
    const size_t n{ 10 };
    PlaneModel plane( n );
    plane.SetVelocity( []( double, double ) { return make_pair( darcy_velocity, 0. ); } );
    plane.Assign( []( double, double ) { return 0.; } );
    Transport2D transport( *plane.model, "Model" );

    // the reconstructions along a line are not available
    _test( transport.GetReconstruction() == Transport2D::Reconstruction::LIMITED_LEAST_SQUARES );
    _test( transport.GetTimeIntegration() == Transport2D::TimeIntegration::SSP_RK2 );
    size_t exceptions{0};
    try { transport.SetReconstruction( Transport2D::Reconstruction::MINMOD ); }              catch ( const csmp::Exception& ) { ++exceptions; }
    try { transport.SetReconstruction( Transport2D::Reconstruction::PIECEWISE_QUADRATIC ); } catch ( const csmp::Exception& ) { ++exceptions; }
    _test( exceptions == 2 );
    _test( transport.GetReconstruction() == Transport2D::Reconstruction::LIMITED_LEAST_SQUARES );

    // capacities: porosity * area of the finite volume, which is truncated at the boundary
    const double h{ 1./static_cast<double>(n) };
    double capacity{0.};
    for ( auto nit=plane.domain->NodesBegin(); nit!=plane.domain->NodesEnd(); ++nit ) {
         const double x{ (*nit)->Coordinate()[0] }, y{ (*nit)->Coordinate()[1] };
         const double fraction{ ( ( x < 1.0e-9 || x > 1.-1.0e-9 ) ? 0.5 : 1. ) * ( ( y < 1.0e-9 || y > 1.-1.0e-9 ) ? 0.5 : 1. ) };
         _equal( transport.Capacity( (*nit)->Idx() ), porosity * h * h * fraction, round_off );
         capacity += transport.Capacity( (*nit)->Idx() );
      }
    _equal( capacity, porosity, round_off );

    // flows across the boundary; the smallest finite volumes with outflow are those on the outflow boundary
    _equal( transport.IncomingVolumetricFlow(), darcy_velocity, round_off );
    _equal( transport.OutgoingVolumetricFlow(), darcy_velocity, round_off );
    _equal( transport.TimeIncrement(), transport.CFL() * porosity * 0.5 * h / darcy_velocity, round_off );
 }



/**
    Flow parallel to the x axis with a front that does not depend on y: the result must not depend on y either,
    and must equal that for a line with the same number of cells.
*/
void KurganovSinglePhase_Transport_Test::Test_2D_FlowAlongAxis()
 {
    const size_t n{ 40 };
    const double time_interval{ 0.5 / tracer_velocity };

    LineModel line( n );
    line.Assign( step, 1. );
    Transport line_transport( line.model, "Model" );
    line_transport.SetReconstruction( Transport::Reconstruction::LIMITED_LEAST_SQUARES );
    const size_t line_steps{ line_transport.AdvectVariable( time_interval ) };
    const Profile reference( line.Concentration() );

    PlaneModel plane( n );
    plane.SetVelocity( []( double, double ) { return make_pair( darcy_velocity, 0. ); } );
    // finite-volume averages of the step, as on the line
    plane.Assign( [&line]( double x, double ) { return x < 1.0e-12 ? 1. : line.Average( step, x ); },
                  []( double x, double ) { return x < 1.0e-12; } );
    Transport2D transport( *plane.model, "Model" );
    const double initial_content{ transport.TracerContent() };
    _test( transport.AdvectVariable( time_interval ) == line_steps );

    double deviation{0.};
    for ( const auto& value : plane.Grid() ) deviation = max( deviation, fabs( value.second - reference[ value.first.first ].second ) );
    note( "2D flow along x, largest deviation from the line model", deviation );
    _test( deviation < round_off );
    _equal( transport.CumulativeTracerInflow(), darcy_velocity * 1. * time_interval, round_off );
    _equal( balanceDefect( transport, initial_content ), 0., round_off );
 }



/**
    Flow oblique to the mesh: a smooth pulse is carried along the diagonal. The solution stays within its initial
    bounds (in particular, it does not become negative), the tracer is conserved, and the error decreases with
    second order, while first-order upwinding flattens the pulse.
*/
void KurganovSinglePhase_Transport_Test::Test_2D_DiagonalFlow()
 {
    const double component{ darcy_velocity / sqrt(2.) };
    const double distance{ 0.3 }, shift{ distance / sqrt(2.) };
    const auto   initial( pulse2D( 0.35, 0.35, 0.07 ) );
    const auto   exact( pulse2D( 0.35 + shift, 0.35 + shift, 0.07 ) );

    vector<double> l1;
    double first_order_error{0.}, first_order_peak{0.}, peak{0.};
    for ( const size_t n : { 20U, 40U, 80U } )
      for ( const bool second_order : { false, true } )
        {
           if ( !second_order && n != 40U ) continue;
           PlaneModel plane( n );
           plane.SetVelocity( [component]( double, double ) { return make_pair( component, component ); } );
           plane.Assign( initial );
           Transport2D transport( *plane.model, "Model" );
           if ( !second_order ) firstOrder( transport );
           const double initial_content{ transport.TracerContent() };
           const string name( string("2D_diagonal_pulse-") + ( second_order ? "least_squares" : "first_order" ) );
           if ( n == 40U ) { transport.SetVerbose( verbose );  output( *plane.model, name, 0 ); }
           transport.AdvectVariable( distance / tracer_velocity );
           if ( n == 40U ) output( *plane.model, name, 1 );
           const Statistics result( plane.Evaluate( exact ) );

           _test( result.minimum >= -round_off );
           _test( result.maximum <= 1. + round_off );
           _equal( transport.TracerContent(), initial_content, 1.0e-6 ); // only the tails of the pulse reach the boundary
           _equal( balanceDefect( transport, initial_content ), 0., round_off );
           if ( second_order ) l1.push_back( result.l1 );
           else                first_order_error = result.l1;
           if ( n == 40U ) ( second_order ? peak : first_order_peak ) = result.maximum;
        }
    note( "2D diagonal flow, L1 error, n = 40, first order", first_order_error );
    note( "2D diagonal flow, L1 error, n = 40", l1[1] );
    note( "2D diagonal flow, order 20-40", log2( l1[0]/l1[1] ) );
    note( "2D diagonal flow, order 40-80", log2( l1[1]/l1[2] ) );
    note( "2D diagonal flow, peak, first order", first_order_peak );
    note( "2D diagonal flow, peak", peak );
    _test( l1[1] < 0.3 * first_order_error );
    _test( log2( l1[0]/l1[1] ) > 1.4 );
    _test( log2( l1[1]/l1[2] ) > 1.8 );
    _test( peak > 0.75 );
    _test( first_order_peak < 0.6 );
 }



/**
    Sharpness of a front in oblique flow: a disc of the value 1 in a field of the value 0 is carried along the
    diagonal over 0.3 side lengths. The measure is the fraction of the finite volumes that hold values between
    5% and 95%, relative to this fraction at the start (the nodal values of a sharp disc have none).
*/
void KurganovSinglePhase_Transport_Test::Test_2D_SharpFront()
 {
    const size_t n{ 80 };
    const double component{ darcy_velocity / sqrt(2.) };
    const double radius{ 0.15 };
    const auto   disc = [radius]( double x, double y ) { return hypot( x - 0.35, y - 0.35 ) < radius ? 1. : 0.; };

    double smeared[2] = { 0., 0. };
    for ( const bool second_order : { false, true } )
      {
         PlaneModel plane( n );
         plane.SetVelocity( [component]( double, double ) { return make_pair( component, component ); } );
         plane.Assign( disc );
         Transport2D transport( *plane.model, "Model" );
         if ( !second_order ) firstOrder( transport );
         transport.SetVerbose( verbose );
         const double initial_content{ transport.TracerContent() };
         const string name( string("2D_diagonal_disc-") + ( second_order ? "least_squares" : "first_order" ) );
         output( *plane.model, name, 0 );
         for ( int stage{1}; stage<=3; ++stage ) {
              transport.AdvectVariable( 0.1 / tracer_velocity );
              output( *plane.model, name, stage );
           }

         size_t intermediate{0};
         for ( const auto& value : plane.Grid() ) {
              _test( value.second >= -round_off && value.second <= 1. + round_off );
              if ( value.second > 0.05 && value.second < 0.95 ) ++intermediate;
           }
         // in units of the finite volumes on the perimeter of the disc: mean width of the front in cells
         smeared[ second_order ] = static_cast<double>(intermediate) / ( 2. * pi * radius * static_cast<double>(n) );
         _equal( transport.TracerContent(), initial_content, 1.0e-9 );
         _equal( balanceDefect( transport, initial_content ), 0., 1.0e-9 );
      }
    note( "2D disc, width of the front in cells, first order", smeared[0] );
    note( "2D disc, width of the front in cells", smeared[1] );
    _test( smeared[1] < 6. );                 // measured: 4.4 cells, first order 12.2
    _test( smeared[1] < 0.5 * smeared[0] );
 }



/**
    Rigid-body rotation about the centre of the square: the direction of the flow with respect to the mesh varies
    from element to element, and there is in- and outflow at the corners. After one revolution the pulse is back
    where it started.
*/
void KurganovSinglePhase_Transport_Test::Test_2D_Rotation()
 {
    const size_t n{ 40 };
    const double angular_velocity{ porosity };             // of the Darcy velocity; the tracer rotates with 1 rad per unit time
    const auto   rotation = [angular_velocity]( double x, double y ) {
                     return make_pair( -angular_velocity * ( y - 0.5 ), angular_velocity * ( x - 0.5 ) ); };
    const auto   initial( pulse2D( 0.5, 0.72, 0.07 ) );
    const double revolution{ 2. * pi };

    double peaks[2] = { 0., 0. }, errors[2] = { 0., 0. };
    for ( const bool second_order : { false, true } )
      {
         PlaneModel plane( n );
         plane.SetVelocity( rotation );
         plane.Assign( initial );
         Transport2D transport( *plane.model, "Model" );
         if ( !second_order ) firstOrder( transport );
         const double initial_content{ transport.TracerContent() };
         transport.SetVerbose( verbose );
         const string name( string("2D_rotation-") + ( second_order ? "least_squares" : "first_order" ) );
         output( *plane.model, name, 0, { "concentration", "velocity" } );

         // a quarter of a revolution: the pulse is at ( 0.28, 0.5 )
         transport.AdvectVariable( 0.25 * revolution );
         output( *plane.model, name, 1, { "concentration", "velocity" } );
         const Statistics quarter( plane.Evaluate( pulse2D( 0.28, 0.5, 0.07 ) ) );
         _test( quarter.minimum >= -round_off && quarter.maximum <= 1. + round_off );
         if ( second_order ) {
              note( "2D rotation, quarter revolution, L1 error", quarter.l1 );
              _test( quarter.l1 < 0.004 );
           }

         transport.AdvectVariable( 0.75 * revolution );
         output( *plane.model, name, 4, { "concentration", "velocity" } ); // stage = quarter revolutions
         const Statistics result( plane.Evaluate( initial ) );
         _test( result.minimum >= -round_off && result.maximum <= 1. + round_off );
         if ( second_order ) _equal( transport.TracerContent(), initial_content, 1.0e-6 ); // the pulse stays away from the boundary
         _equal( balanceDefect( transport, initial_content ), 0., round_off );
         peaks[ second_order ]  = result.maximum;
         errors[ second_order ] = result.l1;

         // uniform value: preserved although the boundary is partly in-, partly outflow
         plane.Assign( []( double, double ) { return 0.6; } );
         transport.AdvectVariable( 0.1 * revolution );
         const Statistics uniform_result( plane.Evaluate( []( double, double ) { return 0.6; } ) );
         _equal( uniform_result.minimum, 0.6, round_off );
         _equal( uniform_result.maximum, 0.6, round_off );
      }
    note( "2D rotation, peak after one revolution, first order", peaks[0] );
    note( "2D rotation, peak after one revolution", peaks[1] );
    note( "2D rotation, L1 error, first order", errors[0] );
    note( "2D rotation, L1 error", errors[1] );
    _test( peaks[0] < 0.3 );
    _test( peaks[1] > 0.6 );
    _test( errors[1] < 0.35 * errors[0] );
 }



/**
    Mesh of distorted quadrilaterals: the finite volumes are irregular polygons, their centroids do not coincide
    with the nodes, and the facets are neither parallel nor normal to the flow.
*/
void KurganovSinglePhase_Transport_Test::Test_2D_DistortedMesh()
 {
    const size_t n{ 40 };
    const bool   skewed{ true };

    // 1. diagonal flow: bounds, conservation, accuracy close to that on the regular mesh
    {
      const double component{ darcy_velocity / sqrt(2.) };
      const double distance{ 0.3 }, shift{ distance / sqrt(2.) };
      PlaneModel plane( n, skewed );
      plane.SetVelocity( [component]( double, double ) { return make_pair( component, component ); } );
      plane.Assign( pulse2D( 0.35, 0.35, 0.07 ) );
      Transport2D transport( *plane.model, "Model" );

      // the mesh is distorted indeed, and the capacities add up to the pore volume
      double capacity{0.}, smallest{ numeric_limits<double>::max() }, largest{0.};
      for ( auto nit=plane.domain->NodesBegin(); nit!=plane.domain->NodesEnd(); ++nit ) {
           const double value{ transport.Capacity( (*nit)->Idx() ) };
           capacity += value;
           if ( (*nit)->AtBoundary() == NOT ) { smallest = min( smallest, value ); largest = max( largest, value ); }
        }
      note( "2D distorted mesh, ratio of largest to smallest interior finite volume", largest/smallest );
      _test( largest > 1.1 * smallest );
      double area{0.};
      for ( auto eit=plane.domain->CellsBegin(); eit!=plane.domain->CellsEnd(); ++eit ) area += (*eit)->Volume();
      _equal( capacity, porosity * area, 1.0e-9 * capacity );

      const double initial_content{ transport.TracerContent() };
      output( *plane.model, "2D_distorted_mesh-diagonal_pulse", 0 );
      transport.AdvectVariable( distance / tracer_velocity );
      output( *plane.model, "2D_distorted_mesh-diagonal_pulse", 1 );
      const Statistics result( plane.Evaluate( pulse2D( 0.35 + shift, 0.35 + shift, 0.07 ) ) );
      note( "2D distorted mesh, diagonal flow, L1 error", result.l1 );
      note( "2D distorted mesh, diagonal flow, peak", result.maximum );
      _test( result.minimum >= -round_off && result.maximum <= 1. + round_off );
      _test( result.l1 < 0.004 );
      _test( result.maximum > 0.75 );
      _equal( transport.TracerContent(), initial_content, 1.0e-5 * initial_content );
      _equal( balanceDefect( transport, initial_content ), 0., 1.0e-9 * initial_content );
    }

    // 2. rotation: uniform value preserved, bounds
    {
      const auto rotation = []( double x, double y ) { return make_pair( -porosity * ( y - 0.5 ), porosity * ( x - 0.5 ) ); };
      PlaneModel plane( n, skewed );
      plane.SetVelocity( rotation );
      plane.Assign( []( double, double ) { return 0.6; } );
      Transport2D transport( *plane.model, "Model" );
      transport.AdvectVariable( 0.5 );
      const Statistics uniform_result( plane.Evaluate( []( double, double ) { return 0.6; } ) );
      _equal( uniform_result.minimum, 0.6, round_off );
      _equal( uniform_result.maximum, 0.6, round_off );

      plane.Assign( pulse2D( 0.5, 0.72, 0.07 ) );
      const double initial_content{ transport.TracerContent() };
      transport.ResetCumulativeTracerFlows();
      output( *plane.model, "2D_distorted_mesh-rotation", 0 );
      transport.AdvectVariable( 0.5 * pi );
      output( *plane.model, "2D_distorted_mesh-rotation", 1 );
      const Statistics result( plane.Evaluate( pulse2D( 0.28, 0.5, 0.07 ) ) );
      note( "2D distorted mesh, quarter revolution, L1 error", result.l1 );
      note( "2D distorted mesh, quarter revolution, peak", result.maximum );
      _test( result.minimum >= -round_off && result.maximum <= 1. + round_off );
      _test( result.l1 < 0.004 );
      _equal( balanceDefect( transport, initial_content ), 0., 1.0e-9 * initial_content );
    }
 }



/**
    Injection at the centre of the square with radial flow, v = Q / ( 2 pi r ). The velocity that is sampled at the
    element centres is not exactly divergence-free with respect to the finite volumes, in particular near the
    injector, as is the case for the velocity that results from a finite-element pressure solution.

    - A uniform value remains uniform if the injected fluid has this value.
    - Injection of fluid with the value 1 into fluid with the value 0: the solution stays within [0,1], it has
      the symmetry of the square, the balance is closed, and the front is found where the injected volume puts it.
*/
void KurganovSinglePhase_Transport_Test::Test_2D_RadialInjection()
 {
    const size_t n{ 40 };
    const double Q{ 1. };
    const auto   radial = [Q]( double x, double y ) {
                     const double r2{ ( x - 0.5 )*( x - 0.5 ) + ( y - 0.5 )*( y - 0.5 ) };
                     return make_pair( Q * ( x - 0.5 ) / ( 2. * pi * r2 ), Q * ( y - 0.5 ) / ( 2. * pi * r2 ) ); };

    PlaneModel plane( n );
    plane.SetVelocity( radial );
    Node<2U>* const injector{ plane.NodeAt( 0.5, 0.5 ) };
    _test( injector != nullptr );
    createVariable( *plane.model, "injected concentration", "cinj", NODE );
    const Index injected_key( plane.model->Database().StorageKey("injected concentration") );
    plane.model->InputPropertyValue( "nodal fluid volume source", makeScalar(PLAIN,0.) );
    injector->Store( plane.model->Database().StorageKey("nodal fluid volume source"), makeScalar(PLAIN,Q) );

    // 1. uniform value
    {
      plane.Assign( []( double, double ) { return 0.6; } );
      Transport2D transport( *plane.model, "Model" );
      injector->Store( injected_key, makeScalar(PLAIN,0.6) );
      transport.SetFluidSourceVariable( "nodal fluid volume source" );
      transport.SetInjectedValueVariable( "injected concentration" );
      const double initial_content{ transport.TracerContent() };
      _test( transport.AdvectVariable( 0.05 ) > 0 );
      const Statistics result( plane.Evaluate( []( double, double ) { return 0.6; } ) );
      _equal( result.minimum, 0.6, round_off );
      _equal( result.maximum, 0.6, round_off );
      _equal( balanceDefect( transport, initial_content ), 0., round_off );
    }

    // 2. injection of a different fluid
    plane.Assign( []( double, double ) { return 0.; } );
    Transport2D transport( *plane.model, "Model" );
    injector->Store( injected_key, makeScalar(PLAIN,1.) );
    transport.SetFluidSourceVariable( "nodal fluid volume source" );
    transport.SetInjectedValueVariable( "injected concentration" );
    const double time_interval{ 0.08 };
    const double front_radius{ sqrt( Q * time_interval / ( pi * porosity ) ) }; // 0.32
    transport.SetVerbose( verbose );
    output( *plane.model, "2D_radial_injection", 0, { "concentration", "velocity" } );
    for ( int stage{1}; stage<=4; ++stage ) {
         transport.AdvectVariable( 0.25 * time_interval );
         output( *plane.model, "2D_radial_injection", stage, { "concentration", "velocity" } );
      }

    const auto   grid( plane.Grid() );
    const long   last{ static_cast<long>(n) };
    double asymmetry{0.}, minimum{1.}, maximum{0.}, misplaced{0.};
    for ( const auto& value : grid ) {
         const long i{ value.first.first }, j{ value.first.second };
         minimum   = min( minimum, value.second );
         maximum   = max( maximum, value.second );
         asymmetry = max( asymmetry, fabs( value.second - grid.at( make_pair( last-i, j ) ) ) );
         asymmetry = max( asymmetry, fabs( value.second - grid.at( make_pair( j, i ) ) ) );
         const double r{ hypot( static_cast<double>(i)/static_cast<double>(n) - 0.5, static_cast<double>(j)/static_cast<double>(n) - 0.5 ) };
         misplaced += fabs( value.second - ( r < front_radius ? 1. : 0. ) ) / static_cast<double>( (n+1)*(n+1) );
      }
    note( "2D radial injection, asymmetry", asymmetry );
    note( "2D radial injection, minimum", minimum );
    note( "2D radial injection, maximum - 1", maximum - 1. );
    note( "2D radial injection, mean deviation from the sharp front", misplaced );
    note( "2D radial injection, content / injected", transport.TracerContent() / ( Q * time_interval ) );
    note( "2D radial injection, value at the injector", injector->Read( plane.c_key ) );
    _test( minimum >= -round_off && maximum <= 1. + round_off );
    _test( asymmetry < 1.0e-9 );
    _test( misplaced < 0.05 );
    _equal( injector->Read( plane.c_key ), 1., 1.0e-6 );
    _equal( balanceDefect( transport, 0. ), 0., round_off );
    // what has been injected is in the model, except for the imbalance of the sampled velocity
    _equal( transport.TracerContent(), Q * time_interval, 0.01 * Q * time_interval );
 }


// ---------------------------------------------------------------------------------------------------------------------
// three space dimensions
// ---------------------------------------------------------------------------------------------------------------------

/// block of 3 x 3 x 3 hexahedra of unit size
void KurganovSinglePhase_Transport_Test::Test_3D_Hexahedra()
 {
    VSet<3U> vset;
    create_Hexahedra_VSet( vset, false );
    Model<3U> model( vset, "VariableSet_TracerTransfer-variables.txt" );
    Region<3U>& domain( model.Region("Model") );
    const Index c_key( model.Database().StorageKey("concentration") );
    model.InputPropertyValue( "porosity",  makeScalar(ANY,porosity) );
    model.InputPropertyValue( "thickness", makeScalar(ANY,1.) );
    model.InputPropertyValue( "velocity",  VectorVariable<3U>( ANY, ANY, ANY, darcy_velocity, 0., 0. ) );

    const auto assign = [&]( const function<double(double)>& c, bool fix_inlet ) {
        for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
             const double x{ (*nit)->Coordinate()[0] };
             (*nit)->Store( c_key, makeScalar( ( fix_inlet && x < 1.0e-9 ) ? DIRICH : ANY, c(x) ) );
          }
      };
    assign( []( double x ) { return x < 1.0e-9 ? 1. : 0.; }, true );

    Transport3D transport( model, "Model" );
    _test( transport.GetReconstruction() == Transport3D::Reconstruction::LIMITED_LEAST_SQUARES );

    // 1. capacities and flows
    double capacity{0.};
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
         double fraction{1.};
         for ( uint32_t d{0U}; d<3U; ++d )
           if ( (*nit)->Coordinate()[d] < 1.0e-9 || (*nit)->Coordinate()[d] > 3.-1.0e-9 ) fraction *= 0.5;
         _equal( transport.Capacity( (*nit)->Idx() ), porosity * fraction, round_off );
         capacity += transport.Capacity( (*nit)->Idx() );
      }
    _equal( capacity, porosity * 27., 100.*round_off );
    _equal( transport.IncomingVolumetricFlow(), darcy_velocity * 9., 100.*round_off );
    _equal( transport.OutgoingVolumetricFlow(), darcy_velocity * 9., 100.*round_off );
    _equal( transport.TimeIncrement(), transport.CFL() * porosity * 0.5 / darcy_velocity, round_off );

    // 2. front that moves in x: no variation in y and z, bounds, balance
    const double initial_content{ transport.TracerContent() };
    const double time_interval{ 1. / tracer_velocity };
    transport.SetVerbose( verbose );
    output( model, "3D_hexahedra-front", 0 );
    _test( transport.AdvectVariable( time_interval ) > 0 );
    output( model, "3D_hexahedra-front", 1 );
    map<long,pair<double,double> > planes; // x -> ( minimum, maximum )
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) {
         const long   i{ lround( (*nit)->Coordinate()[0] ) };
         const double c{ (*nit)->Read( c_key ) };
         if ( planes.count(i) == 0 ) planes[i] = make_pair( c, c );
         planes[i].first  = min( planes[i].first,  c );
         planes[i].second = max( planes[i].second, c );
         _test( c >= -round_off && c <= 1. + round_off );
      }
    _test( planes.size() == 4 );
    for ( const auto& p : planes ) _equal( p.second.first, p.second.second, round_off );
    _test( planes[1].first > planes[2].first && planes[2].first > planes[3].first );
    _equal( transport.CumulativeTracerInflow(), darcy_velocity * 9. * 1. * time_interval, 100.*round_off );
    _equal( balanceDefect( transport, initial_content ), 0., 100.*round_off );

    // 3. three pore volumes later: filled
    transport.AdvectVariable( 3. * 3. / tracer_velocity );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) _equal( (*nit)->Read( c_key ), 1., 1.0e-5 );

    // 4. flow oblique to the mesh: a uniform value is preserved, a step stays within its bounds
    model.InputPropertyValue( "velocity", VectorVariable<3U>( ANY, ANY, ANY, 0.3, 0.2, 0.1 ) );
    transport.UpdateVolumetricFlows();
    // in- and outflow are net values per finite volume: those along the edges of the block have both
    _equal( transport.IncomingVolumetricFlow(), transport.OutgoingVolumetricFlow(), 100.*round_off );
    _test( transport.IncomingVolumetricFlow() > 0. && transport.IncomingVolumetricFlow() < ( 0.3 + 0.2 + 0.1 ) * 9. );
    assign( []( double ) { return 0.6; }, false );
    transport.AdvectVariable( 1. );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) _equal( (*nit)->Read( c_key ), 0.6, round_off );

    assign( []( double x ) { return x < 1.5 ? 1. : 0.; }, false );
    const double content_before{ transport.TracerContent() };
    transport.ResetCumulativeTracerFlows();
    output( model, "3D_hexahedra-oblique_flow", 0 );
    transport.AdvectVariable( 1. );
    output( model, "3D_hexahedra-oblique_flow", 1 );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      _test( (*nit)->Read( c_key ) >= -round_off && (*nit)->Read( c_key ) <= 1. + round_off );
    _equal( balanceDefect( transport, content_before ), 0., 100.*round_off );

    // 5. no flow: source that is uniformly distributed over the elements (rate per unit volume)
    model.InputPropertyValue( "velocity", VectorVariable<3U>( ANY, ANY, ANY, 0., 0., 0. ) );
    assign( []( double ) { return 0.; }, false );
    createVariable( model, "tracer source", "qc", ELEMENT );
    model.InputPropertyValue( "tracer source", makeScalar(PLAIN,0.01) );
    transport.SetSourceVariable( "tracer source" );
    transport.ResetCumulativeTracerFlows();
    _test( transport.AdvectVariable( 5. ) == 1 );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      _equal( (*nit)->Read( c_key ), 0.01 * 5. / porosity, round_off );
    _equal( transport.TracerContent(), 0.01 * 27. * 5., 100.*round_off );
    _equal( transport.CumulativeSourceInput(), 0.01 * 27. * 5., 100.*round_off );
 }



/// cube of 6 tetrahedra: the facets of the finite volumes are oblique to any flow direction
void KurganovSinglePhase_Transport_Test::Test_3D_Tetrahedra()
 {
    VSet<3U> vset;
    create_Tetra_VSet( vset );
    Model<3U> model( vset, "VariableSet_TracerTransfer-variables.txt" );
    Region<3U>& domain( model.Region("Model") );
    const Index c_key( model.Database().StorageKey("concentration") );
    model.InputPropertyValue( "porosity",  makeScalar(ANY,porosity) );
    model.InputPropertyValue( "thickness", makeScalar(ANY,1.) );
    model.InputPropertyValue( "velocity",  VectorVariable<3U>( ANY, ANY, ANY, 0.3, 0.2, 0.1 ) );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) (*nit)->Store( c_key, makeScalar(ANY,0.6) );

    Transport3D transport( model, "Model" );
    double capacity{0.};
    for ( size_t j{0}; j<domain.Nodes(); ++j ) capacity += transport.Capacity(j);
    _equal( capacity, porosity * 8., 100.*round_off );                           // cube with the side length 2
    // net values per finite volume; all eight are at corners, with in- and outflow
    _equal( transport.IncomingVolumetricFlow(), transport.OutgoingVolumetricFlow(), 100.*round_off );
    _test( transport.IncomingVolumetricFlow() > 0. && transport.IncomingVolumetricFlow() < ( 0.3 + 0.2 + 0.1 ) * 4. );

    // uniform value
    _test( transport.AdvectVariable( 1. ) > 0 );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit ) _equal( (*nit)->Read( c_key ), 0.6, round_off );

    // step: bounds and balance
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      (*nit)->Store( c_key, makeScalar( ANY, (*nit)->Coordinate()[0] < 0. ? 1. : 0. ) );
    const double initial_content{ transport.TracerContent() };
    transport.ResetCumulativeTracerFlows();
    transport.AdvectVariable( 1. );
    for ( auto nit=domain.NodesBegin(); nit!=domain.NodesEnd(); ++nit )
      _test( (*nit)->Read( c_key ) >= -round_off && (*nit)->Read( c_key ) <= 1. + round_off );
    _equal( balanceDefect( transport, initial_content ), 0., 100.*round_off );
 }


} // end csmp
