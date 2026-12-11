// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "KurganovSinglePhase_Transport.h"

#include "Region.h"
#include "Model.h"
#include "Element.h"
#include "Node.h"
#include "Exception.h"
#include "finiteVolumeAuxiliaryFunctions.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

using namespace std;

namespace csmp {

namespace {
    const size_t no_neighbour{ numeric_limits<size_t>::max() };

    /// inverse of the symmetric dim x dim matrix a (row-major); @return false if a is (nearly) singular
    template<uint32_t dim>
    bool invert( const double* a, double* inverse )
     {
        if constexpr ( dim == 1U ) {
             if ( a[0] <= 0. ) return false;
             inverse[0] = 1. / a[0];
             return true;
          }
        else if constexpr ( dim == 2U ) {
             const double det{ a[0]*a[3] - a[1]*a[2] };
             if ( det <= 1.0e-12 * a[0]*a[3] || a[0] <= 0. || a[3] <= 0. ) return false;
             inverse[0] =  a[3]/det;  inverse[1] = -a[1]/det;
             inverse[2] = -a[2]/det;  inverse[3] =  a[0]/det;
             return true;
          }
        else {
             const double c0{ a[4]*a[8] - a[5]*a[7] }, c1{ a[5]*a[6] - a[3]*a[8] }, c2{ a[3]*a[7] - a[4]*a[6] };
             const double det{ a[0]*c0 + a[1]*c1 + a[2]*c2 };
             if ( det <= 1.0e-12 * a[0]*a[4]*a[8] || a[0] <= 0. || a[4] <= 0. || a[8] <= 0. ) return false;
             inverse[0] = c0/det;  inverse[1] = ( a[2]*a[7] - a[1]*a[8] )/det;  inverse[2] = ( a[1]*a[5] - a[2]*a[4] )/det;
             inverse[3] = c1/det;  inverse[4] = ( a[0]*a[8] - a[2]*a[6] )/det;  inverse[5] = ( a[2]*a[3] - a[0]*a[5] )/det;
             inverse[6] = c2/det;  inverse[7] = ( a[1]*a[6] - a[0]*a[7] )/det;  inverse[8] = ( a[0]*a[4] - a[1]*a[3] )/det;
             return true;
          }
     }
}


/**
    Initialises the finite-volume properties of the target region ('FV pore volume', 'facet normal', 'facet area', ...)
    with the same function that ExplicitTransport uses, collects the facets, and computes the volumetric flows across
    them from the current 'velocity'.
*/
template<uint32_t dim>
KurganovSinglePhase_Transport<dim>::KurganovSinglePhase_Transport( Model<dim>& m, const std::string& target_region )
  : VariableSet_TracerTransfer(m.Database()),
    Notation(*this),
    model_(m),
    subdomain_(m.Region(target_region)),
    transported_key_(key_C0)
 {
    if ( subdomain_.Nodes() != m.Mesh().Nodes() )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::KurganovSinglePhase_Transport",
                             "the target region must comprise the complete model (halo stencils are not implemented)" );

    const csmp::Index porosity_key( key_PHI );
    storage_coefficient_ = [porosity_key]( const Element<dim>& element ) { return element.Read( porosity_key ); };
    flux_coefficient_    = []( const Element<dim>& ) { return 1.; };

    const bool initialize_flux( false ); // the facet flows are computed below from 'velocity', not from 'total velocity'
    initializeFiniteVolumeProperties( m, subdomain_, initialize_flux );

    InitializeGeometry();
    UpdateVolumetricFlows();
 }


template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetReconstruction( Reconstruction reconstruction, double theta )
 {
    if ( theta < 1. || theta > 2. )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::SetReconstruction",
                             "theta must lie in the range from 1 to 2" );
    if ( dim != 1U && ( reconstruction == Reconstruction::MINMOD || reconstruction == Reconstruction::PIECEWISE_QUADRATIC ) )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::SetReconstruction",
                             "MINMOD and PIECEWISE_QUADRATIC are restricted to one space dimension; use LIMITED_LEAST_SQUARES" );
    reconstruction_ = reconstruction;
    theta_          = theta;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetExtremaLimiter( double alpha )
 {
    if ( alpha != 0. && alpha < 1. )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::SetExtremaLimiter",
                             "alpha must be >= 1, or 0 to switch the limiter off" );
    extrema_alpha_ = alpha;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetTimeIntegration( TimeIntegration time_integration )
 {
    time_integration_ = time_integration;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetCFL( double cfl )
 {
    if ( cfl <= 0. || cfl > 1. )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::SetCFL", "the CFL number must be > 0 and <= 1" );
    cfl_ = cfl;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetVerbose( bool verbose )
 {
    verbose_ = verbose;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetTransportedVariable( const std::string& variable_name )
 {
    transported_key_ = model_.Database().StorageKey( variable_name.c_str() );
 }

/**
    The capacities of the finite volumes, the storage terms of the facets and the flows weighted with the flux
    coefficient are recomputed.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetCoefficients( const ElementCoefficient& storage, const ElementCoefficient& flux )
 {
    if ( !storage || !flux )
      throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::SetCoefficients", "empty coefficient function" );
    storage_coefficient_ = storage;
    flux_coefficient_    = flux;
    InitializeGeometry();
    UpdateVolumetricFlows();
    UpdateSources();
    UpdateSources();
 }


template<uint32_t dim>
typename KurganovSinglePhase_Transport<dim>::SourceVariable
KurganovSinglePhase_Transport<dim>::MakeSourceVariable( const std::string& variable_name, const char* caller ) const
 {
    SourceVariable variable;
    if ( variable_name.empty() ) return variable;
    const PLACEMENT placement{ model_.Database().Placement( variable_name.c_str() ) };
    if ( model_.Database().Type( variable_name.c_str() ) != SCALAR || ( placement != NODE && placement != ELEMENT ) )
      throw csmp::Exception( ERROR, caller, "the variable must be a SCALAR placed on NODE or ELEMENT" );
    variable.active   = true;
    variable.at_nodes = ( placement == NODE );
    variable.key      = model_.Database().StorageKey( variable_name.c_str() );
    return variable;
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetFluidSourceVariable( const std::string& variable_name )
 {
    fluid_source_variable_ = MakeSourceVariable( variable_name, "KurganovSinglePhase_Transport::SetFluidSourceVariable" );
    UpdateSources();
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetInjectedValueVariable( const std::string& variable_name )
 {
    injected_value_variable_ = MakeSourceVariable( variable_name, "KurganovSinglePhase_Transport::SetInjectedValueVariable" );
    UpdateSources();
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::SetSourceVariable( const std::string& variable_name )
 {
    source_variable_ = MakeSourceVariable( variable_name, "KurganovSinglePhase_Transport::SetSourceVariable" );
    UpdateSources();
 }


/**
    Converts the source variables into rates per finite volume:

    - injection_rate_[j]   = sum of g Q over the injected fluid, Q > 0 only,
    - injection_supply_[j] = sum of g Q c_injected,
    - source_[j]           = rate of supply of the transported quantity.

    An element contributes to the finite volume of each of its nodes in proportion to the sector volume, with its
    own flux coefficient g and, if the injected value is an element variable, its own injected value. For nodal
    fluid sources g is the sector-volume weighted mean over the finite volume.

    Fluid sources are only considered if there is a variable with the value of the injected fluid, because
    injected fluid with the value of the finite volume and withdrawn fluid do not change that value.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::UpdateSources()
 {
    fill( injection_rate_.begin(), injection_rate_.end(), 0. );
    fill( injection_supply_.begin(), injection_supply_.end(), 0. );
    fill( source_.begin(), source_.end(), 0. );
    has_sources_ = false;

    const bool injection{ fluid_source_variable_.active && injected_value_variable_.active };
    const bool element_pass{ ( injection && !fluid_source_variable_.at_nodes )
                             || ( source_variable_.active && !source_variable_.at_nodes ) };
    if ( element_pass ) {
         const auto elements_end(subdomain_.CellsEnd());
         for ( auto eit=subdomain_.CellsBegin(); eit!=elements_end; ++eit ) {
              const Element<dim>* const eptr{ (*eit) };
              const double fluid_source{ ( injection && !fluid_source_variable_.at_nodes ) ? eptr->Read( fluid_source_variable_.key ) : 0. };
              const double source{ ( source_variable_.active && !source_variable_.at_nodes ) ? eptr->Read( source_variable_.key ) : 0. };
              if ( fluid_source <= 0. && source == 0. ) continue;
              const double porosity{ eptr->Read( key_PHI ) };
              const double coefficient{ flux_coefficient_( *eptr ) };
              const auto   element_nodes(eptr->Nodes());
              for ( auto i{0U}; i<element_nodes; ++i ) {
                   const Node<dim>* const node{ eptr->N(i) };
                   const size_t j{ node->Idx() };
                   const double sector_volume{ eptr->Read( i, 0U, key_SPV ) / porosity };
                   source_[j] += source * sector_volume;
                   if ( fluid_source > 0. ) {
                        const double rate{ coefficient * fluid_source * sector_volume };
                        const double value{ injected_value_variable_.at_nodes ? node->Read( injected_value_variable_.key )
                                                                              : eptr->Read( injected_value_variable_.key ) };
                        injection_rate_[j]   += rate;
                        injection_supply_[j] += rate * value;
                     }
                }
           }
      }

    const bool node_pass{ ( injection && fluid_source_variable_.at_nodes )
                          || ( source_variable_.active && source_variable_.at_nodes ) };
    if ( node_pass ) {
         if ( injection && fluid_source_variable_.at_nodes && !injected_value_variable_.at_nodes )
           throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::UpdateSources",
                                  "nodal fluid sources require the injected value at the nodes as well" );
         auto nit = subdomain_.NodesBegin();
         for ( size_t j{0}; j<source_.size(); ++j, ++nit ) {
              if ( source_variable_.active && source_variable_.at_nodes ) source_[j] += (*nit)->Read( source_variable_.key );
              if ( injection && fluid_source_variable_.at_nodes ) {
                   const double fluid_source{ (*nit)->Read( fluid_source_variable_.key ) };
                   if ( fluid_source > 0. ) {
                        const double rate{ node_flux_coefficient_[j] * fluid_source };
                        injection_rate_[j]   += rate;
                        injection_supply_[j] += rate * (*nit)->Read( injected_value_variable_.key );
                     }
                }
           }
      }

    for ( size_t j{0}; j<source_.size() && !has_sources_; ++j )
      has_sources_ = ( source_[j] != 0. || injection_rate_[j] != 0. );
 } // end UpdateSources


/**
    Multivariable minmod function, KNP (2.8): the argument with the smallest magnitude if all arguments have
    the same sign, zero otherwise.
*/
template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::Minmod( double a, double b, double c )
 {
    if ( a > 0. && b > 0. && c > 0. ) return min( a, min( b, c ) );
    if ( a < 0. && b < 0. && c < 0. ) return max( a, max( b, c ) );
    return 0.;
 }


/**
    Collects what does not change during the transport:
    - capacity, centroid, position and boundary flag of each finite volume,
    - for each facet of each element: the two finite volumes that it separates, the position of its integration
      point, its storage term w = s * thickness * facet area, and the flux coefficient g,
    - the neighbours of each node, found via the node-to-node connectivity, and the inverse of the matrix of the
      least-squares problem for the gradient,
    - in 1D: the neighbours with the smaller and with the larger coordinate.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::InitializeGeometry()
 {
    subdomain_.UpdateMemberIndexes(); // Node::Idx() now is the position in the region's node container
    const size_t nodes{ subdomain_.Nodes() };

    capacity_.assign( nodes, 0. );
    flow_balance_.assign( nodes, 0. );
    flux_balance_.assign( nodes, 0. );
    outflow_.assign( nodes, 0. );
    at_boundary_.assign( nodes, false );
    fixed_.assign( nodes, false );
    position_.assign( nodes*dim, 0. );
    centroid_.assign( nodes*dim, 0. );
    lower_.assign( nodes, no_neighbour );
    upper_.assign( nodes, no_neighbour );
    c_.assign( nodes, 0. );
    c1_.assign( nodes, 0. );
    c2_.assign( nodes, 0. );
    rate_.assign( nodes, 0. );
    node_flux_coefficient_.assign( nodes, 0. );
    injection_rate_.assign( nodes, 0. );
    injection_supply_.assign( nodes, 0. );
    source_.assign( nodes, 0. );
    slope_.assign( nodes*dim, 0. );
    offset_.assign( nodes, 0. );
    curvature_.assign( nodes, 0. );
    linear_slope_.assign( nodes, 0. );
    central_slope_.assign( nodes, 0. );
    second_difference_.assign( nodes, 0. );

    // 1. nodes and their neighbours
    neighbour_begin_.assign( nodes+1, 0 );
    neighbours_.clear();
    const auto nodes_end(subdomain_.NodesEnd());
    for ( auto nit=subdomain_.NodesBegin(); nit!=nodes_end; ++nit ) {
         const size_t     j{ (*nit)->Idx() };
         const Point<dim> xyz( (*nit)->Coordinate() );
         for ( uint32_t d{0U}; d<dim; ++d ) position_[ j*dim + d ] = xyz[d];
         at_boundary_[j] = ( (*nit)->AtBoundary() != NOT );
      }
    {
      size_t j{0};
      for ( auto nit=subdomain_.NodesBegin(); nit!=nodes_end; ++nit, ++j ) { // region order = index order
           neighbour_begin_[j] = neighbours_.size();
           const auto n_neighbours( (*nit)->Neighbors() );
           for ( uint32_t i{0U}; i<n_neighbours; ++i ) neighbours_.push_back( (*nit)->Neighbor(i)->Idx() );
        }
      neighbour_begin_[nodes] = neighbours_.size();
    }
    if constexpr ( dim == 1U ) {
         for ( size_t j{0}; j<nodes; ++j ) {
              if ( neighbour_begin_[j+1] - neighbour_begin_[j] > 2 )
                throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::InitializeGeometry",
                                       "node with more than two neighbours; branching line models are not supported" );
              for ( size_t i{ neighbour_begin_[j] }; i<neighbour_begin_[j+1]; ++i ) {
                   const size_t k{ neighbours_[i] };
                   if ( position_[k] < position_[j] ) lower_[j] = k;
                   else                               upper_[j] = k;
                }
           }
      }

    // 2. capacities and centroids from the sectors of the elements; facets
    facets_.clear();
    vector<double> N; // interpolation function values at the facet integration point
    vector<double> sector_volume_sum( nodes, 0. );
    vector<vector<size_t> > facets_of_node( nodes );
    const auto elements_end(subdomain_.CellsEnd());
    for ( auto eit=subdomain_.CellsBegin(); eit!=elements_end; ++eit ) {
         Element<dim>* const eptr{ (*eit) };
         const double  thickness{ eptr->Read( key_THI ) };
         const double  porosity{ eptr->Read( key_PHI ) };
         const double  storage{ storage_coefficient_( *eptr ) };
         const double  coefficient{ flux_coefficient_( *eptr ) };
         const auto    element_nodes(eptr->Nodes());
         if ( porosity <= 0. || storage <= 0. )
           throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::InitializeGeometry",
                                  "'porosity' and the storage coefficient must be positive in all elements" );

         // sectors: the part of the element that belongs to the finite volume of its node i
         for ( auto i{0U}; i<element_nodes; ++i ) {
              const size_t j{ eptr->N(i)->Idx() };
              const double sector_volume{ eptr->Read( i, 0U, key_SPV ) / porosity }; // includes the thickness
              capacity_[j]         += storage * sector_volume;
              sector_volume_sum[j] += sector_volume;
              node_flux_coefficient_[j] += coefficient * sector_volume;
              eptr->N_AtSectorIntegrationPoint( i, 0U ); // interpolation functions at the centre of the sector
              const auto& N_sector( eptr->FE()->NRST );
              for ( auto k{0U}; k<element_nodes; ++k ) {
                   const Point<dim> node_xyz( eptr->N(k)->Coordinate() );
                   for ( uint32_t d{0U}; d<dim; ++d ) centroid_[ j*dim + d ] += sector_volume * N_sector[k] * node_xyz[d];
                }
           }

         const auto element_facets(eptr->FV()->Facets());
         for ( auto f{0U}; f<element_facets; ++f ) {
              Facet facet;
              facet.element     = eptr;
              facet.local_facet = f;
              facet.inside      = eptr->N( eptr->FV()->InsideNode(f) )->Idx();
              facet.outside     = eptr->N( eptr->FV()->OutsideNode(f) )->Idx();
              facet.storage     = storage * thickness * eptr->Read( f, 0U, key_fA );
              facet.coefficient = coefficient;
              N.assign( element_nodes, 0. );
              eptr->N_AtFacetIntegrationPoint( f, 0U, N );
              for ( auto i{0U}; i<element_nodes; ++i ) {
                   const Point<dim> node_xyz( eptr->N(i)->Coordinate() );
                   for ( uint32_t d{0U}; d<dim; ++d ) facet.position[d] += N[i] * node_xyz[d];
                }
              facets_of_node[ facet.inside ].push_back( facets_.size() );
              facets_of_node[ facet.outside ].push_back( facets_.size() );
              facets_.push_back( facet );
           }
      }
    facet_begin_.assign( nodes+1, 0 );
    facets_of_node_.clear();
    for ( size_t j{0}; j<nodes; ++j ) {
         if ( capacity_[j] <= 0. || sector_volume_sum[j] <= 0. )
           throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::InitializeGeometry",
                                  "finite volume without capacity; have 'porosity' and 'thickness' been set?" );
         for ( uint32_t d{0U}; d<dim; ++d ) centroid_[ j*dim + d ] /= sector_volume_sum[j];
         node_flux_coefficient_[j] /= sector_volume_sum[j];
         facet_begin_[j] = facets_of_node_.size();
         facets_of_node_.insert( facets_of_node_.end(), facets_of_node[j].begin(), facets_of_node[j].end() );
      }
    facet_begin_[nodes] = facets_of_node_.size();

    // 3. least-squares problem for the gradient in finite volume j:
    //    minimise the sum over the neighbours k of ( c_k - c_j - grad . ( G_k - G_j ) )^2
    least_squares_inverse_.assign( nodes*dim*dim, 0. );
    for ( size_t j{0}; j<nodes; ++j ) {
         double a[dim*dim] = {};
         for ( size_t i{ neighbour_begin_[j] }; i<neighbour_begin_[j+1]; ++i ) {
              const size_t k{ neighbours_[i] };
              for ( uint32_t r{0U}; r<dim; ++r )
                for ( uint32_t s{0U}; s<dim; ++s )
                  a[ r*dim + s ] += ( centroid_[ k*dim + r ] - centroid_[ j*dim + r ] ) * ( centroid_[ k*dim + s ] - centroid_[ j*dim + s ] );
           }
         double inverse[dim*dim] = {};
         if ( invert<dim>( a, inverse ) )
           for ( uint32_t i{0U}; i<dim*dim; ++i ) least_squares_inverse_[ j*dim*dim + i ] = inverse[i];
      }
 } // end InitializeGeometry



/**
    Volumetric flow across each facet, q = thickness * facet area * ( velocity . facet normal ), positive from the
    inside to the outside finite volume; computed as in FluxEvaluator::Advective_O1_FluxesAndBalances() and also stored
    in 'facet flux'. The balance of the facet flows of each finite volume is stored in 'flux balance'.

    For a divergence-free velocity field the balance is zero in the interior. In a finite volume that is truncated
    by the model boundary, minus the balance is the flow that leaves across the boundary. Elsewhere, a negative
    balance means that fluid is stored in the finite volume or withdrawn from it.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::UpdateVolumetricFlows()
 {
    fill( flow_balance_.begin(), flow_balance_.end(), 0. );
    fill( flux_balance_.begin(), flux_balance_.end(), 0. );
    fill( outflow_.begin(), outflow_.end(), 0. );

    VectorVariable<dim>  velocity, normal;
    for ( auto& facet : facets_ ) {
         Element<dim>* const eptr{ facet.element };
         eptr->Read( key_V, velocity );
         eptr->Read( facet.local_facet, 0U, key_fn, normal );
         double flow{ 0. };
         for ( uint32_t d{0U}; d<dim; ++d ) flow += normal[d] * velocity[d];
         flow *= eptr->Read( key_THI ) * eptr->Read( facet.local_facet, 0U, key_fA );
         facet.flow = flow;
         eptr->Store( facet.local_facet, 0U, key_ff, makeScalar( eptr->Status( facet.local_facet, 0U, key_ff ), flow ) );

         flow_balance_[ facet.inside ]  += flow;
         flow_balance_[ facet.outside ] -= flow;
         const double flux{ facet.coefficient * flow };
         flux_balance_[ facet.inside ]  += flux;
         flux_balance_[ facet.outside ] -= flux;
         if ( flux > 0. ) outflow_[ facet.inside ]  += flux;
         else             outflow_[ facet.outside ] -= flux;
      }

    const auto nodes_end(subdomain_.NodesEnd());
    for ( auto nit=subdomain_.NodesBegin(); nit!=nodes_end; ++nit ) {
         const size_t j{ (*nit)->Idx() };
         (*nit)->Store( key_FB, makeScalar( (*nit)->Status(key_FB), flow_balance_[j] ) );
         // net inflow through the facets leaves across the model boundary, or into storage, or is withdrawn
         if ( flux_balance_[j] < 0. ) outflow_[j] -= flux_balance_[j];
      }
 } // end UpdateVolumetricFlows



/**
    CFL number times the shortest time in which the outflow from a finite volume equals its capacity. The fluid
    that an injected fluid displaces, g Q, counts as outflow. Finite volumes with a fixed value are not considered.

    @return numeric_limits<double>::max() if there is neither flow nor injection
*/
template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::TimeIncrement() const
 {
    double delta_t{ numeric_limits<double>::max() };
    auto nit = subdomain_.NodesBegin();
    for ( size_t j{0}; j<capacity_.size(); ++j, ++nit ) {
         if ( (*nit)->Status( transported_key_ ) == DIRICH ) continue;
         const double outflow{ outflow_[j] + injection_rate_[j] };
         if ( outflow > 0. ) delta_t = min( delta_t, capacity_[j] / outflow );
      }
    if ( delta_t == numeric_limits<double>::max() ) return delta_t;
    return cfl_ * delta_t;
 }



/**
    Coefficients of the reconstruction c_j + offset_j + slope_j . dx + curvature_j dx^2 in each finite volume j.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::Reconstruct( const std::vector<double>& c )
 {
    fill( slope_.begin(), slope_.end(), 0. );
    fill( offset_.begin(), offset_.end(), 0. );
    fill( curvature_.begin(), curvature_.end(), 0. );
    switch ( reconstruction_ ) {
      case Reconstruction::PIECEWISE_CONSTANT    : break;
      case Reconstruction::LIMITED_LEAST_SQUARES : ReconstructLeastSquares( c );  break;
      case Reconstruction::MINMOD                :
      case Reconstruction::PIECEWISE_QUADRATIC   : ReconstructAlongLine( c );     break;
    }
 }



/**
    1D reconstructions about the node, from the values c of the finite volume and of its two neighbours j-1 and j+1.

    MINMOD, KNP (3.16):

        slope_j = minmod( theta (c_j - c_j-1)/(x_j - x_j-1),  (c_j+1 - c_j-1)/(x_j+1 - x_j-1),  theta (c_j+1 - c_j)/(x_j+1 - x_j) )

    PIECEWISE_QUADRATIC, KP (3.4): with the minmod slope s_j from above, the central difference D0 c_j, the second
    difference D+D- c_j, the width h of the finite volume and the weight w_j from KP (3.3),

        offset_j = - w_j h^2/24 D+D- c_j,    slope_j = w_j D0 c_j + ( 1 - w_j ) s_j,    curvature_j = w_j/2 D+D- c_j

    All coefficients are zero in finite volumes with fewer than two neighbours (model boundary).
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::ReconstructAlongLine( const std::vector<double>& c )
 {
    if constexpr ( dim == 1U ) {
         const size_t nodes{ c.size() };

         // 1. limited slopes; for the parabolas also central and second differences
         for ( size_t j{0}; j<nodes; ++j ) {
              const size_t l{ lower_[j] }, u{ upper_[j] };
              linear_slope_[j] = central_slope_[j] = second_difference_[j] = 0.;
              if ( l == no_neighbour || u == no_neighbour ) continue;
              const double backward{ ( c[j] - c[l] ) / ( position_[j] - position_[l] ) };
              const double forward{  ( c[u] - c[j] ) / ( position_[u] - position_[j] ) };
              const double central{  ( c[u] - c[l] ) / ( position_[u] - position_[l] ) };
              linear_slope_[j]      = Minmod( theta_ * backward, central, theta_ * forward );
              central_slope_[j]     = central;
              second_difference_[j] = ( forward - backward ) / ( 0.5 * ( position_[u] - position_[l] ) );
           }

         if ( reconstruction_ == Reconstruction::MINMOD ) {
              slope_ = linear_slope_;
              return;
           }

         // 2. PIECEWISE_QUADRATIC: weights of the parabolas, KP (3.3)
         // linear interpolant and basic parabola of finite volume k, evaluated at the distance dx from its node;
         // where there is no parabola (model boundary) the two coincide
         const auto L = [&]( size_t k, double dx ) { return c[k] + linear_slope_[k] * dx; };
         const auto q = [&]( size_t k, double dx ) {
              if ( lower_[k] == no_neighbour || upper_[k] == no_neighbour ) return c[k];
              const double h{ 0.5 * ( position_[ upper_[k] ] - position_[ lower_[k] ] ) };
              return c[k] - h*h/24. * second_difference_[k] + central_slope_[k] * dx + 0.5 * second_difference_[k] * dx*dx;
           };
         // a parabola that does not exceed the bound needs no limiting
         const auto ratio = []( double bound_minus_L, double q_minus_L, bool upper_bound ) {
              if ( upper_bound ? q_minus_L <= bound_minus_L : q_minus_L >= bound_minus_L ) return 1.;
              return max( 0., min( 1., bound_minus_L / q_minus_L ) );
           };

         for ( size_t j{0}; j<nodes; ++j ) {
              const size_t l{ lower_[j] }, u{ upper_[j] };
              if ( l == no_neighbour || u == no_neighbour ) continue;
              const double h{   0.5 * ( position_[u] - position_[l] ) }; // width of the finite volume
              const double dxu{ 0.5 * ( position_[u] - position_[j] ) }; // to the facet shared with the upper neighbour
              const double dxl{ 0.5 * ( position_[l] - position_[j] ) }; // to the facet shared with the lower neighbour (negative)

              const double q_u{ q( j, dxu ) }, q_l{ q( j, dxl ) };
              double weight{ 1. };
              const bool increasing{ c[l] < c[j] && c[j] < c[u] };
              const bool decreasing{ c[l] > c[j] && c[j] > c[u] };
              if ( increasing || decreasing ) {
                   const double L_u{ L( j, dxu ) }, L_l{ L( j, dxl ) };
                   // values at the two facets as seen from the neighbouring finite volumes
                   const double L_from_upper{ L( u, -dxu ) }, q_from_upper{ q( u, -dxu ) };
                   const double L_from_lower{ L( l, -dxl ) }, q_from_lower{ q( l, -dxl ) };
                   const double M_j{ max( q_u, q_l ) }, m_j{ min( q_u, q_l ) };
                   const double M_upper{ max( 0.5 * ( L_u + L_from_upper ), q_from_upper ) };
                   const double m_upper{ min( 0.5 * ( L_u + L_from_upper ), q_from_upper ) };
                   const double M_lower{ max( 0.5 * ( L_l + L_from_lower ), q_from_lower ) };
                   const double m_lower{ min( 0.5 * ( L_l + L_from_lower ), q_from_lower ) };
                   if ( increasing )
                     weight = min( ratio( M_upper - L_u, M_j - L_u, true ), ratio( m_lower - L_l, m_j - L_l, false ) );
                   else
                     weight = min( ratio( M_lower - L_l, M_j - L_l, true ), ratio( m_upper - L_u, m_j - L_u, false ) );
                }
              else if ( extrema_alpha_ > 0. &&
                        ( ( c[j] > c[l] && c[j] > c[u] ) || ( c[j] < c[l] && c[j] < c[u] ) ) ) {
                   // local extremum: optional limiter KP (4.4)
                   const double scale{ pow( h, extrema_alpha_ ) };
                   weight = max( 0., min( 1. - pow( fabs( q_u - c[j] ), extrema_alpha_ + 3. ) / scale,
                                          1. - pow( fabs( q_l - c[j] ), extrema_alpha_ + 3. ) / scale ) );
                }

              offset_[j]    = -weight * h*h/24. * second_difference_[j];
              slope_[j]     = weight * central_slope_[j] + ( 1. - weight ) * linear_slope_[j];
              curvature_[j] = 0.5 * weight * second_difference_[j];
           }
      }
    else {
         throw csmp::Exception( ERROR, "KurganovSinglePhase_Transport::ReconstructAlongLine",
                                "this reconstruction is only implemented in one space dimension" );
      }
 } // end ReconstructAlongLine



/**
    LIMITED_LEAST_SQUARES: piecewise linear reconstruction c_j + grad_j . ( x - G_j ) about the centroid G_j.

    1. grad_j is the least-squares solution of  c_k - c_j = grad_j . ( G_k - G_j )  for all node neighbours k.
    2. Limiter: grad_j is multiplied by the largest factor in [0,1] for which, at the integration points of all
       facets of the finite volume, the magnitude of the reconstructed increment does not exceed

           min( c_max - c_j,  c_j - c_min ),     c_min, c_max: extrema of c_j and the c_k.

       This is the limiter of Barth & Jespersen (1989), applied also to the mirror image of each facet point. The
       one-sided original keeps the facet values within [ c_min, c_max ], but this does not bound the updated
       value: where c_j is close to c_min and the outflow facet values are close to c_max, more leaves the finite
       volume than it holds. With the symmetric bound, a forward Euler step yields
       c_j - nu ( c_j - c_min ) <= c_j(new) <= c_j + nu ( c_max - c_j ), nu = dt * outflow / capacity <= 1, so that
       the values stay within the local bounds. In 1D on a uniform mesh, the bound is the one of the minmod
       limiter with theta = 2. The reconstruction is constant at local extrema.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::ReconstructLeastSquares( const std::vector<double>& c )
 {
    const size_t nodes{ c.size() };
    for ( size_t j{0}; j<nodes; ++j ) {
         // 1. gradient
         double rhs[dim] = {}, c_min{ c[j] }, c_max{ c[j] };
         for ( size_t i{ neighbour_begin_[j] }; i<neighbour_begin_[j+1]; ++i ) {
              const size_t k{ neighbours_[i] };
              const double difference{ c[k] - c[j] };
              for ( uint32_t d{0U}; d<dim; ++d ) rhs[d] += ( centroid_[ k*dim + d ] - centroid_[ j*dim + d ] ) * difference;
              c_min = min( c_min, c[k] );
              c_max = max( c_max, c[k] );
           }
         if ( c_min == c_max ) continue; // uniform
         double gradient[dim] = {};
         const double* const inverse{ &least_squares_inverse_[ j*dim*dim ] };
         for ( uint32_t r{0U}; r<dim; ++r )
           for ( uint32_t s{0U}; s<dim; ++s ) gradient[r] += inverse[ r*dim + s ] * rhs[s];

         // 2. limiter
         const double bound{ min( c_max - c[j], c[j] - c_min ) };
         if ( bound <= 0. ) continue; // local extremum
         double factor{ 1. };
         for ( size_t i{ facet_begin_[j] }; i<facet_begin_[j+1]; ++i ) {
              const Facet& facet{ facets_[ facets_of_node_[i] ] };
              double increment{ 0. };
              for ( uint32_t d{0U}; d<dim; ++d ) increment += gradient[d] * ( facet.position[d] - centroid_[ j*dim + d ] );
              if ( abs( increment ) > bound ) factor = min( factor, bound / abs( increment ) );
           }
         for ( uint32_t d{0U}; d<dim; ++d ) slope_[ j*dim + d ] = factor * gradient[d];
      }
 } // end ReconstructLeastSquares



/**
    Value of the reconstruction in finite volume j at the given position. The reference point of the reconstruction
    is the centroid of the finite volume for LIMITED_LEAST_SQUARES, and the node otherwise.
*/
template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::ReconstructedValue( size_t j, const double* position,
                                                               const std::vector<double>& c ) const
 {
    const double* const reference{ reconstruction_ == Reconstruction::LIMITED_LEAST_SQUARES ? &centroid_[ j*dim ]
                                                                                           : &position_[ j*dim ] };
    double value{ c[j] + offset_[j] }, distance_squared{ 0. };
    for ( uint32_t d{0U}; d<dim; ++d ) {
         const double dx{ position[d] - reference[d] };
         value            += slope_[ j*dim + d ] * dx;
         distance_squared += dx * dx;
      }
    return value + curvature_[j] * distance_squared;
 }



/**
    Central-upwind numerical flux, KNP (3.15), written for the conserved quantity w c and the flux function f(c) = g q c:

        H = ( a+ f(c-) - a- f(c+) ) / ( a+ - a- )  +  a+ a- / ( a+ - a- ) * w * ( c+ - c- )

    with the one-sided local speeds a+ = max( g q/w, 0 ) and a- = min( g q/w, 0 ), KNP (3.2).

    @return flux from the inside to the outside finite volume; zero if there is no flow across the facet
*/
template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::NumericalFlux( const Facet& facet, const std::vector<double>& c ) const
 {
    // values at the facet, reconstructed in the inside (-) and in the outside (+) finite volume
    const double c_minus{ ReconstructedValue( facet.inside,  facet.position, c ) };
    const double c_plus{  ReconstructedValue( facet.outside, facet.position, c ) };

    // one-sided local speeds
    const double flux_rate{ facet.coefficient * facet.flow }; // f(c) = flux_rate * c
    const double speed{   flux_rate / facet.storage };
    const double a_plus{  max( speed, 0. ) };
    const double a_minus{ min( speed, 0. ) };
    const double width{   a_plus - a_minus }; // of the Riemann fan, per unit time
    if ( width <= 0. ) return 0.;

    return ( a_plus * flux_rate * c_minus - a_minus * flux_rate * c_plus ) / width
           + a_plus * a_minus / width * facet.storage * ( c_plus - c_minus );
 }



/**
    Semidiscrete scheme, KNP (3.14), for the equation given in the class documentation:

        S_j dc_j/dt = - ( sum of the numerical fluxes leaving finite volume j ) + c_j B_j + sources_j

    c_j B_j:  B_j is the balance of g q over the facets. Where it is not zero, fluid enters or leaves the finite
              volume other than through its facets: across the model boundary, into or out of storage (transient
              flow), or as a withdrawal. This fluid carries the value c_j.
    sources:  injected fluid of value c_s at the rate Q contributes g Q ( c_s - c_j ); sources of the transported
              quantity contribute their rate; see UpdateSources().

    The rate of change is zero where the value is fixed. The net flux that leaves such a finite volume through
    its facets is what the Dirichlet condition supplies to the model.

    @param inflow_rate   supply across the model boundary per unit time
    @param outflow_rate  loss across the model boundary per unit time (positive)
    @param source_rate   supply by sources, and by the exchange of fluid with storage in the interior (signed)
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::RateOfChange( const std::vector<double>& c, std::vector<double>& dcdt,
                                                       double& inflow_rate, double& outflow_rate, double& source_rate )
 {
    Reconstruct( c );

    // 1. balance of the numerical fluxes across the facets
    fill( dcdt.begin(), dcdt.end(), 0. );
    for ( const auto& facet : facets_ ) {
         const double flux{ NumericalFlux( facet, c ) };
         dcdt[ facet.inside ]  += flux;
         dcdt[ facet.outside ] -= flux;
      }

    // 2. exchange across the boundary and with storage; change of sign: dcdt now is the supply to the finite volume
    inflow_rate = outflow_rate = source_rate = 0.;
    const auto record = [&]( size_t j, double supply ) {
         if ( !at_boundary_[j] )  source_rate  += supply;
         else if ( supply > 0. )  inflow_rate  += supply;
         else                     outflow_rate -= supply;
      };
    for ( size_t j{0}; j<c.size(); ++j ) {
         if ( fixed_[j] ) {
              record( j, dcdt[j] );
              dcdt[j] = 0.;
           }
         else {
              const double exchange{ flux_balance_[j] * c[j] };
              record( j, exchange );
              dcdt[j] = exchange - dcdt[j];
           }
      }

    // 3. sources
    if ( has_sources_ )
      for ( size_t j{0}; j<c.size(); ++j ) {
           if ( fixed_[j] ) continue;
           const double supply{ injection_supply_[j] - injection_rate_[j] * c[j] + source_[j] };
           dcdt[j]     += supply;
           source_rate += supply;
        }

    for ( size_t j{0}; j<c.size(); ++j ) dcdt[j] /= capacity_[j];
 } // end RateOfChange



/**
    One step of the selected strong-stability-preserving Runge-Kutta method (Shu & Osher, 1988). All stages are
    convex combinations of forward Euler steps so that the bounds that hold for a forward Euler step are retained.
*/
template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::Step( double delta_t )
 {
    const size_t nodes{ c_.size() };
    double in{0.}, out{0.}, source{0.};
    const auto accumulate = [&]( double weight ) {
         cumulative_inflow_  += weight * delta_t * in;
         cumulative_outflow_ += weight * delta_t * out;
         cumulative_source_  += weight * delta_t * source;
      };

    switch ( time_integration_ ) {

      case TimeIntegration::FORWARD_EULER :
        RateOfChange( c_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c_[j] += delta_t * rate_[j];
        accumulate( 1. );
        break;

      case TimeIntegration::SSP_RK2 :
        RateOfChange( c_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c1_[j] = c_[j] + delta_t * rate_[j];
        accumulate( 0.5 );

        RateOfChange( c1_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c_[j] = 0.5 * c_[j] + 0.5 * ( c1_[j] + delta_t * rate_[j] );
        accumulate( 0.5 );
        break;

      case TimeIntegration::SSP_RK3 :
        RateOfChange( c_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c1_[j] = c_[j] + delta_t * rate_[j];
        accumulate( 1./6. );

        RateOfChange( c1_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c2_[j] = 0.75 * c_[j] + 0.25 * ( c1_[j] + delta_t * rate_[j] );
        accumulate( 1./6. );

        RateOfChange( c2_, rate_, in, out, source );
        for ( size_t j{0}; j<nodes; ++j ) c_[j] = ( c_[j] + 2. * ( c2_[j] + delta_t * rate_[j] ) ) / 3.;
        accumulate( 2./3. );
        break;
    }
 } // end Step



template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::ReadTransportedVariable()
 {
    auto nit = subdomain_.NodesBegin();
    for ( size_t j{0}; j<c_.size(); ++j, ++nit ) {
         c_[j]     = (*nit)->Read( transported_key_ );
         fixed_[j] = ( (*nit)->Status( transported_key_ ) == DIRICH );
      }
 }

template<uint32_t dim>
void KurganovSinglePhase_Transport<dim>::StoreTransportedVariable() const
 {
    auto nit = subdomain_.NodesBegin();
    for ( size_t j{0}; j<c_.size(); ++j, ++nit )
      if ( !fixed_[j] ) (*nit)->Store( transported_key_, makeScalar( (*nit)->Status( transported_key_ ), c_[j] ) );
 }



/**
    Advances the transported variable over the time interval, with the current 'velocity', source variables and
    Dirichlet flags, which are held constant during the interval. The time increment is the one returned by
    TimeIncrement(), shortened in the last step so that the interval is met exactly.

    Without flow and fluid sources there is no limit on the time increment. If there are sources of the transported
    quantity, the interval then is covered in a single step, which is exact because their rates are constant.

    @return number of steps taken; 0 if there is neither flow nor a source
*/
template<uint32_t dim>
size_t KurganovSinglePhase_Transport<dim>::AdvectVariable( double time_interval )
 {
    UpdateVolumetricFlows();
    UpdateSources();
    ReadTransportedVariable();

    const double stable_increment{ TimeIncrement() };
    if ( time_interval <= 0. ) return 0;
    if ( stable_increment == numeric_limits<double>::max() && !has_sources_ ) return 0; // nothing changes

    size_t steps{0};
    double time{0.};
    while ( time < time_interval ) {
         // a remainder below round-off level must not trigger another step
         const double remainder{ time_interval - time };
         if ( remainder <= time_interval * 4. * numeric_limits<double>::epsilon() ) break;
         const double delta_t{ min( stable_increment, remainder ) };
         Step( delta_t );
         time += delta_t;
         ++steps;
      }
    StoreTransportedVariable();

    if ( verbose_ )
      cout <<"\nKurganovSinglePhase_Transport<"<< dim <<">::AdvectVariable: time interval "<< time_interval
           <<", time increment "<< stable_increment <<", steps "<< steps << endl;
    return steps;
 } // end AdvectVariable



template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::IncomingVolumetricFlow() const
 {
    double flow{0.};
    for ( size_t j{0}; j<flow_balance_.size(); ++j )
      if ( at_boundary_[j] && flow_balance_[j] > 0. ) flow += flow_balance_[j];
    return flow;
 }

template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::OutgoingVolumetricFlow() const
 {
    double flow{0.};
    for ( size_t j{0}; j<flow_balance_.size(); ++j )
      if ( at_boundary_[j] && flow_balance_[j] < 0. ) flow -= flow_balance_[j];
    return flow;
 }

template<uint32_t dim>
double KurganovSinglePhase_Transport<dim>::TracerContent() const
 {
    double content{0.};
    auto nit = subdomain_.NodesBegin();
    for ( size_t j{0}; j<capacity_.size(); ++j, ++nit ) content += capacity_[j] * (*nit)->Read( transported_key_ );
    return content;
 }


template class KurganovSinglePhase_Transport<1U>;
template class KurganovSinglePhase_Transport<2U>;
template class KurganovSinglePhase_Transport<3U>;

} // end csmp
