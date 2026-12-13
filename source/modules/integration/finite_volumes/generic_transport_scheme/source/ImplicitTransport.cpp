// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#include "ImplicitTransport.h"
#include "Region.h"
#include "Exception.h"
#include "Model.h"
#include "finiteVolumeAuxiliaryFunctions.h"
#include "CSMP_mathUtilities.h"
#include "VTK_Interface.h"

#include <algorithm>
#include <cmath>
#include <numeric>

using namespace std;
using namespace csmp::variables;

namespace csmp {

template<uint32_t dim>
ImplicitTransport<dim>::ImplicitTransport( Model<dim>& model, const std::string& target_region, 
                                           const GoverningEquation<dim>& eqn, 
                                           bool second_order_in_space )
  : GoverningEquation<dim>(eqn),
    Integrator<dim,ImplicitTransport>(model.Mesh().Nodes(),
                                             model.Database().LowerLimitOf("concentration"),
                                             model.Database().UpperLimitOf("concentration")),
    subdomain_(model.Region(target_region)),
    linalg_sys_(subdomain_.Nodes()),
    second_order_(second_order_in_space)
 {
    const bool initialise_flux(false);
    initializeFiniteVolumeProperties( model, subdomain_, initialise_flux );

    // cells outside the domain that complete the finite volumes on its perimeter
    CollectHaloStencils();

    // volumetric flows through the facets and their balances for the current velocity field
    UpdateFluxesAndFluxBalances();
 }



/**
    Collects the halo cells: the cells outside the computational domain that have a node of its perimeter. Their
    sectors complete the finite volumes of these nodes, so that the domain exchanges the transport variable with
    the rest of the model through intact finite volumes.

    Unlike ExplicitTransport, this includes the cells around perimeter nodes at the model boundary, whose finite
    volumes are then truncated by the model boundary only.

    The cells need their sector pore volumes, facet areas and facet normals. The latter two are initialised for
    all cells around the perimeter nodes by initializeFiniteVolumeProperties(); the sector pore volumes are stored
    here (porosity times thickness times sector volume, as for the cells of the domain).

    @return number of halo cells; the vector is sorted and without duplicates
*/
template<uint32_t dim>
size_t ImplicitTransport<dim>::CollectHaloStencils()
 {
    halo_cells_.clear();
    const auto nodes_end(subdomain_.NodesEnd());
    for ( auto nit=subdomain_.PerimeterNodesBegin(); nit!=nodes_end; ++nit )
      for ( auto i{0U}; i<(*nit)->Parents(); ++i )
        if ( !subdomain_.Contains( (*nit)->Parent(i) ) ) halo_cells_.push_back( (*nit)->Parent(i) );
    sort( halo_cells_.begin(), halo_cells_.end() );
    halo_cells_.erase( unique( halo_cells_.begin(), halo_cells_.end() ), halo_cells_.end() );

    for ( Element<dim>* const cell : halo_cells_ ) {
         const double phi( cell->Read( this->Notation.key_PHI ) * cell->Read( this->Notation.key_THI ) );
         for ( uint32_t i{0U}; i<cell->Sectors(); ++i )
           cell->Store( i, 0U, this->Notation.key_SPV, makeScalar( PLAIN, phi * cell->SectorVolume(i) ) );
      }
    return halo_cells_.size();
 } // end CollectHaloStencils
  
  
/**
     stub to FV auxiliary function
*/
template<uint32_t dim>
void ImplicitTransport<dim>::UpdateFluxesAndFluxBalances()
 {
    this->VolumetricFlowAndTransportVariableFluxBalances( ComputationDomain(), halo_cells_ );
    // the operators that depend on the volumetric flows are assembled again (once the system has been set up)
    this->UpdateFlowOperators();
 } // end UpdateFluxesAndFluxBalances
 
  
  
/**
    Computation of time increment, flux balance, and temporary new concentration.
*/
template<uint32_t dim>
double ImplicitTransport<dim>::TimeIncrementAndFluxBalance( double max_time_increment )
 {
     double dt_min(max_time_increment);
 
     // 1. processing interior and FVs for which all facet fluxes have been initialised
     const auto interior_nodes_end(subdomain_.PerimeterNodesBegin());
     for ( auto nit=subdomain_.NodesBegin(); nit!=interior_nodes_end; ++nit )
       {
          assert( (*nit)->AtBoundary() == NOT );
          const double out_flow = this->FluxBalanceAndOutFlow( (*nit) );
          // computes time-increment, flux balance, and flux-concentration product balance
          const double time_increment = this->OutFlowLessThanContentIncrement( *nit, out_flow );
          dt_min = std::min( dt_min, time_increment );
       }

     // 2. collecting time-stepping constraints from FVs on region perimeter
     const auto nodes_end(ComputationDomain().NodesEnd());
     for ( auto nit=subdomain_.PerimeterNodesBegin(); nit!=nodes_end; ++nit )
       {
          const double out_flow = this->FluxBalanceAndOutFlow( (*nit) );
          // boundary fluxes must be part of the time-increment calculation
          dt_min = std::min( dt_min, this->OutFlowLessThanContentIncrementBoundary( *nit, out_flow ) );
       }
   
    return dt_min;
 }





/**
    Computation of time increment (default limited to 1 year).
*/
template<uint32_t dim>
double ImplicitTransport<dim>::TimeIncrement()
 {
    return TimeIncrementAndFluxBalance( 365. * 86400. );
 }


  
  
  
/**
    Reports the volumetric flow into the computational region.
*/
template<uint32_t dim>
double ImplicitTransport<dim>::IncomingVolumetricFlow() const
 {
     // accumulating into a vector that is sorted before it is summed, to limit round-off (as in ExplicitTransport)
     vector<double>  inflows;
     inflows.reserve( subdomain_.Nodes() );
 
     const typename vector<Node<dim>*>::const_iterator nodes_end(subdomain_.NodesEnd());
     for ( typename vector<Node<dim>*>::const_iterator
           nit=subdomain_.PerimeterNodesBegin(); nit!=nodes_end; ++nit )
       {
           if ( HasHaloStencils() ) {
                // away from model boundaries, the inflow is computed correctly and can be used
                if ( (*nit)->AtBoundary() == NOT ) inflows.push_back( this->InFlow( (*nit) ) );           
             }
           // at model boundaries, FV's are truncated and only the their inside part exist; inflows are outflows (+) for these
           if ( (*nit)->AtBoundary() != NOT ) {
               // to get accurate predictions and without wasting computational cost, no-flow boundaries are excluded
               const VARIABLE_FLAG pf_flag = (*nit)->Status( this->Notation.key_PF );
               if ( pf_flag == DIRICH || pf_flag == NEUMANN ) {
                    const double flow = this->VolumetricFlowBalance( (*nit) );
                    if ( flow > 0. )
                      inflows.push_back( flow );
                 }
             }
       }
 
    // incoming flux should be positive
    sort( inflows.begin(), inflows.end() );
    return accumulate( inflows.begin(), inflows.end(), 0. );

 } // end IncomingVolumetricFlow
  
  
/**
    Reports the volumetric flow outside of the computational region.
 
    @todo SKM check whether the variable 'outflow' can be used for this, saving some computations.
*/
template<uint32_t dim>
double ImplicitTransport<dim>::OutgoingVolumetricFlow() const
 {
     // accumulating into a vector that is sorted before it is summed, to limit round-off (as in ExplicitTransport)
     vector<double>  outflows;
     outflows.reserve( subdomain_.Nodes() );
 
     const typename vector<Node<dim>*>::const_iterator nodes_end(subdomain_.NodesEnd());
     for ( typename vector<Node<dim>*>::const_iterator
           nit=subdomain_.PerimeterNodesBegin(); nit!=nodes_end; ++nit )
       {
           if ( HasHaloStencils() ) {
                // away from model boundaries, the inflow is computed correctly and can be used
                if ( (*nit)->AtBoundary() == NOT ) outflows.push_back( -this->OutFlow( (*nit) ) );           
             }
           // at model boundaries, FV's are truncated and only the their inside part exist; inflows are outflows (+) for these
           if ( (*nit)->AtBoundary() != NOT ) {
               // to get accurate predictions and without wasting computational cost, no-flow boundaries are excluded
               const VARIABLE_FLAG pf_flag = (*nit)->Status( this->Notation.key_PF );
               if ( pf_flag == DIRICH || pf_flag == NEUMANN ) {
                    const double flow = this->VolumetricFlowBalance( (*nit) );
                    if ( flow < 0. )
                      outflows.push_back( flow );
                 }
             }
       }
 
    // since the accumulated outflow is negative, it needs to be inverted 
    sort( outflows.begin(), outflows.end() ); // same order of summation as in ExplicitTransport
    return -accumulate( outflows.begin(), outflows.end(), 0. );
 
 } // end OutgoingVolumetricFlow






/**
    1. Computation of (velocity and) facet fluxes
    
    2. Evaluation of time increment, flux balances and flux balance concentration products
 
    3. Assembly of solution

    4. Assignment of boundary conditions (treatment of truncated FVs at the boundary)
 
    5. tranfer of results into 'concentration', vacating 'new concentration' for 
       next assembly.
*/
template<uint32_t dim>
void ImplicitTransport<dim>::AdvectVariable( double time_interval )
 {
   // 0. volumetric flows through the facets for the current velocity field
   UpdateFluxesAndFluxBalances();

   // 1. evaluation of time increment
   double time_increment = TimeIncrementAndFluxBalance( this->MaxTimeIncrement() );
   // without this, a time increment of zero would keep the loop below stepping forever
   if ( !( time_increment > 0. ) || !isfinite( time_increment ) )
     throw csmp::Exception( ERROR, "ImplicitTransport<dim>::AdvectVariable", "the time increment is not a positive number; are the pore volumes and facet fluxes initialised?" );
   
   const double one(1.);
   const ios_base::fmtflags old_flags{ cout.flags() };
   const streamsize         old_precision{ cout.precision() };
   cout <<"\nImplicitTransport<"<< fixed << setprecision(0) << dim <<">::AdvectVariable:";
   cout <<"\n\tTime interval         = "<< time_interval;
   cout <<"\n\tScaled time increment = "<< time_increment;
   cout <<"\n\tSolution steps needed = "<< max(floor(time_interval/time_increment),one);
   
   cout <<"\n\n\nImplicitTransport::AdvectVariable: simulating "<< time_interval/60. <<" minutes of transport...\n";
   size_t   substep(1);
   double time(0.);
   
   // 2. numbering of the unknowns, sparsity pattern and operators, unless they exist; call SetUp() to renew them
   //    after the mesh, the computational domain or material properties have changed
   if ( !this->IsSetUp() ) this->SetUp();

   // 3. time stepping loop
   while ( time < time_interval ) 
     {
        cout <<"\n\n\tadvection (sub)step: "<< substep;
        if ( (time_interval - time) < time_increment ) time_increment = time_interval - time;
       
        this->Accumulate( time_increment );
        
        // assignment of initial and essential conditions, SAMG solution, postprocessing, solution verification and return of results
        this->IntegrateOver( time_increment );
       
        // the volumetric flows do not change during this call, and neither does the time increment they allow
        time += time_increment;
       
        substep++;
     }
   
   cout <<"\nImplicitTransport::AdvectVariable: 'transport completed.\n";   
   cout.flags( old_flags );
   cout.precision( old_precision );

 } // end AdvectVariable



//  template class ImplicitTransport<1U>;
//  template class ImplicitTransport<2U>;
  template class ImplicitTransport<3U>;

} // end csmp

