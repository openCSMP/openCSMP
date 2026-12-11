// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_ADVECTION_DIFFUSION_H
#define CSMP_DES_ADVECTION_DIFFUSION_H

#include "Node.h"
#include "Index.h"
#include "Event.h"
#include "FibonacciHeap.h"

#include <cstdint>
#include <vector>


namespace csmp {

template<uint32_t> class PropertyDatabase;
template<uint32_t> class Region;
template<uint32_t> class Model;
template<uint32_t> class Element;

/**
    Advection of a solute ('concentration', nodal) in a given flow field with node-centred finite volumes and
    first-order upstream weighting, either with discrete event stepping (DES: every finite volume advances with its
    own time increment, AdvectVariable_DES()) or with time-driven stepping (TDS: all finite volumes advance
    together, AdvectVariable_TDS()). There is no diffusion term, despite the name.

    <b>Input</b>: 'velocity' (Darcy velocity per element), 'porosity', optionally 'thickness', 'concentration' with
    fixed values (DIRICH) where fluid enters, 'nodal concentration source'. The flow field is read when the scheme is
    constructed; call FlowChanged() after it has changed.

    <b>Method</b>
    - Fluxes of the fluid across the finite-volume facets: 'facet volume flux', see ComputeFacetVolumeFluxes(). In
      quadrilaterals, hexahedra, prisms and pyramids the velocity of the element does not give fluxes that balance
      over the finite volumes; call UseConservativeFacetFluxes() to have them computed from pressure and
      conductivity such that they do.
    - The concentration is updated in the advective form, see ComputeFluxBalanceAndCFL(): an imbalance of the fluid
      fluxes of a finite volume ('flux balance') is removed at the concentration of the node. This keeps the
      concentration within the range of the upstream values, but the mass of the solute is conserved only where
      the fluid fluxes balance.
    - DES: one solute flux per facet is stored and used by the finite volumes on both sides ('facet solute flux',
      StoreOrRecallSoluteFlux()), so that what leaves one enters the other although they are updated at different
      times. How far neighbours may lag is set by SetSynchronizationFraction().
    - After AdvectVariable_DES() the stored concentrations belong to different times;
      SynchronizedConcentration() gives the values at the model time.

    <b>Tests</b>: DESAdvectionDiffusion_Test.
    @attention The OpenMP variants (AdvectVariable_DES_parallel(), AdvectVariable_TDS_parallel()) share the rates of
    change, updates and bookkeeping with the serial ones. The test suite does not cover them; run by hand with two
    threads on the prism_test model in December 2026, they gave the results of the serial variants.
*/
template<uint32_t dim>
class DESAdvectionDiffusion {

  public:
    DESAdvectionDiffusion ( Model<dim>& m, const char* target_region, double cfl_multiplier, double PEP_multiplier, bool tensor_k);

    void AdvectVariable_DES( double model_time, size_t num_threads=1 );
    void AdvectVariable_TDS( double time_interval, size_t num_threads=1 );
    
    void AdvectVariable_DES_serial( double model_time );
    void AdvectVariable_TDS_serial( double time_interval );
#if defined(_OPENMP)
    void AdvectVariable_TDS_parallel ( double time_interval, size_t num_threads );
    void AdvectVariable_DES_parallel ( double model_time, size_t num_threads ); 
#endif

    ~DESAdvectionDiffusion();

    /// Has the fluxes across the facets of quadrilaterals, hexahedra, prisms and pyramids computed such that they
    /// balance over the finite volumes like the finite-element pressure equation, see ComputeFacetVolumeFluxes()
    /// and ComputeConservativeFacetFluxes(); needed for the mass of the solute to be conserved in such elements.
    /// The pressure must be the Galerkin finite-element solution for this conductivity, and 'velocity' must be
    /// - conductivity times its gradient (as VelocityAndVolumeFlux computes it), which remains in use for lines,
    /// triangles and tetrahedra.
    /// @param pressure_variable  nodal scalar, e.g. "fluid pressure"
    /// @param conductivity_variable  element scalar, or tensor if the scheme was constructed with tensor_k,
    ///        e.g. "conductivity"
    void UseConservativeFacetFluxes( const char* pressure_variable, const char* conductivity_variable );

    /// To be called after 'velocity' (and pressure or conductivity, see UseConservativeFacetFluxes()) have
    /// changed: brings all nodes to the model time with the old flow field and computes facet fluxes, flux
    /// balances and time increments anew. Without this call the scheme keeps using the flow field it found when
    /// it was constructed.
    void FlowChanged();

    /// Sets how far a finite volume may drift before its neighbours are told (default 0.3).
    ///
    /// When an event is processed, its neighbours are brought to the same time and their rates of change are
    /// recomputed. A neighbour whose concentration has changed, since it was last synchronised, by more than this
    /// fraction of its target change (CFL multiplier times stable time increment times rate of change) is
    /// synchronised in turn, i.e. its own neighbours are brought to the present time as well, and so on. Until
    /// that happens, the finite volumes next to it keep exchanging the flux that belongs to its earlier
    /// concentration. This is the error of discrete event stepping in time; it does not affect the mass balance,
    /// see StoreOrRecallSoluteFlux(). Smaller fractions are more accurate and cost more updates; 1 is the
    /// behaviour before this parameter existed.
    void SetSynchronizationFraction( double fraction ) noexcept { synchronization_fraction_ = fraction; }
    /// @return see SetSynchronizationFraction()
    double SynchronizationFraction() const noexcept { return synchronization_fraction_; }

    /// @return the concentration of the node at model_time. After AdvectVariable_DES() the stored concentrations
    /// belong to different times, that of the last update of each node; this function extrapolates with the rate
    /// of change the node is being integrated with. Use it for output and balances.
    double SynchronizedConcentration( const Node<dim>* nd, double model_time ) const;
    
    typedef csmp::detail::FibonacciHeap_Node<double,size_t> Heap_Node;

  private:
    void InitializeVariablsAndKeys();
    void InitializeFiniteVolumeProperties();
    void InitializeEvents();
    void ComputeFacetVolumeFluxes();
    bool NodeIsAtPresentTime( const Node<dim>* nd ) const;
    double StoreOrRecallSoluteFlux( Element<dim>* eptr, uint32_t iFacet, double sign, double flux, const Node<dim>* other_node ) const;
    void BringAllNodesToModelTime();
    void PrepareDiscreteEventStepping( double model_time );
    void PrepareTimeDrivenStepping();
    void FinishTimeDrivenStepping( double time_interval );
    void ComputeFluxBalanceAndCFL( Event<dim>* event);    
    void ComputeRateofChange( Event<dim>* event );
    bool Schedule(Event<dim>* event, double t_end);
    void Update_DES(Event<dim>* event, double t_clock);
    void Update_TDS(Event<dim>* event, double delta_t);
    void Synchronize(Event<dim>* event,double t_clock,double& t_remove);
    
    Model<dim>& sg_;
    Region<dim>& gref_;
    PropertyDatabase<dim>& db_;
    double upper_limit_, lower_limit_; ///< range in which the result is allowed to vary
    double CFL_multiplier_, PEP_multiplier_;
    bool tensor_k_= false;
    //FullList contains all event objects
    std::vector<Event<dim>> FullList;
    //PEPList contains only pointers to active events, including both executed events and updated events
    //execution of an event performs both Update() and Synchronization(); update of an event only performs Update()
    std::vector<Event<dim>*> PEPList;
    //HeapNodeFullList contains pointers to all heap nodes
    //std::vector<Heap_Node*> HeapNodeFullList;
    //EventHeap only contains the heap nodes that coactive events
    csmp::FibonacciHeap<double,size_t> EventHeap;
    size_t	rate_count_;
    size_t	update_count_;
    double T_RateOfChange_, T_Schedule_, T_InsertToHeap_, T_Update_, T_Synchronize_, T_RemoveFromHeap_, T_AdvectVariable_; //time recordings
    
    csmp::INDEX<SCALAR,NODE> key_EventIndex, key_update, key_rate, key_schedule, key_synchronize, key_fvPV, key_C0, key_FB, key_C1, key_NQC;
    csmp::INDEX<SCALAR,ELEMENT> key_phi, key_thi;
    csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA, key_fF, key_fS;
    Index key_pressure_, key_conductivity_;  ///< see UseConservativeFacetFluxes()
    bool conservative_facet_fluxes_ = false; ///< see UseConservativeFacetFluxes()
    double synchronization_fraction_ = 0.3;  ///< see SetSynchronizationFraction()
    std::vector<uint64_t> event_epoch_;      ///< per event: the batch of events in which its node was last updated
    uint64_t epoch_ = 0;                     ///< the current batch of events
    bool all_nodes_at_same_time_ = true;     ///< time-driven stepping, or the events have just been created
    double model_time_ = 0.;                 ///< end of the last call of AdvectVariable_DES() or AdvectVariable_TDS()
    double batch_time_ = 0.;                 ///< time of the batch of events processed last
    csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; 
    csmp::INDEX<VECTOR,ELEMENT> key_V;
    
    // time_key - an ArrayVariable key for DES related variables:
    // [0] current time stamp
    // [1] scheduled time stamp
    // [2] CFL time increment
    // [3] target time increment (CFL * cfl_multiplier)
    // [4] cumulative change of solution
    // [5] target change of solution
    csmp::INDEX<ARRAY,NODE> key_time;
    
};


}//end csmp

#endif 
