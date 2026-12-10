// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_TRANSPORT_H
#define CSMP_DES_2PHASE_TRANSPORT_H

#include <ctime>

#include "Node.h"
#include "Index.h"
#include "Event.h"
#include "FibonacciHeap.h"


namespace csmp {

template<uint32_t> class PropertyDatabase;
template<uint32_t> class Region;
template<uint32_t> class Model;


/**
    Base class of the two-phase transport schemes with discrete event (DES) and time-driven (TDS) stepping.

    Holds what the schemes share: the finite-volume geometry of the region (pore volume of the finite volume of
    each node, area and normal of each facet, both stored as variables of the model), the events (one per node
    whose saturation is computed, FullList), the list of events that are being processed (PEPList), the priority
    queue of scheduled events (EventHeap) and the switches that the derived schemes honour. The physics, i.e. the
    rates of change, scheduling, update and synchronisation of the events, is implemented by the derived class,
    see DES2PhaseSlightlyCompressibleTransport for a description of the method.

    'DES array' (NODE, 8 components) holds the state of each event: [0] time of the last update, [1] scheduled
    time, [2] stable (CFL) time increment, [3] target time increment, [4] change of the saturation since the last
    synchronisation, [5] target change, [6] CFL multiplier, [7] time of the update before the last.
*/
template<uint32_t dim, template<uint32_t> class FLOW_FUNCTIONS>
class DES2PhaseTransport {

  public:
    DES2PhaseTransport(  Model<dim>& m,
                         const char* target_region,
                         bool with_gravity_forces,                    
                         bool with_capillary_spreading,
                         double cfl_multiplier,
                         double PEP_multiplier,                          
                         double relaxing_factor,
                         bool tensor_k,
                         FLOW_FUNCTIONS<dim>& ff );
    
    virtual ~DES2PhaseTransport() {}

    virtual void AdvectVariable_DES( double time_increment, double model_time, size_t num_threads=1 ) = 0;
    virtual void AdvectVariable_TDS( double time_interval, size_t num_threads=1 ) = 0;
    
    void SetNoFlowBoundaryCondition(bool no_flow_boundary) {no_flow_boundary_ = no_flow_boundary;}; 

    /// Switches the divergence compensation of the saturation transport on or off (default: on).
    ///
    /// The total volume fluxes across the facets of a finite volume come from the finite-element
    /// pressure solution. They do not always balance: with one velocity per element they leave an
    /// imbalance in non-simplex elements (the derived class DES2PhaseSlightlyCompressibleTransport
    /// corrects these fluxes by default, see its SetConservativeFacetFluxes()), and they never
    /// balance at a node on the boundary across which fluid enters or leaves the model. A finite
    /// volume that receives more total volume than it gives away accumulates carbonic phase beyond
    /// the saturations found upstream (up to the upper limit of the variable).
    ///
    /// With the compensation, the flux balance of each sector of the finite volume, less the
    /// fluid sources and sinks in that sector ('fluid volume source', ELEMENT variable, times the
    /// sector volume), is removed at the fractional flow of the node. This is the advective form
    ///   PV dS/dt = - sum_facets (fn_facet - fn_node) F_facet + source terms,
    /// which leaves the result unchanged where the total flux balances and otherwise keeps the
    /// saturation of the node within the saturations upstream. On a model boundary the
    /// unbalanced flux is the flux across the boundary, so the compensation there acts as a free
    /// outflow (or as an inflow at the saturation of the node).
    ///
    /// Sources and sinks: 'nodal fluid volume source' (carbonic phase, per pore volume and
    /// second) is added to the saturation as before. A source of total volume is taken out of
    /// the balance, so that it dilutes the carbonic phase unless 'nodal fluid volume source'
    /// supplies it. A sink of total volume withdraws the phases at the fractional flow of the
    /// node, unless 'nodal fluid volume source' is set at that node, in which case that value
    /// alone states what the sink withdraws.
    /// The compensation is not applied to truncated finite volumes (on the perimeter of a
    /// region smaller than the model).
    ///
    /// @attention The storage term of a transient (compressible) pressure solution is not known
    /// to the transport scheme. The divergence it causes is treated like an imbalance.
    void SetDivergenceCompensation( bool on ) noexcept { divergence_compensation_ = on; }
    /// @return true if the divergence compensation is switched on, see SetDivergenceCompensation()
    bool DivergenceCompensation() const noexcept { return divergence_compensation_; }

    /// Sets how far a finite volume may drift before its neighbours are told
    /// (default: 0.3, with gravity forces 0.03, second order in space at most 0.1).
    ///
    /// When an event is processed, its neighbours are brought to the same time and their rates of
    /// change are recomputed. A neighbour whose saturation has changed, since it was last
    /// synchronised, by more than this fraction of its target change (CFL multiplier times stable
    /// time increment times rate of change) is synchronised in turn, i.e. its own neighbours are
    /// brought to the present time as well, and so on. Until that happens, the finite volumes next
    /// to it keep exchanging the flux that belongs to its earlier saturation. This is the error of
    /// discrete event stepping in time; it does not affect the volume balance where the scheme
    /// keeps one flux per facet (DES2PhaseSlightlyCompressibleTransport::StoreOrRecallCarbonicFlux()).
    ///
    /// Smaller fractions are more accurate and cost more updates; zero synchronises everything
    /// connected to an event.
    /// - Pressure-driven flow: the flux across a facet depends on the node upstream only. With 0.3
    ///   the profiles of DES and TDS agree to 0.0002 in the 1D displacement test (with 1, the value
    ///   used before this parameter existed: 0.006). With 0.03 the 2D benchmark takes 3.4 times longer.
    /// - Gravity: where the phases flow in opposite directions the flux depends on both nodes of a
    ///   facet, and the solution is far more sensitive: in the first-order segregation case of
    ///   DES2PhaseGravityCapillarity_Test the mean deviation from the reference solution is 0.04
    ///   with a fraction of 0.3 and 0.004 (that of TDS) with 0.03. The default is
    ///   therefore 0.03 if the scheme is constructed with gravity forces.
    /// - Second order in space: the limited saturations at a facet depend on both nodes and on
    ///   their neighbours; DES2PhaseSlightlyCompressibleTransport lowers the fraction to 0.1, see
    ///   its SetSecondOrderInSpace().
    /// @param fraction  between 0 and 1
    void SetSynchronizationFraction( double fraction ) noexcept { synchronization_fraction_ = fraction; }
    /// @return see SetSynchronizationFraction()
    double SynchronizationFraction() const noexcept { return synchronization_fraction_; }

    /// Switches the built-in stage timers on or off (default: off).
    ///
    /// When switched on, the CPU time spent in the stages of the transport step (rate of
    /// change, scheduling, heap insertion and removal, update, synchronisation) is
    /// accumulated and printed at the end of each call of AdvectVariable_DES() or
    /// AdvectVariable_TDS(). The clock is then read several times per event, which slows
    /// the discrete event scheme down noticeably (by about a fifth in a 26,000 node test),
    /// so the timers are meant for profiling only.
    void EnableStageTimers( bool on ) noexcept { stage_timers_ = on; }
    /// @return true if the built-in stage timers are switched on, see EnableStageTimers()
    bool StageTimersEnabled() const noexcept { return stage_timers_; }
   
    typedef csmp::detail::FibonacciHeap_Node<double,size_t> Heap_Node;


  protected:
    void InitializeBasicVariablsAndKeys();
    void InitializeFiniteVolumeProperties();
    virtual void InitializeEvents() = 0;
    void ResetCFLMultiplier();
    virtual void ComputeRateofChange( Event<dim>* event ) = 0;
    virtual bool Schedule(Event<dim>* event, double t_end) = 0;
    virtual void Update_DES(Event<dim>* event, double t_clock) = 0;
    virtual void Update_TDS(Event<dim>* event, double delta_t) = 0;    
    virtual void Synchronize(Event<dim>* event,double t_clock,double& t_remove) = 0;
    

    Model<dim>& sg_;
    Region<dim>& gref_;
    PropertyDatabase<dim>& db_;
    double upper_limit_, lower_limit_; ///< range in which the result is allowed to vary
    double CFL_multiplier_, PEP_multiplier_;
    bool tensor_k_= false;
    std::vector<Event<dim>> FullList;
    std::vector<Event<dim>*> PEPList;
    //std::vector<Heap_Node*> HeapNodeFullList;
    csmp::FibonacciHeap<double,size_t> EventHeap;
    size_t	rate_count_;
    size_t	update_count_;
    double T_RateOfChange_, T_Schedule_, T_InsertToHeap_, T_Update_, T_Synchronize_, T_RemoveFromHeap_, T_AdvectVariable_; //time recordings
    bool divergence_compensation_ = true; ///< see SetDivergenceCompensation()
    double synchronization_fraction_ = 0.3; ///< see SetSynchronizationFraction(); 0.03 with gravity (constructor)
    bool stage_timers_ = false; ///< if true the time recordings above are taken, see EnableStageTimers()
    /// @return the processor time if the stage timers are switched on, otherwise zero (no system call)
    std::clock_t StageClock() const noexcept { return stage_timers_ ? std::clock() : std::clock_t{0}; }
    
    FLOW_FUNCTIONS<dim>& flowfunctions_;
    bool with_capillary_spreading_, with_gravity_forces_;
    double relaxing_factor_; //relaxing factor for cfl multiplier at areas other than saturation front
    bool no_flow_boundary_ = true;     
    
    csmp::INDEX<SCALAR,NODE> key_EventIndex, key_update, key_rate, key_schedule, key_synchronize, key_fvPV, key_sCO2, key_sH2O, key_cut, key_CFL, key_pf, key_fv;
    csmp::INDEX<SCALAR,ELEMENT> key_phi, key_thi, key_ssH2O, key_k;
    csmp::INDEX<SCALAR,FACET_INTEGRATION_POINT> key_fA;
    csmp::INDEX<VECTOR,FACET_INTEGRATION_POINT> key_fn; 
    csmp::INDEX<VECTOR,ELEMENT> key_gradSn, key_gradP;
    csmp::INDEX<SCALAR,SECTOR_INTEGRATION_POINT> key_sPV;
    
    std::set<csmp::Element<dim>*>  halo_stencils_;    
    
    
    // key_time - an ArrayVariable key for DES releated variables:
    // [0] current time stamp
    // [1] scheduled time stamp
    // [2] CFL time increment
    // [3] target time increment
    // [4] cumulative change of solution
    // [5] target change of solution
    // [6] CFL multiplier
    // [7] previous time stamp
    csmp::INDEX<ARRAY,NODE> key_time;
};


}//end csmp

#endif 
