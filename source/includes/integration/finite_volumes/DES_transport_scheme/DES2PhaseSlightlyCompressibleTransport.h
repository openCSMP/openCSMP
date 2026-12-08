// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_H
#define CSMP_DES_2PHASE_SLIGHTLY_COMPRESSIBLE_TRANSPORT_H

#include <unordered_map>
#include <vector>

#include "DES2PhaseTransport.h"

namespace csmp {

template<uint32_t> class NimbleRegion;

/**
    Explicit, node-centred finite-volume transport of two immiscible phases (carbonic and aqueous) with discrete
    event (DES) or time-driven (TDS) stepping, for use in a sequential scheme: the fluid pressure is computed with
    finite elements, then the saturation of the carbonic phase is advected with the total velocity that follows
    from that pressure.

    <b>Discretisation</b>
    - One finite volume per node, made of the sectors of the node in its parent elements; the fluxes cross the
      facets between the sectors inside each element (finite-volume stencil of the element).
    - Flux of the carbonic phase across a facet: fractional flow of the node upstream times the total volume flux
      across the facet, plus gravity and capillary terms if switched on. First order in space; second order is
      disabled, see RefuseSecondOrderInSpace().
    - Total volume flux across a facet (FacetFlux()):
      - in lines, triangles and tetrahedra: the velocity at the barycentre of the element, 'total velocity',
        times normal and area of the facet. The pressure gradient is constant there and these fluxes balance over
        the finite volumes exactly;
      - in quadrilaterals, hexahedra, prisms and pyramids: fluxes that are corrected such that the finite volumes
        balance exactly as the finite-element pressure equation does, see UpdateFacetFluxes() and
        SetConservativeFacetFluxes(). Without the correction the imbalance is several percent of the throughflow
        wherever permeability or element shape vary, and the saturation overshoots.
    - Whatever imbalance remains, and the flux across the boundary of the model, is removed at the fractional flow
      of the node (free outflow), see DES2PhaseTransport::SetDivergenceCompensation(). Fluid sources and sinks are
      explained there, too.

    <b>Time stepping</b>
    - AdvectVariable_TDS(): all finite volumes advance together with the smallest of their stable time steps.
    - AdvectVariable_DES(): every finite volume (event) has its own time. From its rate of change and its stable
      time step follows the time at which its saturation will have changed by a set amount; the events wait in a
      priority queue (Fibonacci heap) ordered by that time. The event that is due first is updated, its neighbours
      are brought to the same time and, if they have changed enough, synchronised in turn, and the rates of change
      of all updated finite volumes are recomputed. Finite volumes in which nothing happens cost nothing, which
      pays off where pore volumes and velocities differ by orders of magnitude (fractures and matrix).
    - Consequences of DES: (1) the stored saturations belong to different times, those of the last update of
      each node; SynchronizedSaturation() gives the value at the model time. (2) The volume balance is not exact,
      because a finite volume is updated with the rate of change of its last synchronisation; in
      DES2PhaseTransportPrismModel_Test the error is just under 1 %, with TDS it is rounding error.

    <b>Use</b>
    @code
    FlowFunctionsModule1<3U> flow_functions( model.Database(), gravity );
    DES2PhaseSlightlyCompressibleTransport<3U,FlowFunctionsModule1>
        transport( model, "Model", false, false, 0.3, 0.1, 1., false, false, flow_functions );
    for ( ... ) {                      // time intervals
         // update 'total mobility permeability product', solve for 'fluid pressure'
         transport.AdvectVariable_DES( interval, time + interval );
         time += interval;
      }
    @endcode
    Mobilities and pressure must exist when the object is constructed, because the constructor computes the first
    rates of change. After every change of the pressure the velocities are recomputed by the next call of
    AdvectVariable_DES() or AdvectVariable_TDS().

    <b>Variables</b> read from the model, among others: 'fluid pressure', 'saturation carbonic phase',
    'saturation aqueous phase', viscosities and densities of the phases (NODE); 'porosity', 'permeability',
    'thickness', 'total mobility permeability product' or its tensor counterpart, residual saturations, optionally
    'fluid volume source' (ELEMENT); 'nodal fluid volume source' (NODE). Variables that the scheme needs for its
    own bookkeeping are created if the variables file does not define them. See
    tests/dataset/DES2PhaseSlightlyCompressibleTransport_Test-variables.txt for a complete set.

    <b>Tests and examples:</b> DES2PhaseSlightlyCompressibleTransport_Test (1D displacement against the analytical
    solution), DES2PhaseTransportPrismModel_Test (3D, mixed element types: flux balance, volume balance,
    breakthrough, DES against TDS), DES2PhaseSlightlyCompressibleTransportSpeed_Test (2D benchmark),
    DES2PhaseSlightlyCompressibleFlow_Example.

    @attention The conservative facet fluxes require a pressure computed with the Galerkin finite-element method
    from the same mobility. They have been tested without gravity and with scalar permeability.
    @attention Only the rates of change are computed in parallel (OpenMP), see ComputeRatesOfChangeInParallel().

    @tparam dim  dimension of the model
    @tparam FLOW_FUNCTIONS  relative permeability and capillary pressure functions, e.g. FlowFunctionsModule1
*/
template<uint32_t dim, template<uint32_t> class FLOW_FUNCTIONS>
class DES2PhaseSlightlyCompressibleTransport : public DES2PhaseTransport<dim,FLOW_FUNCTIONS> {

  public:
    /**
        Creates the finite volumes and the events of the region and computes their first rates of change.
        @param model  model with mobilities and fluid pressure in place
        @param target_region  name of the region in which the saturation is transported
        @param with_gravity_forces  include the gravity term of the phase fluxes
        @param with_capillary_spreading  include the capillary term of the phase fluxes
        @param cfl_multiplier  fraction of the stable (CFL) time step of a finite volume that is used
        @param PEP_multiplier  events that are due within this fraction of the target time increment of the first
               event in the queue are processed together with it
        @param relaxing_factor  relaxes the CFL multiplier away from the saturation front
        @param tensor_k  true: 'tensor total mobility permeability product' is used instead of the scalar
        @param second_order_in_space  must be false, see RefuseSecondOrderInSpace()
        @param flow_functions  relative permeability and capillary pressure functions; must outlive this object
    */
    DES2PhaseSlightlyCompressibleTransport ( Model<dim>&,
                                             const char* target_region,
                                             bool with_gravity_forces,
                                             bool with_capillary_spreading, 
                                             double cfl_multiplier,
                                             double PEP_multiplier,
                                             double relaxing_factor,
                                             bool tensor_k,
                                             bool second_order_in_space,
                                             FLOW_FUNCTIONS<dim>& );
  
    virtual ~DES2PhaseSlightlyCompressibleTransport() = default;

    /// Advances all finite volumes together by time_interval seconds (time-driven stepping) with the pressure
    /// that is stored in the model.
    /// @param num_threads  threads for the rates of change (1 unless compiled with OpenMP)
    virtual void AdvectVariable_TDS( double time_interval, size_t num_threads );
    /// Processes the events that are due before model_time (discrete event stepping) with the pressure that is
    /// stored in the model. Finite volumes whose next update is due later keep their older time, see
    /// SynchronizedSaturation().
    /// @param time_increment  length of the interval in seconds
    /// @param model_time  time at the end of the interval; pass the time of the previous call plus time_increment
    /// @param num_threads  threads for the rates of change (1 unless compiled with OpenMP)
    virtual void AdvectVariable_DES( double time_increment, double model_time, size_t num_threads);
    /// @attention second order in space is disabled: 'true' throws a csmp::Exception, as does the constructor;
    /// see RefuseSecondOrderInSpace()
    void SetSecondOrderInSpace(bool second_order );
    /// discards all events and the event queue and creates them anew from the present state of the model
    void ReinitializeEvents();

    /// Switches the conservative facet fluxes of non-simplex elements on or off (default: on).
    ///
    /// On: in quadrilaterals, hexahedra, prisms and pyramids the total flux across each finite-volume facet is
    /// computed such that the finite volumes balance like the pressure equation, see UpdateFacetFluxes().
    /// Off: as in lines, triangles and tetrahedra, the flux is the velocity at the barycentre of the element
    /// times facet normal and area; in non-simplex elements this does not balance and the saturation can
    /// overshoot unless the divergence compensation removes the imbalance, see
    /// DES2PhaseTransport::SetDivergenceCompensation().
    ///
    /// Applies to the first-order rates of change of ordinary (non-manifold) nodes.
    void SetConservativeFacetFluxes( bool on ) noexcept { conservative_facet_fluxes_ = on; }
    /// @return true if the conservative facet fluxes are switched on, see SetConservativeFacetFluxes()
    bool ConservativeFacetFluxes() const noexcept { return conservative_facet_fluxes_; }
    /// saturation of the carbonic phase at a node extrapolated to the model time reached by AdvectVariable_DES();
    /// the stored field lags behind because every finite volume has its own time
    double SynchronizedSaturation( const Node<dim>* nd, double model_time ) const;
    /// total volume flux across a finite-volume facet of an element as the scheme uses it (m3/s, positive from the
    /// inside node to the outside node of the facet)
    double FacetFlux( const Element<dim>* eptr, uint32_t iFacet ) const;
    /// net outflow of total volume across the facets of the finite volume of a node (m3/s), with the fluxes the
    /// scheme uses; optionally also the throughflow, half the sum of the absolute facet fluxes
    double ComputeFluxBalance( Node<dim>* nd, double* throughflow = nullptr ) const;
    
    typedef ajb::detail::FibonacciHeap_Node<double,size_t> Heap_Node;



 private:
    void InitializeVariablsAndKeys();
    virtual void InitializeEvents();
    virtual void ComputeRateofChange( Event<dim>* event );
    virtual bool Schedule(Event<dim>* nd, double t_end);
    virtual void Update_DES(Event<dim>* nd, double t_clock);
    virtual void Update_TDS(Event<dim>* nd, double delta_t);
    virtual void Synchronize(Event<dim>* nd,double t_clock,double& t_remove);
    void ComputePressureGradientAndFlowVelocities (Event<dim>* event );
    void ComputeSaturationGradient (Event<dim>* event );

    // conservative facet fluxes of non-simplex elements
    bool NeedsFacetFluxes( const Element<dim>* eptr ) const;
    void UpdateFacetFluxes( Element<dim>* eptr );
    const std::vector<double>* FacetFluxes( const Element<dim>* eptr ) const;

    void AdvectVariable_TDS_serial( double time_interval );
    void AdvectVariable_DES_serial( double time_increment, double model_time );
    
    /// throws a csmp::Exception that explains why second order in space is not available
    [[noreturn]] static void RefuseSecondOrderInSpace();
    /// number of threads that can be used: 1 unless compiled with OpenMP; the request is limited to what is available
    size_t UsableThreads( size_t requested ) const;
    /// saturation gradients (serially) and rates of change (with num_threads_ threads) of all events in the PEPList
    void ComputeRatesOfChangeInParallel();

    //splitboundary/interface transfer functions
    bool UpdateManifold(NodeManifold<dim>* md, double t_clock, bool use_DES);
    bool UpdateManifold2(NodeManifold<dim>* md, double t_clock, double dt, bool use_DES);
    void SynchronizeManifold(NodeManifold<dim>* md, double t_clock);
    bool UpdateContactStatus(Node<dim>* masterNode, Node<dim>* slaveNode);
    double ComputeFlowPotential(Node<dim>* node);
    Element<dim>* ParentElementOfManifoldNode(Node<dim>* node, const Index& index);
    void ComputeRateofChange( std::set<Node<dim>*> nodes, bool divergence_free_correction);
    void Update_TDS( std::set<Node<dim>*> nodes, double delta_t);
    double ComputeRateofChange( Node<dim>* nd, double input_sn );

    //pressure solving functions
    void ComputeFlowPropertiesAtBaryCenter(Element<dim>& e);
    void ComputeLocalFluidPressure( double time, double dt, bool transient);
    void SolveNimbleRegionPressureFullyImplicit( NimbleRegion<dim>& computation_domain, double time_increment, double time );
    void ComputeSteadyStatePressure();
    void SolveNimbleRegionSteadyStatePressure( NimbleRegion<dim>& computation_domain);
    double TimeLevel();


    //second order in space functions
    void ComputeRateofChange_2nd_order( Event<dim>* event );
    void LimitProperty_LSMGRAD( const Element<dim>& e, const char* prop, uint32_t inside_node, uint32_t outside_node,
                                uint32_t iFacet, const double prop_inside_node, const double prop_outside_node,
                                double& limited_prop_inside_node, double& limited_prop_outside_node );
    void CalculateCenterOfMass();
    void CalculateDistanceFacetFVBary();
    double CalculateSlopeLimiter(Node<dim>* nd, const char* prop, VectorVariable<dim> grad);
    void CalculateGenericNodalGradient (Node<dim>* nd, const char* prop, VectorVariable<dim>& grad);
    /// [EL_Id] [local_facet_id] [local_node_id], distance between facet with ID local_facet_id and node with ID local_node_id
    std::vector<std::vector<std::vector<VectorVariable<dim> > > > distance_facet_FVBarycenter_;
    //second order with MINMOD limiter
    double LimitProperty( double psi_hat_c, double psi_hat_d, double psi_facet, const std::pair<double,double>& SMINMAX_upstr, double xi=2. );
    void CalculateMinMax (Node<dim>* nd, std::pair<double,double>& minmax);
    double NVD_Function( double xi, double U_f, double U_c );

    //access keys
    csmp::INDEX<SCALAR,NODE> key_dsnw,key_NQV, key_sCO2_0, key_sCO2_initial;
    csmp::INDEX<TENSOR,ELEMENT> key_kk;
    csmp::INDEX<SCALAR,ELEMENT> key_QV; ///< 'fluid volume source', only valid if has_QV_
    bool has_QV_ = false;               ///< true if 'fluid volume source' is defined as a SCALAR on ELEMENT
    csmp::INDEX<SCALAR,ELEMENT> key_srCO2, key_srH2O, key_pd;
    csmp::INDEX<SCALAR,NODE> key_breakthrough, key_continuous_p, key_rhoCO2, key_rhoH2O, key_compensate, key_muH2O, key_muCO2;
    csmp::INDEX<SCALAR,MODEL> key_g;
    csmp::INDEX<VECTOR,ELEMENT> key_dip, key_vt, key_vn, key_vw;
    csmp::INDEX<SCALAR,NODE> key_status;
    csmp::INDEX<SCALAR,NODE> key_p_count;
    csmp::INDEX<VECTOR,NODE> key_mc;
    csmp::INDEX<SCALAR,NODE> key_outrange;

    /// facet fluxes of one non-simplex element and the values they were computed from, see UpdateFacetFluxes()
    struct FacetFluxRecord {
        std::vector<double> flux;  ///< m3/s per facet, positive from the inside node to the outside node of the facet
        std::vector<double> state; ///< nodal pressures, mobility and gravity term at the time of the computation
    };
    std::unordered_map<const Element<dim>*, FacetFluxRecord> facet_fluxes_;
    bool conservative_facet_fluxes_ = true; ///< see SetConservativeFacetFluxes()

    //node list that stores active nodes
    std::vector<Node<dim>*> NodeList_;

    bool second_order_in_space_ = false;
    /// threads used for the rates of change; set by AdvectVariable_DES() and AdvectVariable_TDS()
    size_t num_threads_ = 1;

    //helper class for computing residual flux at contact pairs when interface is breakthrough
    class Compensator {
	  private:
		    DES2PhaseSlightlyCompressibleTransport<dim, FLOW_FUNCTIONS>* outer_ = nullptr;
        NodeManifold<dim>* manifold_ = nullptr;
        double model_time_;
	  public:
		    explicit Compensator(){}
        Compensator(DES2PhaseSlightlyCompressibleTransport<dim, FLOW_FUNCTIONS>* outer, NodeManifold<dim>* md, double time);
        void SetManifold(NodeManifold<dim>* md) {manifold_ = md;}
        void SetModelTime(const double& time) {model_time_ = time;}
		    double operator()(const double& saturation) const;
	  }; // end inner class Compensator   
    
    
};


template <class Function>
double brent_solve(Function& func, const double x1, const double x2, const double tol, const int ITMAX);
  

}//end csmp

#endif 
