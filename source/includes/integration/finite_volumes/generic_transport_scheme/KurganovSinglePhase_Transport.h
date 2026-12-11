// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_H
#define CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_H

#include "CSMP_definitions.h"
#include "VariableSet_TracerTransfer.h"
#include "Index.h"

#include <functional>
#include <string>
#include <vector>

namespace csmp {

template<uint32_t> class Element;
template<uint32_t> class Node;
template<uint32_t> class Region;
template<uint32_t> class Model;

/**
    Explicit advective transport of a scalar (tracer concentration, temperature, ...) in single-phase flow with the
    semidiscrete central-upwind scheme of Kurganov, Noelle and Petrova (SIAM J. Sci. Comput. 23, 2001, pp. 707-740),
    below referred to as KNP, in one, two and three space dimensions.

    Further references:
    - KP:  Kurganov & Petrova (Numer. Math. 88, 2001, pp. 683-729), third-order reconstruction (1D).
    - BMK: Beljadid, Mohammadian & Kurganov (Computers and Fluids 136, 2016, pp. 193-206), central-upwind scheme
           on cell-vertex (= node-centred) grids.

    The class is modelled on ExplicitTransport and uses the same building blocks: the node-centred finite volumes
    that the FiniteVolumePolicy of Element provides via the FiniteVolumeStencil, the variables listed in
    VariableSet_TracerTransfer, and the node-to-node connectivity of the mesh.

    @section equation Equation

        s dc/dt + div( g v c ) - c div( g v ) = sources

    - c : transported variable, by default 'concentration' (see SetTransportedVariable()),
    - v : 'velocity' (volumetric flux per unit area),
    - s : storage coefficient of the element, by default 'porosity',
    - g : flux coefficient of the element, by default 1; see SetCoefficients().

    For the transport of heat, c is the temperature, s the volumetric heat capacity of the fluid-saturated rock and
    g that of the fluid; the temperature front then travels at the velocity g v / s.

    The term with div( g v ) makes the equation one for c rather than for the amount s c: where the velocity field
    is not divergence free, because the fluid is compressed or expands (flow transients) or because fluid is injected
    or withdrawn, fluid that leaves a finite volume carries the value c of that volume and does not change it.
    A uniform c therefore remains uniform in any velocity field.

    @section scheme Scheme

    Unknowns are the averages c_j of c over the finite volumes (FVs), one per node. For FV j with capacity S_j
    (integral of s over the FV, the pore volume by default)

        S_j dc_j/dt = - sum over facets ( +/- H_facet ) + c_j B_j + sources_j                           (KNP 3.14)

    where each facet separates the FVs of its 'inside' and 'outside' node, B_j is the balance of g q over the facets
    of FV j (positive if more leaves than enters), and

        H = ( a+ f(c-) - a- f(c+) ) / ( a+ - a- )  +  a+ a- / ( a+ - a- ) * w * ( c+ - c- )            (KNP 3.15)

    - c-, c+   : values at the facet reconstructed from the inside and from the outside FV, respectively,
    - f(c)     : g q c, with q = thickness * facet area * ( velocity . facet normal ), the volumetric flow across the facet,
    - a+, a-   : one-sided local speeds, max( a, 0 ) and min( a, 0 ) with a = g q / w                  (KNP 3.2)
    - w        : s * thickness * facet area, the storage per unit distance normal to the facet.

    The facets lie inside the finite elements where s, g and the velocity are constant. Thus, there is only a single
    wave speed per facet, one of a+ and a- is zero, and H reduces to g q times the reconstructed upstream value
    (KNP section 3.1, remark 3). The general form of H is implemented nevertheless, because it is what a
    two-phase version needs, where f is nonlinear and both speeds can be non-zero.

    @section reconstruction Reconstruction of c within each FV

    - PIECEWISE_CONSTANT: first-order upwind scheme.

    - LIMITED_LEAST_SQUARES (any dimension, default in 2D and 3D): piecewise linear about the centroid G_j of the FV,
      c_j + grad_j . ( x - G_j ). The gradient is the least-squares fit to the differences between c_j and the values
      of the node neighbours, multiplied by the largest factor in [0,1] for which the reconstructed increments at
      all facets of the FV do not exceed min( c_max - c_j, c_j - c_min ) in magnitude, c_min and c_max being the
      extrema of c_j and its neighbours. This is the limiter of Barth & Jespersen (1989) made symmetric, which
      is what guarantees that the updated values stay within the local bounds (no negative concentrations) for
      any flow direction; see ReconstructLeastSquares(). Like BMK, this reconstructs about the centroid of the FV,
      which differs from the node on irregular meshes and at the model boundary; unlike BMK, who select the
      smallest of several Green-Gauss gradients, it uses a single gradient and a scalar limiter.
      In 1D on a uniform mesh it coincides with MINMOD, theta = 2, away from the boundary.

    - MINMOD (1D only, default in 1D): piecewise linear about the node with the minmod-limited slope of KNP (3.16),

        s_j = minmod( theta * backward difference, central difference, theta * forward difference ),  1 <= theta <= 2.

      theta = 1 is the most diffusive, theta = 2 the sharpest admissible choice. Second-order accurate, TVD.

    - PIECEWISE_QUADRATIC (1D only): third-order accurate, KP section 3.1. A convex combination

        p_j(x) = ( 1 - w_j ) L_j(x) + w_j q_j(x),    0 <= w_j <= 1                                     (KP 3.1)

      of the minmod interpolant L_j and the parabola q_j through the averages of the FV and its two neighbours (KP 2.17).
      The weight w_j (KP 3.3) is chosen such that no new extrema arise at the facets. It is 1 at local extrema of the
      data, where the parabola is therefore not limited: the number of extrema does not increase, but the scheme is
      not TVD and over- and undershoots occur next to discontinuities (KP figure 4.1).
      SetExtremaLimiter() activates the additional limiter KP (4.4), which reduces them at the price of more
      numerical dissipation.

    In the 1D-only reconstructions, the FVs at the model boundary, which have a single neighbour, are piecewise constant.

    The values that the scheme transports are averages over the FVs. For first and second order they may be
    identified with the values at the nodes; for third-order accuracy they must not: initial conditions should be
    assigned as FV averages and results be interpreted as such.

    Only one flux is evaluated per facet (at its integration point). In 2D and 3D this limits the accuracy to
    second order, whatever the reconstruction.

    @section time Time integration

    Strong-stability-preserving (TVD) Runge-Kutta methods of order 1 to 3 (KNP section 3.1, remark 6), the stages of
    which are convex combinations of forward Euler steps. The order should match that of the reconstruction.

    Time increment: CFL number * min_j ( S_j / outflow of g q from FV j ). KNP use a CFL number of 0.475.
    Fluid displaced by injected fluid counts as outflow. Without flow there is no limit: sources of the transported
    quantity are then applied in a single step.

    @section boundaries Boundary conditions

    - Nodes with a Dirichlet flag (DIRICH) on the transported variable keep their value.
    - At all other nodes on the model boundary, the flow across the boundary is minus the balance of the facet flows
      of the truncated FV (the term c_j B_j above): outflow carries the value of the FV, and so does inflow.

    @section sources Flow transients and sources

    Everything that varies in time is taken from the variables of the model, each time AdvectVariable() is called:

    - 'velocity': the volumetric flows across the facets are recomputed.
    - Fluid that is stored in or released from a FV needs no input: it is accounted for by the term c_j B_j.
    - Fluid sources and sinks, SetFluidSourceVariable(): an ELEMENT variable holding the volumetric rate per unit
      bulk volume [m3 m-3 s-1] (e.g. 'fluid volume source'), which is distributed among the FVs according to the
      sector volumes, or a NODE variable holding the volumetric rate into the FV [m3 s-1].
      Negative values (withdrawal): the fluid leaves with the value c_j, which does not change c_j; nothing is done.
      Positive values (injection): the injected fluid has the value given by the variable named with
      SetInjectedValueVariable() (NODE or ELEMENT placement), and contributes g Q ( c_injected - c_j ).
      Without such a variable the injected fluid has the value c_j, and again nothing is done.
    - Sources of the transported quantity itself (e.g. heat production, reaction), SetSourceVariable(): ELEMENT
      variable, rate per unit bulk volume, or NODE variable, rate into the FV.

    The fluid sources are expected to be the ones that the velocity field was computed with; the scheme does not
    check this. The storage and flux coefficients are evaluated in SetCoefficients() only; call it again if they change.

    @section KurganovSinglePhase_Transport_h_limitations Limitations

    - The target region must be the complete model (no halo stencils).
    - MINMOD and PIECEWISE_QUADRATIC are restricted to 1D, and their formal order of accuracy has only been verified
      on uniform meshes; the parabola of KP (2.17) presumes a uniform spacing.
    - No diffusion or dispersion.

    @date 4/12/2026
*/
template<uint32_t dim>
class KurganovSinglePhase_Transport : public variables::VariableSet_TracerTransfer {
  public:
    /// reconstruction of the transported variable within the finite volumes
    enum class Reconstruction { PIECEWISE_CONSTANT,     ///< first-order accurate in space (upwind)
                                MINMOD,                 ///< 1D: piecewise linear with minmod limiter, second-order accurate
                                PIECEWISE_QUADRATIC,    ///< 1D: non-oscillatory parabolas of Kurganov & Petrova, third-order accurate
                                LIMITED_LEAST_SQUARES };///< any dimension: least-squares gradient with symmetric Barth-Jespersen limiter, second-order accurate
    /// strong-stability-preserving (TVD) Runge-Kutta time integration
    enum class TimeIntegration { FORWARD_EULER, SSP_RK2, SSP_RK3 };

    /// coefficient that is constant within each element
    typedef std::function<double( const Element<dim>& )>  ElementCoefficient;

    /// shorthand to get to variable names
    const VariableSet_TracerTransfer&  Notation;

    /// initialises FV properties and the volumetric flows across the facets from the current 'velocity'
    KurganovSinglePhase_Transport( Model<dim>&, const std::string& target_region );

    // SETTINGS

    /// default: MINMOD with theta = 2 in 1D, LIMITED_LEAST_SQUARES in 2D and 3D;
    /// theta is the parameter of the minmod limiter (KP use theta = 1 with PIECEWISE_QUADRATIC)
    void SetReconstruction( Reconstruction, double theta=2. );
    /// PIECEWISE_QUADRATIC only: limiter KP (4.4) at local extrema with exponent alpha >= 1 (KP use 10); alpha = 0 switches it off (default)
    void SetExtremaLimiter( double alpha );
    /// default: SSP_RK2
    void SetTimeIntegration( TimeIntegration );
    /// default: 0.475
    void SetCFL( double cfl );
    /// reports the number of steps etc. to the standard output (default: false)
    void SetVerbose( bool );

    /// scalar node variable that is transported (default: 'concentration')
    void SetTransportedVariable( const std::string& variable_name );
    /// storage coefficient s (default: 'porosity') and flux coefficient g (default: 1) of the elements;
    /// for heat: volumetric heat capacity of the fluid-saturated rock, and of the fluid
    void SetCoefficients( const ElementCoefficient& storage, const ElementCoefficient& flux );

    Reconstruction   GetReconstruction() const  { return reconstruction_; }
    TimeIntegration  GetTimeIntegration() const { return time_integration_; }
    double           Theta() const              { return theta_; }
    double           ExtremaLimiter() const     { return extrema_alpha_; }
    double           CFL() const                { return cfl_; }

    // SOURCES

    /// name of the variable with the fluid sources (> 0) and sinks (< 0); ELEMENT: volumetric rate per unit bulk
    /// volume, NODE: volumetric rate into the finite volume. An empty name switches the fluid sources off.
    void SetFluidSourceVariable( const std::string& variable_name );
    /// name of the NODE or ELEMENT variable with the value of the transported variable in the injected fluid;
    /// empty name: the injected fluid has the value of the finite volume that it enters
    void SetInjectedValueVariable( const std::string& variable_name );
    /// name of the variable with the sources of the transported quantity itself; ELEMENT: rate per unit bulk volume,
    /// NODE: rate into the finite volume. An empty name switches these sources off.
    void SetSourceVariable( const std::string& variable_name );

    // COMPUTATION

    /// recomputes the volumetric flows across the facets and their balances from 'velocity'. AdvectVariable() does
    /// this itself; call it to obtain TimeIncrement() or the flow diagnostics for a velocity that has just changed.
    void UpdateVolumetricFlows();
    /// reads the source variables; as for UpdateVolumetricFlows(), AdvectVariable() does this itself
    void UpdateSources();

    /// largest stable time increment for the current volumetric flows
    double TimeIncrement() const;

    /// advances the transported variable over the time interval in as many steps as needed;
    /// @return number of steps taken, 0 if there is neither flow nor a source
    size_t AdvectVariable( double time_interval );

    // DIAGNOSTICS

    /// volumetric flow into the region across the model boundary [m3/s]; sum of the net inflows of the FVs at the
    /// boundary: in a FV with both in- and outflow across the boundary (edges and corners in oblique flow) only
    /// the net flow counts. The same applies to the cumulative in- and outflow below.
    double IncomingVolumetricFlow() const;
    /// volumetric flow out of the region across the model boundary [m3/s], positive; net per FV as above
    double OutgoingVolumetricFlow() const;
    /// sum over all FVs of capacity times transported variable (amount of tracer, heat content, ...)
    double TracerContent() const;
    /// amount that entered across the model boundary since construction or the last reset
    double CumulativeTracerInflow() const  { return cumulative_inflow_; }
    /// amount that left across the model boundary since construction or the last reset, positive
    double CumulativeTracerOutflow() const { return cumulative_outflow_; }
    /// amount supplied by the sources and by the storage or release of fluid in the interior (signed)
    double CumulativeSourceInput() const   { return cumulative_source_; }
    void   ResetCumulativeTracerFlows()    { cumulative_inflow_ = cumulative_outflow_ = cumulative_source_ = 0.; }
    /// capacity S_j of the FV of the node with the given region index
    double Capacity( size_t region_node_index ) const { return capacity_[region_node_index]; }

    /// multivariable minmod function, KNP (2.8)
    static double Minmod( double a, double b, double c );

  private:
    /// geometry and flow of a facet which do not change during the transport
    struct Facet {
        size_t  inside       = 0;          ///< region index of the node on the inside
        size_t  outside      = 0;          ///< region index of the node on the outside
        double  position[dim] = {};        ///< of the integration point of the facet
        double  storage      = 0.;         ///< w = s * thickness * facet area
        double  coefficient  = 1.;         ///< g
        double  flow         = 0.;         ///< q, volumetric flow from the inside to the outside FV
        Element<dim>*  element     = nullptr;
        uint32_t       local_facet = 0U;
    };
    /// a source variable and where it is stored
    struct SourceVariable { bool active = false;  bool at_nodes = false;  csmp::Index key; };
    SourceVariable  MakeSourceVariable( const std::string& variable_name, const char* caller ) const;

    /// collects the facets, capacities, centroids and neighbours of the FVs
    void InitializeGeometry();

    /// coefficients of the reconstruction of c in all FVs
    void Reconstruct( const std::vector<double>& c );
    void ReconstructAlongLine( const std::vector<double>& c );      ///< MINMOD and PIECEWISE_QUADRATIC
    void ReconstructLeastSquares( const std::vector<double>& c );   ///< LIMITED_LEAST_SQUARES

    /// value of the reconstruction in FV j at the given position
    double ReconstructedValue( size_t j, const double* position, const std::vector<double>& c ) const;

    /// numerical flux across a facet, KNP (3.15)
    double NumericalFlux( const Facet&, const std::vector<double>& c ) const;

    /// semidiscrete scheme KNP (3.14); also returns the rates of supply across the model boundary and from sources
    void RateOfChange( const std::vector<double>& c, std::vector<double>& dcdt,
                       double& inflow_rate, double& outflow_rate, double& source_rate );

    /// one Runge-Kutta step
    void Step( double delta_t );

    /// transfer between the model and the work vector
    void ReadTransportedVariable();
    void StoreTransportedVariable() const;


  private:
    Model<dim>&   model_;
    Region<dim>&  subdomain_;

    Reconstruction   reconstruction_   = ( dim == 1U ) ? Reconstruction::MINMOD : Reconstruction::LIMITED_LEAST_SQUARES;
    TimeIntegration  time_integration_ = TimeIntegration::SSP_RK2;
    double  theta_   = 2.;
    double  extrema_alpha_ = 0.;
    double  cfl_     = 0.475;
    bool    verbose_ = false;

    csmp::Index         transported_key_;
    ElementCoefficient  storage_coefficient_, flux_coefficient_;

    std::vector<Facet>        facets_;
    SourceVariable       fluid_source_variable_, injected_value_variable_, source_variable_;
    std::vector<double>  node_flux_coefficient_;  ///< sector-volume weighted mean of g over the FV
    std::vector<double>  injection_rate_;         ///< g Q of the fluid injected into the FV
    std::vector<double>  injection_supply_;       ///< g Q c_injected
    std::vector<double>  source_;                 ///< rate of supply of the transported quantity to the FV
    bool                 has_sources_ = false;    ///< any of the three arrays above is non-zero

    // per node of the region, in the order of the region's node container
    std::vector<double>  capacity_;        ///< S_j
    std::vector<double>  flow_balance_;    ///< sum of the facet flows q leaving the FV
    std::vector<double>  flux_balance_;    ///< B_j, sum of g q leaving the FV
    std::vector<double>  outflow_;         ///< total outflow of g q from the FV, including across the boundary and into storage
    std::vector<bool>    at_boundary_, fixed_;
    std::vector<double>  position_;        ///< dim coordinates per node
    std::vector<double>  centroid_;        ///< dim coordinates per FV
    std::vector<size_t>  lower_, upper_;   ///< 1D: region indices of the neighbours with the smaller and the larger coordinate
    std::vector<size_t>  neighbour_begin_, neighbours_;   ///< node neighbours of node j: neighbours_[ neighbour_begin_[j] .. neighbour_begin_[j+1] )
    std::vector<size_t>  facet_begin_, facets_of_node_;   ///< facets of FV j, same layout
    std::vector<double>  least_squares_inverse_;          ///< dim*dim entries per node; all zero where the gradient is not determined
    std::vector<double>  c_, c1_, c2_, rate_;
    // reconstruction in FV j:  c_j + offset_[j] + slope_[j] . dx + curvature_[j] dx^2,
    // with dx = x - x_j (MINMOD, PIECEWISE_QUADRATIC) or dx = x - G_j (LIMITED_LEAST_SQUARES)
    std::vector<double>  slope_;           ///< dim entries per node
    std::vector<double>  offset_, curvature_;          ///< non-zero for PIECEWISE_QUADRATIC only
    std::vector<double>  linear_slope_, central_slope_, second_difference_; ///< work space of the quadratic reconstruction

    double  cumulative_inflow_  = 0.;
    double  cumulative_outflow_ = 0.;
    double  cumulative_source_  = 0.;
};

} // end csmp

#endif /* CSMP_KURGANOV_SINGLE_PHASE_TRANSPORT_H */
