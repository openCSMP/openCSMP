// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef STENCIL_PROCESSOR_H
#define STENCIL_PROCESSOR_H

#include "CSMP_definitions.h"
#include "DenseMatrix.h"

namespace csmp {

class FV_Parameter;
template<uint32_t>  class Element;
template<uint32_t>  class TwoPhaseModel;

template<uint32_t dim>
struct StencilProcessor {
    ~StencilProcessor();
    /// advection only
    StencilProcessor( const csmp::Index& adv1_key,    // the advected nodal property
                      const csmp::Index& velo_key,    // transport velocity
                      const csmp::Index& src_key,     // nodal source  
                      const csmp::Index& velo_mult_key); // velocity multiplier

    /// advection and diffusion
    StencilProcessor( const csmp::Index& adv1_key,          // the advected nodal property
                      const csmp::Index& velo_key,          // the Darcian transport velocity
                      const csmp::Index& diffusivity_key,   // diffusivity of adv. prop.
                      const csmp::Index& src_key,           // nodal source  
                      const csmp::Index& velo_mult_key);    // velocity multiplier

    StencilProcessor( const StencilProcessor& tfs );

    /// Advection Diffusion Equation

    /// first-order scheme for advection-diffusion equation:  sector volumes, advected variable values, and facet fluxes
    void InitializeFirstOrder(const FV_Parameter& param,
                              const Element<dim>& e ,
                              const VARIABLE_TYPE &vt=SCALAR, uint32_t var_comp_nr=0);
    
    /// Computes Flux Mismatch for FVs at the Boundaries
    void ComputeBoundaryFluxMismatch(const FV_Parameter& param, const Element<dim>& e);
     
    /// second-order scheme for advection-diffusion equation: sector volumes, advected variable values, facet fluxes, and facet advected variable values
    void InitializeSecondOrder( const FV_Parameter& param,
                                const Element<dim>& e );

    /// second-order in time scheme for advection-diffusion equation: advected variable values at nodes and interpolated to facets
    void InitializeAdvectedVariableValues( const Element<dim>& e );

    /// Bijective mapping (Matthai et al. 2009, eqs. 6, 7, 19): with a vector of the advected variable mapped from the
    /// finite-volume to the finite-element space (one value per node of the region, in the order of Node::Idx()),
    /// these values are interpolated to the facet integration points in place of the finite-volume values.
    /// Upstream, minimum and maximum values remain those of the finite volumes. nullptr switches this off.
    void InterpolateMappedValues( const std::vector<double>* mapped_values ) noexcept { mapped_values_ = mapped_values; }

    /// advected variable interpolated to the (first) integration point of the facet, see InterpolateMappedValues()
    double AdvectedVariableAtFacet( const Element<dim>& e, uint32_t facet ) const;


    /// for advection (isat1)
    void IsotropicallyLimitTransportProperties( const Element<dim>& e, const std::vector<std::pair<double,double> >& SMINMAX );

    void ApplyLeastSquareMethodToLimitTransportProperties( const Element<dim>& e,
                                                           const std::vector<std::pair<double,double> >& SMINMAX,
                                                           const csmp::Index& mass_center_key,
                                                           const csmp::Index& grad_sn_key,
                                                           const csmp::Index& grad_sn_limiter_key );

    /// second-order version
    double   LimitExplicitSourceTerm( const Element<dim>& e,
                                  const std::vector<std::pair<double,double> >& SMINMAX,
                                  double inside_var_value,
                                  double outside_var_value,
                                  double psi_dash_f,        // average value at facet
                                  double flux );

    /// theta-limiting (in time)
    void EvaluateThetaValues( const Element<dim>& e,
                              const std::vector<double>&  FVPOREVOL, // vols of FV's
                              const std::vector<double>&  SAT0, // advected variable value at t0
                              const std::vector<std::vector<double> >& FACETFLUXES0, // old timestep
                              const std::vector<std::vector<double> >& LTDSATS0,     // old timestep
                              double time_increment,
                              bool  use_max_theta,
                              const std::vector<double>* theta_floor = nullptr ); // lower bound of theta, per node

    /// Incompressible Two Phase Flow Equation


    /// first-order scheme for two phase flow ( linearazed form ): as in reference documentation
    void AccumulateImplicitTwoPhaseSolution1( const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm );

    /// second-order scheme for two phase flow ( linearized form ): as in InitializeSecondOrder for single phase
    void AccumulateImplicitTwoPhaseSolution2( const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm );

    /// first-order scheme for two-phase flow ( nonlinear Newton Raphson approach ):
    void AccumulateImplicitTwoPhaseSolution1_NonlinearNewtonRaphson( const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm,
                                              bool with_gravity_forces,
                                              bool with_capillary_spreading);

    /// second-order scheme for two-phase flow ( nonlinear Newton Raphson approach, standart limiter ):
    void AccumulateImplicitTwoPhaseSolution2_NonlinearNewtonRaphson( const std::vector<std::pair<double,double> >& SMINMAX,
                                              const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm,
                                              bool with_gravity_forces,
                                              bool with_capillary_spreading);


    /// second-order scheme for two-phase flow ( nonlinear Newton Raphson approach, lsm gradient limiter ):
    void AccumulateImplicitTwoPhaseSolution2_NonlinearNewtonRaphson( const std::vector<std::pair<double,double> >& SMINMAX,
                                              const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm,
                                              bool with_gravity_forces,
                                              bool with_capillary_spreading,
                                              const csmp::Index& mass_center_key,
                                              const csmp::Index& grad_sn_key,
                                              const csmp::Index& grad_sn_limiter_key);

    /// inflow & outflow boundary correction for two-phase flow
    void CorrectImplicitTwoPhaseSolutionAtBoundary_NonlinearNewtonRaphson(const FV_Parameter& param,
                                              const Element<dim>& e,
                                              TwoPhaseModel<dim>& relperm,
                                              uint32_t pnid,
                                              double& flux,
                                              bool with_gravity_forces,
                                              bool with_capillary_spreading);


     void Out() const;
    
    // public variables   
    size_t                eidx_;               ///< local array index for the stencil
    double                diff_coeff_, velo_mult_;
    std::vector<double>   sector_pore_volume_; ///< the volume of each finite-volume sector multiplied by its porosity
    std::vector<double>   facet_flux_;         ///< scalar volume flux across finite-volume facets
    std::vector<double>   facet_flux_rhs_;
    std::vector<uint32_t> upstream_node_;      ///< inside or outside node local index

    // interpolated values of advected quantity at facet integration points
    std::vector<double>  psi1_,      ///< transported variable at t+dt
                         ipsi1_,     ///< interpolated transported variable (t+dt) (can be limited)
                         theta_;     ///< limiter values for each FV facet
                           
    // fluid sources (+) or sinks (-) due to deviations from conservative fluxes
    std::vector<double>  nodal_src_; ///< nodal source/sink term
    std::vector<double>  src_;       ///< sector / divergece related sources for lhs
    std::vector<double>  rhs_src_;   ///< sector / divergece related sources for rhs
    /// node position w.r.t. the finite volume facet normal
    mutable uint32_t     inside_node_, outside_node_;
     
    // variable keys 
    csmp::Index            adv1_key_;      ///<  advected nodal quantity at t + dt
    csmp::Index            vel_key_;       ///< transport velocity at t
    csmp::Index            diff_key_;      ///<  diffusivity of advected nodal quantity
    csmp::Index            src_key_;       ///<   nodal source   
    csmp::Index            velo_mult_key_; ///< velocity multiplier key
    DenseMatrix<DM_MIN>    DN_,DNT_, dpcds_grad_;
    const std::vector<double>*   mapped_values_ = nullptr; ///< advected variable in the finite-element space, see InterpolateMappedValues()
    mutable std::vector<double>  facet_N_;                 ///< interpolation functions at a facet integration point
    std::vector<double>  dpcdsn_, dsdn_; ///< capillary pressure and saturation gradients

  private:
    StencilProcessor();
    StencilProcessor& operator=( const StencilProcessor& tfs );
};





/**
 
@class StencilProcessor  StencilProcessor "generic_node_centered_finite_volumes\StencilProcessor.h"
@author S.K. Matthaei
@date 2004

@section StencilProcessor_h_motivation Motivation
 

When visiting the edges of each finite element, this object deals with
the accumulation of the fluxes, saturations etc. for the transport
schemes. 
*/


} // namespace csmp

#endif




























