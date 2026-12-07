// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

//
//  Tractions_Example.h
//  CSMP_API_library2025
//
//  Created by Stephan Matthai on 31/8/2025.
//

#ifndef CSMP_TRACTIONS_EXAMPLE_H
#define CSMP_TRACTIONS_EXAMPLE_H

#include "CSMP_definitions.h"
#include "Example.h"
#include <Eigen/Dense>

namespace csmp {

template<uint32_t> class Model;
template<uint32_t> class Point;
template<uint32_t> class Face;

/// return type for data from traction calculation
template<uint32_t dim>
struct ForceAndTorque {
    Eigen::Matrix<double,dim,1> force  = Eigen::Matrix<double,dim,1>::Zero();
    Eigen::Matrix<double,dim,1> torque = Eigen::Matrix<double,dim,1>::Zero();
};

struct TractionResult {
    Eigen::Vector3d velocity;     // sample velocity
    Eigen::Matrix3d gradU;        // estimated velocity gradient
    Eigen::Matrix3d viscousStress; 
    Eigen::Matrix3d cauchyStress;
    Eigen::Vector3d traction;     // total traction
    Eigen::Vector3d tractionNormal;
    Eigen::Vector3d tractionTangential;
};


/**
    Tractions_Example: fluid-induced surface tractions, force and torque acting on a spherical grain.

    1. Eigen-based demonstrations (DragForceOnInclinedPlane(); the Test_*() functions run only in debug builds via assert):
       viscous stress τ = μ(∇u + ∇uᵀ) = 2μD, Cauchy stress σ = −pI + τ, traction t = σ·n on horizontal and 45°-inclined planes.
    2. ANSYS model 'one_sphere_0.45_tetra' (region PORES = fluid, GRAIN = surface of the spherical hole) is read with
       Tractions_Example-variables.txt; steady Darcy flow ∇·(k/μ ∇p) = 0 is solved with p = 2 × 100325 Pa on LEFT and
       p = 100325 Pa on RIGHT (k = 10⁻¹² m², μ = 1.6·10⁻³ Pa·s, φ = 1), velocities are post-processed and written to VTK.
    3. GRAIN is converted into the boundary GRAIN_BOUNDARY; the pressure force Σ p·n·A and the total force F = ∫ σ·n dS
       and torque M = ∫ (x − x₀) × t dS are computed and printed.
 */
class  Tractions_Example : public Example {
  public:
    virtual void Run();
    virtual void Specifications();

  private:
  
    // Verification steps in developing this formulation using CSMP++ and Eigen
    bool Test_NormalStressCalculation();
    bool Test_ViscousShearStressCalculation();
    bool Test_TractionsCalculation();
    bool Test_ComputationOfDragForces();
    bool Test_NoSlipTangentialTractionComputation();

    /// calculation example illustrating the no-slip BC and tensor algebra involved
    void DragForceOnInclinedPlane();
    
    /// demo: rank-one (linear velocity-gradient, ∇u ≈ u_tangent ⊗ n / d) based shear tractions acting on an inclined surface for no-slip boundary conditions
    TractionResult FlowInducedTangentialTraction( const Eigen::Vector3d& u_sample, ///< flow velocity at point above surface
                                                  const Eigen::Vector3d& n,        ///< surface normal
                                                  double d,                        ///< distance from surface along n
                                                  double mu,                       ///< dynamic viscosity
                                                  double p );      ///< fluid pressure at the point
};


/// Face-wise integration of the traction t = σ·n, σ = −pI + μ(∇u + ∇uᵀ), and of its torque contribution (x − x₀) × t, over one boundary Face
template<uint32_t dim>
ForceAndTorque<dim> integrateFluidTractionOnFaceUsingCellBarycentre(
                                            const Face<dim>* face,
                                            const csmp::Index& vel_key,    ///< velocity, gradient taken at the barycentre of the (volumetric) parent element
                                            const csmp::Index& press_key,  ///< fluid pressure (NODE placement), interpolated at the Face integration points
                                            double viscosity,
                                            const Eigen::Matrix<double,dim,1>& obj_centroid );


/// Pressure and viscous tractions (and torque) on a Boundary using face-wise velocity gradients (not used by Run())
template<uint32_t dim>
ForceAndTorque<dim> computeNormalAndShearTractionsOnBoundary( const Model<dim>&, const std::string& region_boundary, double viscosity );



/**
    Computes normal and shear tractions acting on the user defined Boundary in the model as the consequence of the flow of a Newtonian fluid and pressure gradients acting on the boundary surface.
    @note declared only; no definition exists in this example.
 */
template<uint32_t dim>
void computeBoundaryTractions( Model<dim>&, std::string boundary );

/// returns pressure force F_p = Σ p·n·A due to the pressure gradient acting on Boundary 'object'
std::array<double,3u> pressureForceActingOnObject( const Model<3u>&, const std::string& object );




} // csmp

#endif // CSMP_TRACTIONS_EXAMPLE_H
