// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef CSMP_INTEGRATOR_H
#define CSMP_INTEGRATOR_H

#include "IntegralEquation.h"
#include "LinearSolver.h"
#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Settings.h"
#include "SAMG_Solver.h"
#include "SAMG_Exception.h"
#endif

namespace csmp {

class SAMG_Solver;

/**
    Integrator - to solve the linear algebraic system arising from the upwind implicit form of the transport equations.
    
    Operations 
    + IntegrateOver( equation, domain, time )
    + AssignInitialConditions( domain )
    + AssignEssentialConditions( domain )
    + InsertInMatrix()
    + InsertInVector()
    + Solve( solver );
    + PostProcess( domain );
    + OutputResults( domain );
    Attributes
    + SparseMatrix  A_;
    + Vector             rhs_;
    + Vector             x_;
*/
template<uint32_t dim, template<uint32_t> class USER>
class Integrator {
  public:
    /// m=n since solution matrix is square, limits should include permitted tolerances
    Integrator( size_t m_x_n, double lower_limit, double upper_limit );

    /// uses IntegralEquation and Accumulator to build system and Solver to solve it
    void IntegrateOver( double time_increment );
   
    /// transform solver settings from initial use to reuse of settings and previous solution 
    void ReconfigureSolverForRepeatedUse();

  protected:
    // TODO: implemement: void AssignInitialConditions();
    /// rows of the nodes with a prescribed value of the transport variable become identities
    void AssignEssentialConditions();
    
    void SolveLinearAlgebraicSystem();
    
    /// transfer results updating concentration, zeroing out 'new concentration' values, and performing range checks; returns error
    double VerifyAndAssignResults( bool show_range, bool do_range_check );

  private:
    /// shorthand for accessing the class that this is a policy of
    USER<dim>* User() { return static_cast<USER<dim>*>(this); }
    USER<dim> const* User() const { return static_cast<const USER<dim>*>(this); }
#ifdef CSMP_WITH_SAMG_SOLVER
    SAMG_Settings   settings_;
    SAMG_Solver     solver_;
#else
    CSMP_DEFAULT_LINEAR_SOLVER_SETTINGS settings_;
    CSMP_DEFAULT_LINEAR_SOLVER          solver_;
#endif
    const double  upper_limit_, lower_limit_; ///< range in which the result is allowed to vary
};

} // end csmp

#endif /* CSMP_INTEGRATOR_H */


//   void InsertInMatrix( size_t i, siz_t j );
//   void InsertInVector( size_t i );
