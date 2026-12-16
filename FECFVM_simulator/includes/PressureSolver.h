// SPDX-FileCopyrightText: © 2026 The openCSMP project
//
// SPDX-License-Identifier: LGPL-3.0-only

#ifndef PRESSURE_SOLVER_H
#define PRESSURE_SOLVER_H

#include "PDE_Integrator.h"
#include "NumIntegral_dNT_lhsop_dN_dV.h"
#include "NumIntegral_dNT_op_dV.h"
#include "PointSource_rhsop.h"

#ifdef CSMP_WITH_SAMG_SOLVER
#include "SAMG_Solver.h"
#include "SAMG_Settings.h"
#else
#include "LinearSolver.h"
#endif

namespace csmp {

template<uint32_t> class Model;

/**
    Finite element integrator of the pressure equation of incompressible two-phase flow,

      div( lambda_t k grad p ) = q + gravity term + capillary term ,

    (Eqs. 9 and 13 of Bazr-Afkan et al., 2014; full reference in Generic2P2D_IMPES_Simulator), assembled from the
    operators for the 'total mobility', the 'gravity term', the 'capillary term' and the 'nodal fluid volume source'.
    The gravity and capillary operators are added if these forces are enabled.
    The linear solver is SAMG if it is built, otherwise the default solver of the library (LinearSolver.h); with PETSc
    it is set to GMRES with algebraic multigrid preconditioning (GAMG), see the constructor for the reason.

    @attention requires a mesh of isoparametric elements
*/
template<uint32_t dim, template<uint32_t> class CELL>
class PressureSolver : public PDE_Integrator<dim,CELL>
  {
  public:
      PressureSolver( Model<dim>&, bool with_gravity, bool with_capillary );
      ~PressureSolver() override;

#ifdef CSMP_WITH_SAMG_SOLVER
      SAMG_Settings& PressureSolverSettings();
#endif

  protected:
#ifdef CSMP_WITH_SAMG_SOLVER
      SAMG_Settings  settings_;
      SAMG_Solver    solver_;
#else
      CSMP_DEFAULT_LINEAR_SOLVER  solver_;
#endif
      NumIntegral_dNT_lhsop_dN_dV<dim,CELL>  total_mobility_;
      NumIntegral_dNT_op_dV<dim,CELL>        gravity_term_,
                                             capillary_term_;
      PointSource_rhsop<dim,CELL>            nodal_source_;
  };

} // end csmp

#endif
