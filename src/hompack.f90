module hompack
!! Public interface of the library: find zeros or fixed points of nonlinear systems, or
!! track zero curves, with globally convergent homotopy methods.
!!
!! This is the only module that programs need to use. The other modules of the library are
!! internal, and may change without notice.
!!
!! Each method has a solver type: [[nf_solver]], [[df_solver]] and [[qf_solver]] for dense
!! Jacobians, and [[ns_solver]], [[ds_solver]] and [[qs_solver]] for sparse ones. The settings
!! are in a configuration type, shared by the dense and the sparse solver of each method:
!! [[nf_config]], [[df_config]] and [[qf_config]]. All solvers extend
!! [[hompack_solver_base]], which provides `solve` and `restart`, so code that drives a solve
!! can be written once for all methods.
!!
!! A solver is initialized with a problem type and the user callbacks, held by
!! [[xf_callbacks]] or [[xs_callbacks]], and then solves the problem from a given point:
!!
!!```fortran
!! use hompack, only: dp, xf_callbacks, nf_solver, hompack_status, hompack_result, &
!!                    HOMPACK_PROBLEM_ZERO_FIND
!!
!! callbacks%f => my_f
!! status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n)
!! result = solver%solve(x0)
!!```

   use hompack_kinds, only: dp
   use hompack_problem, only: xf_callbacks, xs_callbacks, f_t, fjac_t, fjacs_t, rho_t, &
                              rhojac_t, rhojacs_t, rhoa_t, monitor_t, &
                              HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, &
                              HOMPACK_PROBLEM_ZERO_FIND, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_status_codes, only: hompack_status, HOMPACK_STATUS_TABLE, HOMPACK_NONE, &
                                   HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, &
                                   HOMPACK_ITER_LIMIT, HOMPACK_RANK_LOSS, &
                                   HOMPACK_LOST_CURVE, HOMPACK_NEWTON_FAILED, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, &
                                   HOMPACK_CALLBACK_ERROR, HOMPACK_INTERNAL_ERROR, &
                                   HOMPACK_STOPPED, HOMPACK_NONFINITE, HOMPACK_INACCURATE, &
                                   HOMPACK_LINEAR_FAILED
   use hompack_solver, only: hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: step_bounds
   use hompack_normal_flow, only: nf_config, nf_step_bounds
   use hompack_ode_tracker, only: df_config
   use hompack_augmented, only: qf_config
   use hompack_sparse_linearization, only: HOMPACK_LINEAR_DIRECT, HOMPACK_LINEAR_ITERATIVE
   use hompack_nf, only: nf_solver
   use hompack_df, only: df_solver
   use hompack_qf, only: qf_solver
   use hompack_ds, only: ds_solver
   use hompack_ns, only: ns_solver
   use hompack_qs, only: qs_solver
   implicit none
   private

   ! Kind of the real arguments
   public :: dp

   ! Problem definition
   public :: xf_callbacks, xs_callbacks
   public :: f_t, fjac_t, fjacs_t, rho_t, rhojac_t, rhojacs_t, rhoa_t, monitor_t
   public :: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
             HOMPACK_PROBLEM_CURVE_TRACK

   ! Outcome of the operations
   public :: hompack_solver_base, hompack_status, hompack_result, HOMPACK_STATUS_TABLE
   public :: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
             HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, HOMPACK_NEWTON_FAILED, &
             HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, &
             HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, HOMPACK_NONFINITE, HOMPACK_INACCURATE, &
             HOMPACK_LINEAR_FAILED

   ! Solvers
   public :: nf_solver, nf_config, nf_step_bounds
   public :: df_solver, df_config
   public :: qf_solver, qf_config, step_bounds
   public :: ns_solver, ds_solver, qs_solver
   public :: HOMPACK_LINEAR_DIRECT, HOMPACK_LINEAR_ITERATIVE

end module hompack
