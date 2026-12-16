module hompack_ds_capi
!! C bindings for the [[hompack_ds]] object interface. Everything that does not depend on
!! the method is in [[hompack_capi]].

   use iso_c_binding, only: c_associated, c_funptr, c_int, c_ptr
   use hompack_capi, only: capi_context, create_handle, destroy_handle, get_context, &
                           prepare_f_init, prepare_rho_init, convert_pattern, solve_handle, &
                           restart_handle, message_handle, store_init_status
   use hompack_problem, only: HOMPACK_PROBLEM_CURVE_TRACK, xs_callbacks
   use hompack_status_codes, only: HOMPACK_INPUT_ERROR, HOMPACK_SUCCESS, hompack_status
   use hompack_ode_tracker, only: df_config
   use hompack_ds, only: ds_solver
   use hompack_df_capi, only: df_config_from_c, df_config_to_c
   implicit none
   private

   public :: hompack_ds_create
   public :: hompack_ds_destroy
   public :: hompack_ds_config_defaults
   public :: hompack_ds_init_f
   public :: hompack_ds_init_rho
   public :: hompack_ds_solve
   public :: hompack_ds_restart
   public :: hompack_ds_get_config
   public :: hompack_ds_message

contains

   function hompack_ds_create() result(handle) bind(C)
   !! Create an uninitialized solver object. It must be released with [[hompack_ds_destroy]].

      type(c_ptr) :: handle
         !! Opaque solver handle, or null if the allocation fails.

      type(ds_solver) :: solver

      handle = create_handle("hompack_ds", solver)

   end function hompack_ds_create

   subroutine hompack_ds_destroy(handle) bind(C)
   !! Release a solver object and all its state.

      type(c_ptr), value :: handle
         !! Solver handle. A null handle is ignored.

      call destroy_handle(handle)

   end subroutine hompack_ds_destroy

   subroutine hompack_ds_config_defaults(config_ptr) bind(C)
   !! Populate a C configuration with the default values.

      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_ds_config`. A null pointer is ignored.

      type(df_config) :: config

      if (.not. c_associated(config_ptr)) return
      call df_config_to_c(config, config_ptr)

   end subroutine hompack_ds_config_defaults

   function hompack_ds_init_f(handle, problem_type, n, row_ptr, col_ind, linear_solver, f, &
                              fjacs, monitor, data, config_ptr) result(code) bind(C)
   !! Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
   !! A failed call leaves the solver uninitialized.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]].
      integer(c_int), value :: problem_type
         !! `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
      integer(c_int), value :: n
         !! Problem dimension, at least 1.
      type(c_ptr), value :: row_ptr
         !! Pointer to the position of the first nonzero of each row, starting at 0, `n + 1`
         !! values.
      type(c_ptr), value :: col_ind
         !! Pointer to the column of each nonzero, starting at 0, `row_ptr[n]` values.
      integer(c_int), value :: linear_solver
         !! `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
      type(c_funptr), value :: f
         !! C function of type `hompack_f_fn`.
      type(c_funptr), value :: fjacs
         !! C function of type `hompack_fjacs_fn`, or null to use finite differences.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_ds_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      type(capi_context), pointer :: context
      type(xs_callbacks) :: callbacks

      code = HOMPACK_INPUT_ERROR
      if (.not. prepare_f_init(handle, problem_type, f, fjacs, monitor, data, context, &
                               callbacks)) return
      code = finish_init(context, callbacks, int(problem_type), int(n), row_ptr, &
                         col_ind, int(linear_solver), config_ptr)

   end function hompack_ds_init_f

   function hompack_ds_init_rho(handle, n, dima, row_ptr, col_ind, linear_solver, rho, &
                                rhojacs, rhoa, monitor, data, config_ptr) result(code) bind(C)
   !! Initialize or reinitialize a solver for tracking the zero curve of a homotopy
   !! map. A failed call leaves the solver uninitialized.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]].
      integer(c_int), value :: n
         !! Problem dimension, at least 1.
      integer(c_int), value :: dima
         !! Dimension of the parameter vector `a`, at least 1.
      type(c_ptr), value :: row_ptr
         !! Pointer to the position of the first nonzero of each row, starting at 0, `n + 1`
         !! values.
      type(c_ptr), value :: col_ind
         !! Pointer to the column of each nonzero, starting at 0, `row_ptr[n]` values.
      integer(c_int), value :: linear_solver
         !! `HOMPACK_LINEAR_DIRECT` or `HOMPACK_LINEAR_ITERATIVE`.
      type(c_funptr), value :: rho
         !! C function of type `hompack_rho_fn`.
      type(c_funptr), value :: rhojacs
         !! C function of type `hompack_rhojacs_fn`, or null to use finite differences.
      type(c_funptr), value :: rhoa
         !! C function of type `hompack_rhoa_fn`, or null to keep `a` fixed.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_ds_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      type(capi_context), pointer :: context
      type(xs_callbacks) :: callbacks

      code = HOMPACK_INPUT_ERROR
      if (.not. prepare_rho_init(handle, rho, rhojacs, monitor, data, context, callbacks, &
                                 rhoa)) return
      code = finish_init(context, callbacks, HOMPACK_PROBLEM_CURVE_TRACK, int(n), row_ptr, &
                         col_ind, int(linear_solver), config_ptr, dima=int(dima))

   end function hompack_ds_init_rho

   function hompack_ds_solve(handle, x0_ptr, a_ptr, x_ptr, result_ptr) result(code) bind(C)
   !! Solve an initialized problem from the supplied initial point. Each call starts
   !! anew; use the `restart` function to continue the previous one.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]].
      type(c_ptr), value :: x0_ptr
         !! Pointer to the initial point, `n` values.
      type(c_ptr), value :: a_ptr
         !! Pointer to the parameter vector `a`, `dima` values, for curve tracking; null
         !! otherwise.
      type(c_ptr), value :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), value :: result_ptr
         !! Pointer to a `hompack_result`, or null.
      integer(c_int) :: code
         !! Status code.

      code = solve_handle(handle, x0_ptr, a_ptr, x_ptr, result_ptr)

   end function hompack_ds_solve

   function hompack_ds_restart(handle, x_ptr, result_ptr) result(code) bind(C)
   !! Continue a solve that ended with `HOMPACK_TOL_INCREASED` or `HOMPACK_ITER_LIMIT`.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]].
      type(c_ptr), value :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), value :: result_ptr
         !! Pointer to a `hompack_result`, or null.
      integer(c_int) :: code
         !! Status code.

      code = restart_handle(handle, x_ptr, result_ptr)

   end function hompack_ds_restart

   function hompack_ds_get_config(handle, config_ptr) result(code) bind(C)
   !! Copy the configuration currently in effect. It does not change the status message of
   !! the solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]].
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_ds_config`.
      integer(c_int) :: code
         !! `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if an argument is null or the
         !! solver is not initialized.

      type(capi_context), pointer :: context

      code = HOMPACK_INPUT_ERROR
      if (.not. get_context(handle, context)) return
      if (.not. c_associated(config_ptr)) return
      if (.not. context%solver%initialized) return

      select type (solver => context%solver)
      type is (ds_solver)
         call df_config_to_c(solver%config, config_ptr)
         code = HOMPACK_SUCCESS
      end select

   end function hompack_ds_get_config

   function hompack_ds_message(handle) result(message) bind(C)
   !! Return the message of the most recent operation on a solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_ds_create]]. May be null.
      type(c_ptr) :: message
         !! Pointer to a NUL-terminated string owned by the solver, or to a static message
         !! if `handle` is null.

      message = message_handle(handle)

   end function hompack_ds_message

   ! --------------------------------------------------------------------------------------
   ! Helpers
   ! --------------------------------------------------------------------------------------

   integer(c_int) function finish_init(context, callbacks, problem_type, n, row_ptr_c, &
                                       col_ind_c, linear_solver, config_ptr, dima) result(code)
   !! Initialize the Fortran solver and store the resulting status.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      type(xs_callbacks), intent(in) :: callbacks
         !! Fortran callbacks of the solver.
      integer, intent(in) :: problem_type
         !! Problem type.
      integer, intent(in) :: n
         !! Problem dimension.
      type(c_ptr), intent(in) :: row_ptr_c
         !! Pointer to the position of the first nonzero of each row, starting at 0.
      type(c_ptr), intent(in) :: col_ind_c
         !! Pointer to the column of each nonzero, starting at 0.
      integer, intent(in) :: linear_solver
         !! Linear solver.
      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_ds_config`, or null to use the defaults.
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector `a`, for curve-tracking problems.

      type(df_config) :: config
      type(hompack_status) :: status
      integer, allocatable :: row_ptr(:), col_ind(:)

      if (.not. convert_pattern(context, problem_type, n, row_ptr_c, col_ind_c, row_ptr, &
                                col_ind, code)) return
      if (c_associated(config_ptr)) call df_config_from_c(config_ptr, config)

      code = HOMPACK_INPUT_ERROR
      select type (solver => context%solver)
      type is (ds_solver)
         status = solver%initialize(problem_type, callbacks, n, row_ptr, col_ind, dima=dima, &
                                    config=config, linear_solver=linear_solver)
         code = store_init_status(context, problem_type, status)
      end select

   end function finish_init

end module hompack_ds_capi
