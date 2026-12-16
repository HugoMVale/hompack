module hompack_nf_capi
!! C bindings for the [[hompack_nf]] object interface. Everything that does not depend on
!! the method is in [[hompack_capi]].

   use iso_c_binding, only: c_associated, c_double, c_f_pointer, c_funptr, c_int, c_ptr
   use hompack_capi, only: capi_context, create_handle, destroy_handle, get_context, &
                           prepare_f_init, prepare_rho_init, solve_handle, restart_handle, &
                           message_handle, store_init_status
   use hompack_problem, only: HOMPACK_PROBLEM_CURVE_TRACK, xf_callbacks
   use hompack_status_codes, only: HOMPACK_INPUT_ERROR, HOMPACK_SUCCESS, hompack_status
   use hompack_normal_flow, only: nf_config
   use hompack_nf, only: nf_solver
   implicit none
   private

   public :: hompack_nf_create
   public :: hompack_nf_destroy
   public :: hompack_nf_config_defaults
   public :: hompack_nf_init_f
   public :: hompack_nf_init_rho
   public :: hompack_nf_solve
   public :: hompack_nf_restart
   public :: hompack_nf_get_config
   public :: hompack_nf_message

   ! Used by the bindings of `ns`, which has the same configuration
   public :: nf_config_from_c, nf_config_to_c

   type, bind(C) :: nf_config_c
   !! Mirror of `hompack_nf_config`.
      real(c_double) :: track_rtol
         !! Relative error tolerance used while tracking the curve.
      real(c_double) :: track_atol
         !! Absolute error tolerance used while tracking the curve.
      real(c_double) :: answer_rtol
         !! Relative error tolerance for the final solution.
      real(c_double) :: answer_atol
         !! Absolute error tolerance for the final solution.
      real(c_double) :: cursw
         !! Curvature switch.
      real(c_double) :: lideal
         !! Ideal contraction factor of the Newton iteration.
      real(c_double) :: rideal
         !! Ideal residual reduction factor.
      real(c_double) :: dideal
         !! Ideal distance factor.
      real(c_double) :: hmin
         !! Minimum step size.
      real(c_double) :: hmax
         !! Maximum step size.
      real(c_double) :: bmin
         !! Minimum step-size reduction factor.
      real(c_double) :: bmax
         !! Maximum step-size expansion factor.
      real(c_double) :: p
         !! Assumed operating order of the step-size estimate.
      integer(c_int) :: max_steps
         !! Maximum number of steps allowed in the main loop.
   end type nf_config_c

contains

   function hompack_nf_create() result(handle) bind(C)
   !! Create an uninitialized solver object. It must be released with [[hompack_nf_destroy]].

      type(c_ptr) :: handle
         !! Opaque solver handle, or null if the allocation fails.

      type(nf_solver) :: solver

      handle = create_handle("hompack_nf", solver)

   end function hompack_nf_create

   subroutine hompack_nf_destroy(handle) bind(C)
   !! Release a solver object and all its state.

      type(c_ptr), value :: handle
         !! Solver handle. A null handle is ignored.

      call destroy_handle(handle)

   end subroutine hompack_nf_destroy

   subroutine hompack_nf_config_defaults(config_ptr) bind(C)
   !! Populate a C configuration with the default values.

      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`. A null pointer is ignored.

      type(nf_config) :: config

      if (.not. c_associated(config_ptr)) return
      call nf_config_to_c(config, config_ptr)

   end subroutine hompack_nf_config_defaults

   function hompack_nf_init_f(handle, problem_type, n, f, fjac, monitor, data, config_ptr) &
      result(code) bind(C)
   !! Initialize or reinitialize a solver for a fixed-point or zero-finding problem.
   !! A failed call leaves the solver uninitialized.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      integer(c_int), value :: problem_type
         !! `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`.
      integer(c_int), value :: n
         !! Problem dimension, at least 1.
      type(c_funptr), value :: f
         !! C function of type `hompack_f_fn`.
      type(c_funptr), value :: fjac
         !! C function of type `hompack_fjac_fn`, or null to use finite differences.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      type(capi_context), pointer :: context
      type(xf_callbacks) :: callbacks

      code = HOMPACK_INPUT_ERROR
      if (.not. prepare_f_init(handle, problem_type, f, fjac, monitor, data, context, &
                               callbacks)) return
      code = finish_init(context, callbacks, int(problem_type), int(n), config_ptr)

   end function hompack_nf_init_f

   function hompack_nf_init_rho(handle, n, dima, rho, rhojac, monitor, data, config_ptr) &
      result(code) bind(C)
   !! Initialize or reinitialize a solver for tracking the zero curve of a homotopy
   !! map. A failed call leaves the solver uninitialized.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      integer(c_int), value :: n
         !! Problem dimension, at least 1.
      integer(c_int), value :: dima
         !! Dimension of the parameter vector `a`, at least 1.
      type(c_funptr), value :: rho
         !! C function of type `hompack_rho_fn`.
      type(c_funptr), value :: rhojac
         !! C function of type `hompack_rhojac_fn`, or null to use finite differences.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      type(capi_context), pointer :: context
      type(xf_callbacks) :: callbacks

      code = HOMPACK_INPUT_ERROR
      if (.not. prepare_rho_init(handle, rho, rhojac, monitor, data, context, callbacks)) return
      code = finish_init(context, callbacks, HOMPACK_PROBLEM_CURVE_TRACK, int(n), config_ptr, &
                         dima=int(dima))

   end function hompack_nf_init_rho

   function hompack_nf_solve(handle, x0_ptr, a_ptr, x_ptr, result_ptr) result(code) bind(C)
   !! Solve an initialized problem from the supplied initial point. Each call starts
   !! anew; use the `restart` function to continue the previous one.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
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

   end function hompack_nf_solve

   function hompack_nf_restart(handle, x_ptr, result_ptr) result(code) bind(C)
   !! Continue a solve that ended with `HOMPACK_TOL_INCREASED` or `HOMPACK_ITER_LIMIT`.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      type(c_ptr), value :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), value :: result_ptr
         !! Pointer to a `hompack_result`, or null.
      integer(c_int) :: code
         !! Status code.

      code = restart_handle(handle, x_ptr, result_ptr)

   end function hompack_nf_restart

   function hompack_nf_get_config(handle, config_ptr) result(code) bind(C)
   !! Copy the configuration currently in effect. It does not change the status message of
   !! the solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`.
      integer(c_int) :: code
         !! `HOMPACK_SUCCESS`, or `HOMPACK_INPUT_ERROR` if an argument is null or the
         !! solver is not initialized.

      type(capi_context), pointer :: context

      code = HOMPACK_INPUT_ERROR
      if (.not. get_context(handle, context)) return
      if (.not. c_associated(config_ptr)) return
      if (.not. context%solver%initialized) return

      select type (solver => context%solver)
      type is (nf_solver)
         call nf_config_to_c(solver%config, config_ptr)
         code = HOMPACK_SUCCESS
      end select

   end function hompack_nf_get_config

   function hompack_nf_message(handle) result(message) bind(C)
   !! Return the message of the most recent operation on a solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]]. May be null.
      type(c_ptr) :: message
         !! Pointer to a NUL-terminated string owned by the solver, or to a static message
         !! if `handle` is null.

      message = message_handle(handle)

   end function hompack_nf_message

   ! --------------------------------------------------------------------------------------
   ! Helpers
   ! --------------------------------------------------------------------------------------

   integer(c_int) function finish_init(context, callbacks, problem_type, n, config_ptr, dima) &
      result(code)
   !! Initialize the Fortran solver and store the resulting status.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      type(xf_callbacks), intent(in) :: callbacks
         !! Fortran callbacks of the solver.
      integer, intent(in) :: problem_type
         !! Problem type.
      integer, intent(in) :: n
         !! Problem dimension.
      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector `a`, for curve-tracking problems.

      type(nf_config) :: config
      type(hompack_status) :: status

      if (c_associated(config_ptr)) call nf_config_from_c(config_ptr, config)

      code = HOMPACK_INPUT_ERROR
      select type (solver => context%solver)
      type is (nf_solver)
         status = solver%initialize(problem_type, callbacks, n, dima=dima, config=config)
         code = store_init_status(context, problem_type, status)
      end select

   end function finish_init

   subroutine nf_config_from_c(config_ptr, config)
   !! Convert a C configuration into a Fortran [[nf_config]].

      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`.
      type(nf_config), intent(out) :: config
         !! Fortran configuration.

      type(nf_config_c), pointer :: c

      call c_f_pointer(config_ptr, c)
      config%track_rtol = c%track_rtol
      config%track_atol = c%track_atol
      config%answer_rtol = c%answer_rtol
      config%answer_atol = c%answer_atol
      config%cursw = c%cursw
      config%sspar%lideal = c%lideal
      config%sspar%rideal = c%rideal
      config%sspar%dideal = c%dideal
      config%sspar%hmin = c%hmin
      config%sspar%hmax = c%hmax
      config%sspar%bmin = c%bmin
      config%sspar%bmax = c%bmax
      config%sspar%p = c%p
      config%max_steps = int(c%max_steps)

   end subroutine nf_config_from_c

   subroutine nf_config_to_c(config, config_ptr)
   !! Copy a Fortran [[nf_config]] into a C configuration.

      type(nf_config), intent(in) :: config
         !! Fortran configuration.
      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`.

      type(nf_config_c), pointer :: c

      call c_f_pointer(config_ptr, c)
      c = nf_config_c(track_rtol=config%track_rtol, track_atol=config%track_atol, answer_rtol=config%answer_rtol, &
                      answer_atol=config%answer_atol, cursw=config%cursw, &
                      lideal=config%sspar%lideal, rideal=config%sspar%rideal, &
                      dideal=config%sspar%dideal, hmin=config%sspar%hmin, &
                      hmax=config%sspar%hmax, bmin=config%sspar%bmin, &
                      bmax=config%sspar%bmax, p=config%sspar%p, &
                      max_steps=int(config%max_steps, c_int))
   end subroutine nf_config_to_c

end module hompack_nf_capi
