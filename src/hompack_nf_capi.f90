module hompack_nf_capi
!! C bindings for the [[hompack_nf]] object interface.
!!
!! The user callbacks are C functions. Each one is converted once, at initialization, to a
!! Fortran procedure pointer stored in the solver context, and is called through a thin
!! adapter whose interface matches the explicit-shape Fortran callback interface. The
!! adapters are module procedures that reach the context through the `data` pointer of
!! [[hompack_xf_callbacks]], so no trampolines are needed and no arrays are copied.

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, c_f_procpointer, &
                            c_funptr, c_int, c_loc, c_null_char, c_null_ptr, c_ptr
   use hompack_kinds, only: dp
   use hompack_core, only: HOMPACK_PROBLEM_CURVE_TRACK, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, hompack_xf_callbacks
   use hompack_nf, only: HOMPACK_NF_INPUT_ERROR, HOMPACK_NF_NONE, HOMPACK_NF_SUCCESS, &
                         NF_MESSAGE_LEN, NF_STATUS_TABLE, NF_STATUS_TEXT_LEN
   use hompack_nf, only: nf_config, nf_result, nf_solver, nf_status, nf_status_row
   implicit none
   private

   public :: hompack_abi_version
   public :: hompack_nf_status_string
   public :: hompack_nf_create
   public :: hompack_nf_destroy
   public :: hompack_nf_config_defaults
   public :: hompack_nf_init_f
   public :: hompack_nf_init_rho
   public :: hompack_nf_solve
   public :: hompack_nf_restart
   public :: hompack_nf_get_config
   public :: hompack_nf_message

   integer(c_int), parameter :: ABI_VERSION = 1
      !! Must match `HOMPACK_ABI_VERSION` in `hompack.h`; bump on any change of the C ABI.

   integer :: k_
      !! Implied-do variable of the initialization of [[status_strings]].

   character(kind=c_char, len=NF_STATUS_TEXT_LEN + 1), target :: &
      status_strings(size(NF_STATUS_TABLE)) = &
      [character(kind=c_char, len=NF_STATUS_TEXT_LEN + 1) :: &
       (trim(NF_STATUS_TABLE(k_)%text)//c_null_char, k_=1, size(NF_STATUS_TABLE))]
      !! NUL-terminated copies of the texts of [[NF_STATUS_TABLE]], row by row. Never
      !! modified, hence thread-safe.

   character(kind=c_char, len=*), parameter :: &
      NULL_HANDLE_TEXT = &
      "[ERROR, `hompack_nf_message`] Argument `solver` is null."//c_null_char
   character(kind=c_char, len=len(NULL_HANDLE_TEXT)), target :: &
      null_handle_message = NULL_HANDLE_TEXT
      !! Message returned for a null handle. Never modified, hence thread-safe.

   abstract interface
      function f_c(n, x, v, data) result(ierr) bind(C)
      !! C callback to evaluate \(f(x)\) (`hompack_nf_f_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: v(*)
            !! Function value `f(x)`, `n` values.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function f_c

      function fjac_c(n, x, jac, data) result(ierr) bind(C)
      !! C callback to evaluate the Jacobian of \(f(x)\) (`hompack_nf_fjac_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: jac(*)
            !! Jacobian matrix, `n*n` values in column-major order.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function fjac_c

      function rho_c(n, dima, a, lambda, x, v, data) result(ierr) bind(C)
      !! C callback to evaluate \(\rho(a,\lambda,x)\) (`hompack_nf_rho_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: dima
            !! Dimension of the parameter vector `a`.
         real(c_double), intent(in) :: a(*)
            !! Parameter vector \(a\), `dima` values.
         real(c_double), value :: lambda
            !! Homotopy parameter \(\lambda\).
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: v(*)
            !! Homotopy function value, `n` values.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function rho_c

      function rhojac_c(n, dima, a, lambda, x, jac, data) result(ierr) bind(C)
      !! C callback to evaluate the Jacobian of \(\rho(a,\lambda,x)\) with respect to
      !! \((\lambda,x)\) (`hompack_nf_rhojac_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: dima
            !! Dimension of the parameter vector `a`.
         real(c_double), intent(in) :: a(*)
            !! Parameter vector \(a\), `dima` values.
         real(c_double), value :: lambda
            !! Homotopy parameter \(\lambda\).
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: jac(*)
            !! Jacobian matrix, `n*(n+1)` values in column-major order.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function rhojac_c

      function monitor_c(n, step, nfe, s, lambda, x, data) result(ierr) bind(C)
      !! C callback called after every step along the curve (`hompack_nf_monitor_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: step
            !! Cumulative number of steps taken along the curve.
         integer(c_int), value :: nfe
            !! Number of homotopy/Jacobian evaluations.
         real(c_double), value :: s
            !! Arc length of the curve followed so far.
         real(c_double), value :: lambda
            !! Current value of the homotopy parameter \(\lambda\).
         real(c_double), intent(in) :: x(*)
            !! Current value of the independent variable \(x\), `n` values.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero to continue, nonzero to stop the solve.
      end function monitor_c
   end interface

   type, bind(C) :: nf_config_c
   !! Mirror of `hompack_nf_config`.
      real(c_double) :: arcre
         !! Relative error tolerance used while tracking the curve.
      real(c_double) :: arcae
         !! Absolute error tolerance used while tracking the curve.
      real(c_double) :: ansre
         !! Relative error tolerance for the final solution.
      real(c_double) :: ansae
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

   type, bind(C) :: nf_result_c
   !! Mirror of `hompack_nf_result`.
      real(c_double) :: arc_length
         !! Arc length of the tracked zero curve.
      real(c_double) :: lambda
         !! Final homotopy parameter.
      integer(c_int) :: nfe
         !! Number of homotopy/Jacobian evaluations.
      integer(c_int) :: steps
         !! Cumulative number of steps taken along the curve, across restarts.
   end type nf_result_c

   type :: nf_solver_c
   !! Solver context behind the opaque C handle.
      type(nf_solver) :: solver
         !! Fortran solver object.
      procedure(f_c), nopass, pointer :: f => null()
         !! User callback `f`.
      procedure(fjac_c), nopass, pointer :: fjac => null()
         !! User callback `fjac`.
      procedure(rho_c), nopass, pointer :: rho => null()
         !! User callback `rho`.
      procedure(rhojac_c), nopass, pointer :: rhojac => null()
         !! User callback `rhojac`.
      procedure(monitor_c), nopass, pointer :: monitor => null()
         !! User callback `monitor`.
      type(c_ptr) :: user_data = c_null_ptr
         !! User data forwarded to the C callbacks.
      integer :: dima = 0
         !! Dimension of the parameter vector `a`.
      character(kind=c_char, len=NF_MESSAGE_LEN + 1) :: message = c_null_char
         !! NUL-terminated message of the most recent operation.
   end type nf_solver_c

contains

   ! ------------------------------------------------------------------------------------------
   ! Library information
   ! ------------------------------------------------------------------------------------------

   function hompack_abi_version() result(version) bind(C)
   !! Return the version of the C ABI implemented by the library.

      integer(c_int) :: version
         !! Value of `ABI_VERSION`.

      version = ABI_VERSION

   end function hompack_abi_version

   function hompack_nf_status_string(code) result(string) bind(C)
   !! Return the generic description of a status code.

      integer(c_int), value :: code
         !! Status code. Unknown codes are allowed.
      type(c_ptr) :: string
         !! Pointer to a NUL-terminated string with static storage; never null.

      string = c_loc(status_strings(nf_status_row(int(code))))

   end function hompack_nf_status_string

   ! ------------------------------------------------------------------------------------------
   ! Lifecycle
   ! ------------------------------------------------------------------------------------------

   function hompack_nf_create() result(handle) bind(C)
   !! Create an uninitialized solver object. It must be released with [[hompack_nf_destroy]].

      type(c_ptr) :: handle
         !! Opaque solver handle, or null if the allocation fails.

      type(nf_solver_c), pointer :: context
      integer :: ierr
      integer(c_int) :: code

      handle = c_null_ptr
      allocate (context, stat=ierr)
      if (ierr /= 0) return

      code = set_status(context, HOMPACK_NF_NONE, "hompack_nf_create", "Solver object created.")
      handle = c_loc(context)

   end function hompack_nf_create

   subroutine hompack_nf_destroy(handle) bind(C)
   !! Release a solver object and all its state.

      type(c_ptr), value :: handle
         !! Solver handle. A null handle is ignored.

      type(nf_solver_c), pointer :: context

      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, context)
      deallocate (context)

   end subroutine hompack_nf_destroy

   subroutine hompack_nf_config_defaults(config_ptr) bind(C)
   !! Populate a C configuration with the default values.

      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`. A null pointer is ignored.

      type(nf_config) :: config

      if (.not. c_associated(config_ptr)) return
      call config_to_c(config, config_ptr)

   end subroutine hompack_nf_config_defaults

   ! ------------------------------------------------------------------------------------------
   ! Initialization
   ! ------------------------------------------------------------------------------------------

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
         !! C function of type `hompack_nf_f_fn`.
      type(c_funptr), value :: fjac
         !! C function of type `hompack_nf_fjac_fn`, or null to use finite differences.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_nf_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      character(len=*), parameter :: source = "hompack_nf_init_f"
      type(nf_solver_c), pointer :: context
      type(hompack_xf_callbacks) :: callbacks

      if (.not. get_context(handle, context)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if
      call reset_context(context)

      if (problem_type /= HOMPACK_PROBLEM_FIX_POINT .and. &
          problem_type /= HOMPACK_PROBLEM_ZERO_FIND) then
         code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                           "`problem_type` must be `HOMPACK_PROBLEM_FIX_POINT` or &
                           &`HOMPACK_PROBLEM_ZERO_FIND`. Use `hompack_nf_init_rho` for &
                           &curve tracking.")
         return
      end if

      if (c_associated(f)) then
         call c_f_procpointer(f, context%f)
         callbacks%f => f_adapter
      end if
      if (c_associated(fjac)) then
         call c_f_procpointer(fjac, context%fjac)
         callbacks%fjac => fjac_adapter
      end if
      call bind_common(context, callbacks, monitor, data)

      code = finish_init(context, callbacks, int(problem_type), int(n), int(n), config_ptr)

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
         !! C function of type `hompack_nf_rho_fn`.
      type(c_funptr), value :: rhojac
         !! C function of type `hompack_nf_rhojac_fn`, or null to use finite differences.
      type(c_funptr), value :: monitor
         !! C function of type `hompack_nf_monitor_fn`, or null.
      type(c_ptr), value :: data
         !! User data forwarded unchanged to every callback.
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.
      integer(c_int) :: code
         !! Status code.

      type(nf_solver_c), pointer :: context
      type(hompack_xf_callbacks) :: callbacks

      if (.not. get_context(handle, context)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if
      call reset_context(context)

      if (c_associated(rho)) then
         call c_f_procpointer(rho, context%rho)
         callbacks%rho => rho_adapter
      end if
      if (c_associated(rhojac)) then
         call c_f_procpointer(rhojac, context%rhojac)
         callbacks%rhojac => rhojac_adapter
      end if
      call bind_common(context, callbacks, monitor, data)

      code = finish_init(context, callbacks, HOMPACK_PROBLEM_CURVE_TRACK, int(n), int(dima), &
                         config_ptr)

   end function hompack_nf_init_rho

   ! ------------------------------------------------------------------------------------------
   ! Solution
   ! ------------------------------------------------------------------------------------------

   function hompack_nf_solve(handle, x0_ptr, a_ptr, x_ptr, result_ptr) result(code) bind(C)
   !! Solve an initialized problem from the supplied initial point. It can be called
   !! only once after each initialization.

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
         !! Pointer to a `hompack_nf_result`, or null.
      integer(c_int) :: code
         !! Status code.

      character(len=*), parameter :: source = "hompack_nf_solve"
      real(c_double), pointer :: a(:), x0(:)
      type(nf_solver_c), pointer :: context
      type(nf_result) :: result

      call clear_result(result_ptr)
      if (.not. get_context(handle, context)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if
      if (.not. check_ready(context, source, x_ptr, code)) return
      if (.not. c_associated(x0_ptr)) then
         code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                           "Argument `x0` must not be null.")
         return
      end if

      call c_f_pointer(x0_ptr, x0, [context%solver%state%n])
      if (context%solver%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (.not. c_associated(a_ptr)) then
            code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                              "Argument `a` must not be null for curve tracking.")
            return
         end if
         call c_f_pointer(a_ptr, a, [context%dima])
         result = context%solver%solve(x0, a)
      else
         if (c_associated(a_ptr)) then
            code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                              "Argument `a` must be null for fixed-point and zero-finding &
                              &problems.")
            return
         end if
         result = context%solver%solve(x0)
      end if

      code = publish_result(context, result, x_ptr, result_ptr)

   end function hompack_nf_solve

   function hompack_nf_restart(handle, x_ptr, result_ptr) result(code) bind(C)
   !! Continue a solve that ended with `HOMPACK_NF_TOL_INCREASED` or `HOMPACK_NF_ITER_LIMIT`.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      type(c_ptr), value :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), value :: result_ptr
         !! Pointer to a `hompack_nf_result`, or null.
      integer(c_int) :: code
         !! Status code.

      type(nf_solver_c), pointer :: context
      type(nf_result) :: result

      call clear_result(result_ptr)
      if (.not. get_context(handle, context)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if
      if (.not. check_ready(context, "hompack_nf_restart", x_ptr, code)) return

      result = context%solver%restart()
      code = publish_result(context, result, x_ptr, result_ptr)

   end function hompack_nf_restart

   ! ------------------------------------------------------------------------------------------
   ! Queries (they do not change the status of the solver)
   ! ------------------------------------------------------------------------------------------

   function hompack_nf_get_config(handle, config_ptr) result(code) bind(C)
   !! Copy the configuration currently in effect. It does not change the status message of
   !! the solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]].
      type(c_ptr), value :: config_ptr
         !! Pointer to a `hompack_nf_config`.
      integer(c_int) :: code
         !! `HOMPACK_NF_SUCCESS`, or `HOMPACK_NF_INPUT_ERROR` if an argument is null or the
         !! solver is not initialized.

      type(nf_solver_c), pointer :: context

      code = HOMPACK_NF_INPUT_ERROR
      if (.not. get_context(handle, context)) return
      if (.not. c_associated(config_ptr)) return
      if (.not. context%solver%initialized) return

      call config_to_c(context%solver%config, config_ptr)
      code = HOMPACK_NF_SUCCESS

   end function hompack_nf_get_config

   function hompack_nf_message(handle) result(message) bind(C)
   !! Return the message of the most recent operation on a solver.

      type(c_ptr), value :: handle
         !! Solver handle returned by [[hompack_nf_create]]. May be null.
      type(c_ptr) :: message
         !! Pointer to a NUL-terminated string owned by the solver, or to a static message
         !! if `handle` is null.

      type(nf_solver_c), pointer :: context

      if (get_context(handle, context)) then
         message = c_loc(context%message)
      else
         message = c_loc(null_handle_message)
      end if

   end function hompack_nf_message

   ! ------------------------------------------------------------------------------------------
   ! Callback adapters: explicit-shape Fortran interface -> C function
   ! ------------------------------------------------------------------------------------------

   subroutine f_adapter(n, x, v, ierr, data)
   !! Adapt the C callback `f` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: v(n)
         !! Function value `f(x)`.
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `nf_solver_c`.

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%f(int(n, c_int), x, v, context%user_data))

   end subroutine f_adapter

   subroutine fjac_adapter(n, x, jac, ierr, data)
   !! Adapt the C callback `fjac` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: jac(n, n)
         !! Jacobian matrix of \(f(x)\).
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `nf_solver_c`.

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%fjac(int(n, c_int), x, jac, context%user_data))

   end subroutine fjac_adapter

   subroutine rho_adapter(n, dima, a, lambda, x, v, ierr, data)
   !! Adapt the C callback `rho` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      real(dp), intent(in) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: v(n)
         !! Homotopy function value.
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `nf_solver_c`.

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rho(int(n, c_int), int(dima, c_int), a, lambda, x, v, &
                             context%user_data))

   end subroutine rho_adapter

   subroutine rhojac_adapter(n, dima, a, lambda, x, jac, ierr, data)
   !! Adapt the C callback `rhojac` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      real(dp), intent(in) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: jac(n, n + 1)
         !! Jacobian matrix of \(\rho\) with respect to \((\lambda,x)\).
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `nf_solver_c`.

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rhojac(int(n, c_int), int(dima, c_int), a, lambda, x, jac, &
                                context%user_data))

   end subroutine rhojac_adapter

   subroutine monitor_adapter(n, step, nfe, s, lambda, x, ierr, data)
   !! Adapt the C callback `monitor` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: step
         !! Cumulative number of steps taken along the curve.
      integer, intent(in) :: nfe
         !! Number of homotopy/Jacobian evaluations.
      real(dp), intent(in) :: s
         !! Arc length of the curve followed so far.
      real(dp), intent(in) :: lambda
         !! Current value of the homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Current value of the independent variable \(x\).
      integer, intent(out) :: ierr
         !! Value returned by the user callback; nonzero stops the solve.
      type(c_ptr), value :: data
         !! Pointer to the solver context `nf_solver_c`.

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%monitor(int(n, c_int), int(step, c_int), int(nfe, c_int), s, lambda, &
                                 x, context%user_data))

   end subroutine monitor_adapter

   ! --------------------------------------------------------------------------------------
   ! Helpers
   ! --------------------------------------------------------------------------------------

   logical function get_context(handle, context) result(found)
   !! Convert a C handle into a pointer to the solver context. It returns false if the
   !! handle is null.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      type(nf_solver_c), pointer, intent(out) :: context
         !! Solver context, or a null pointer.

      found = c_associated(handle)
      if (found) then
         call c_f_pointer(handle, context)
      else
         context => null()
      end if
   end function get_context

   subroutine reset_context(context)
   !! Forget the callbacks of a previous initialization, and leave the solver uninitialized
   !! until the new initialization succeeds.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.

      context%solver%initialized = .false.
      context%f => null()
      context%fjac => null()
      context%rho => null()
      context%rhojac => null()
      context%monitor => null()
      context%user_data = c_null_ptr
      context%dima = 0

   end subroutine reset_context

   subroutine bind_common(context, callbacks, monitor, data)
   !! Bind the monitor and the user data, which are common to all problem types.

      type(nf_solver_c), intent(inout), target :: context
         !! Solver context.
      type(hompack_xf_callbacks), intent(inout) :: callbacks
         !! Fortran callbacks of the solver.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_nf_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.

      if (c_associated(monitor)) then
         call c_f_procpointer(monitor, context%monitor)
         callbacks%monitor => monitor_adapter
      end if
      context%user_data = data
      callbacks%data = c_loc(context)

   end subroutine bind_common

   integer(c_int) function finish_init(context, callbacks, problem_type, n, dima, config_ptr) &
      result(code)
   !! Initialize the Fortran solver and store the resulting status.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.
      type(hompack_xf_callbacks), intent(in) :: callbacks
         !! Fortran callbacks of the solver.
      integer, intent(in) :: problem_type
         !! Problem type.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`, or null to use the defaults.

      type(nf_config) :: config
      type(nf_status) :: status

      if (c_associated(config_ptr)) call config_from_c(config_ptr, config)
      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         status = context%solver%initialize(problem_type, callbacks, n, dima=dima, config=config)
      else
         status = context%solver%initialize(problem_type, callbacks, n, config=config)
      end if
      if (status%code == HOMPACK_NF_SUCCESS) context%dima = dima
      code = store_status(context, status)

   end function finish_init

   logical function check_ready(context, source, x_ptr, code) result(ready)
   !! Check the preconditions shared by solve and restart.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.
      character(len=*), intent(in) :: source
         !! Name of the calling routine.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution array.
      integer(c_int), intent(out) :: code
         !! `HOMPACK_NF_SUCCESS` if ready, `HOMPACK_NF_INPUT_ERROR` otherwise.

      ready = .false.
      if (.not. context%solver%initialized) then
         code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                           "Solver has not been initialized. Call `hompack_nf_init_f` or &
                           &`hompack_nf_init_rho` first.")
         return
      end if
      if (.not. c_associated(x_ptr)) then
         code = set_status(context, HOMPACK_NF_INPUT_ERROR, source, &
                           "Argument `x` must not be null.")
         return
      end if
      code = HOMPACK_NF_SUCCESS
      ready = .true.

   end function check_ready

   integer(c_int) function publish_result(context, result, x_ptr, result_ptr) result(code)
   !! Copy the solution to `x`, the metadata to the optional C result, and store the status.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.
      type(nf_result), intent(in) :: result
         !! Result of the Fortran solver.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution array, `n` values.
      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_nf_result`, or null.

      real(c_double), pointer :: x(:)
      type(nf_result_c), pointer :: result_c

      if (allocated(result%x)) then
         call c_f_pointer(x_ptr, x, [size(result%x)])
         x = result%x
      end if
      if (c_associated(result_ptr)) then
         call c_f_pointer(result_ptr, result_c)
         result_c%arc_length = result%arc_length
         result_c%lambda = result%lambda
         result_c%nfe = int(result%nfe, c_int)
         result_c%steps = int(result%steps, c_int)
      end if
      code = store_status(context, result%status)
   end function publish_result

   subroutine clear_result(result_ptr)
   !! Set all the fields of the optional C result to zero.

      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_nf_result`, or null.

      type(nf_result_c), pointer :: result_c

      if (.not. c_associated(result_ptr)) return
      call c_f_pointer(result_ptr, result_c)
      result_c = nf_result_c(arc_length=0.0_c_double, lambda=0.0_c_double, nfe=0, steps=0)
   end subroutine clear_result

   integer(c_int) function set_status(context, code, source, text) result(code_c)
   !! Store a status built by the C layer, and return its code.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.
      integer, intent(in) :: code
         !! Status code to store.
      character(len=*), intent(in) :: source
         !! Name of the routine that generated the status.
      character(len=*), intent(in) :: text
         !! Detailed status message.

      type(nf_status) :: status

      status%code = code
      status%source = source
      status%text = text
      code_c = store_status(context, status)

   end function set_status

   integer(c_int) function store_status(context, status) result(code)
   !! Store the message of a status in the context, and return its code.

      type(nf_solver_c), intent(inout) :: context
         !! Solver context.
      type(nf_status), intent(in) :: status
         !! Status to store.

      context%message = trim(status%message())//c_null_char
      code = int(status%code, c_int)
   end function store_status

   subroutine config_from_c(config_ptr, config)
   !! Convert a C configuration into a Fortran [[nf_config]].

      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`.
      type(nf_config), intent(out) :: config
         !! Fortran configuration.

      type(nf_config_c), pointer :: c

      call c_f_pointer(config_ptr, c)
      config%arcre = c%arcre
      config%arcae = c%arcae
      config%ansre = c%ansre
      config%ansae = c%ansae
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

   end subroutine config_from_c

   subroutine config_to_c(config, config_ptr)
   !! Copy a Fortran [[nf_config]] into a C configuration.

      type(nf_config), intent(in) :: config
         !! Fortran configuration.
      type(c_ptr), intent(in) :: config_ptr
         !! Pointer to a `hompack_nf_config`.

      type(nf_config_c), pointer :: c

      call c_f_pointer(config_ptr, c)
      c = nf_config_c(arcre=config%arcre, arcae=config%arcae, ansre=config%ansre, &
                      ansae=config%ansae, cursw=config%cursw, &
                      lideal=config%sspar%lideal, rideal=config%sspar%rideal, &
                      dideal=config%sspar%dideal, hmin=config%sspar%hmin, &
                      hmax=config%sspar%hmax, bmin=config%sspar%bmin, &
                      bmax=config%sspar%bmax, p=config%sspar%p, &
                      max_steps=int(config%max_steps, c_int))
   end subroutine config_to_c

end module hompack_nf_capi
