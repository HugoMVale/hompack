module hompack_capi
!! What the C bindings of all solvers have in common: the callback interfaces and their
!! adapters, the result structure, the solver handle and the operations on it that do not
!! depend on the method.
!!
!! The user callbacks are C functions. Each one is converted once, at initialization, to a
!! Fortran procedure pointer stored in the solver context, and is called through a thin
!! adapter whose interface matches the explicit-shape Fortran callback interface. The
!! adapters are module procedures that reach the context through the `data` pointer of
!! [[problem_callbacks]], so no trampolines are needed and no arrays are copied.

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, c_f_procpointer, &
                            c_funptr, c_int, c_loc, c_null_char, c_null_ptr, c_ptr
   use hompack_kinds, only: dp
   use hompack_problem, only: HOMPACK_PROBLEM_CURVE_TRACK, HOMPACK_PROBLEM_FIX_POINT, &
                              HOMPACK_PROBLEM_ZERO_FIND, problem_callbacks, &
                              xf_callbacks, xs_callbacks
   use hompack_status_codes, only: hompack_status, hompack_status_row, &
                                   HOMPACK_STATUS_TABLE, HOMPACK_STATUS_TEXT_LEN, &
                                   HOMPACK_MESSAGE_LEN, HOMPACK_INPUT_ERROR, &
                                   HOMPACK_MEMORY_ERROR, HOMPACK_NONE, &
                                   HOMPACK_SUCCESS
   use hompack_solver, only: hompack_result, hompack_solver_base
   use hompack_sparse_matrix, only: check_csr_pattern
   implicit none
   private

   public :: hompack_abi_version
   public :: hompack_status_string

   ! Used by the bindings of the individual solvers
   public :: capi_context
   public :: create_handle, destroy_handle, get_context
   public :: prepare_f_init, prepare_rho_init, convert_pattern
   public :: solve_handle, restart_handle, message_handle
   public :: store_init_status

   integer(c_int), parameter :: ABI_VERSION = 3
      !! Must match `HOMPACK_ABI_VERSION` in `hompack.h`; bump on any change of the C ABI.

   integer :: k_
      !! Implied-do variable of the initialization of `status_strings`.

   character(kind=c_char, len=HOMPACK_STATUS_TEXT_LEN + 1), target :: &
      status_strings(size(HOMPACK_STATUS_TABLE)) = &
      [character(kind=c_char, len=HOMPACK_STATUS_TEXT_LEN + 1) :: &
       (trim(HOMPACK_STATUS_TABLE(k_)%text)//c_null_char, k_=1, size(HOMPACK_STATUS_TABLE))]
      !! NUL-terminated copies of the texts of [[hompack_status_codes:HOMPACK_STATUS_TABLE]], row by row. Never
      !! modified, hence thread-safe.

   character(kind=c_char, len=*), parameter :: &
      NULL_HANDLE_TEXT = "[ERROR, `hompack`] Argument `solver` is null."//c_null_char
   character(kind=c_char, len=len(NULL_HANDLE_TEXT)), target :: &
      null_handle_message = NULL_HANDLE_TEXT
      !! Message returned for a null handle. Never modified, hence thread-safe.

   abstract interface
      function f_c(n, x, v, data) result(ierr) bind(C)
      !! C callback to evaluate \(f(x)\) (`hompack_f_fn`).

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
      !! C callback to evaluate the Jacobian of \(f(x)\) (`hompack_fjac_fn`).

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

      function fjacs_c(n, nnz, x, values, data) result(ierr) bind(C)
      !! C callback to evaluate the nonzeros of the Jacobian of \(f(x)\) (`hompack_fjacs_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: nnz
            !! Number of nonzeros in the sparsity pattern.
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: values(*)
            !! Nonzeros of the Jacobian matrix, `nnz` values in the order of the pattern.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function fjacs_c

      function rho_c(n, dima, a, lambda, x, v, data) result(ierr) bind(C)
      !! C callback to evaluate \(\rho(a,\lambda,x)\) (`hompack_rho_fn`).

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
      !! \((\lambda,x)\) (`hompack_rhojac_fn`).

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

      function rhojacs_c(n, dima, nnz, a, lambda, x, values, drho_dlambda, data) &
         result(ierr) bind(C)
      !! C callback to evaluate the nonzeros of the Jacobian of \(\rho(a,\lambda,x)\) with
      !! respect to \(x\), and its derivative with respect to \(\lambda\)
      !! (`hompack_rhojacs_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: dima
            !! Dimension of the parameter vector `a`.
         integer(c_int), value :: nnz
            !! Number of nonzeros in the sparsity pattern.
         real(c_double), intent(in) :: a(*)
            !! Parameter vector \(a\), `dima` values.
         real(c_double), value :: lambda
            !! Homotopy parameter \(\lambda\).
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         real(c_double), intent(out) :: values(*)
            !! Nonzeros of the Jacobian matrix, `nnz` values in the order of the pattern.
         real(c_double), intent(out) :: drho_dlambda(*)
            !! Derivative with respect to \(\lambda\), `n` values.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function rhojacs_c

      function rhoa_c(n, dima, a, lambda, x, data) result(ierr) bind(C)
      !! C callback to recompute the parameter vector \(a\) (`hompack_rhoa_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: dima
            !! Dimension of the parameter vector `a`.
         real(c_double), intent(inout) :: a(*)
            !! Parameter vector \(a\), `dima` values.
         real(c_double), value :: lambda
            !! Homotopy parameter \(\lambda\).
         real(c_double), intent(in) :: x(*)
            !! Independent variable \(x\), `n` values.
         type(c_ptr), value :: data
            !! User data pointer given at initialization.
         integer(c_int) :: ierr
            !! Zero on success, nonzero to abort the solve.
      end function rhoa_c

      function monitor_c(n, step, nfev, njev, s, lambda, x, data) result(ierr) bind(C)
      !! C callback called after every step along the curve (`hompack_monitor_fn`).

         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
            !! Problem dimension.
         integer(c_int), value :: step
            !! Cumulative number of steps taken along the curve.
         integer(c_int), value :: nfev
            !! Number of evaluations of `f` or `rho`, including those of finite differences.
         integer(c_int), value :: njev
            !! Number of evaluations of `fjac` or `rhojac`.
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

   type, bind(C) :: result_c
   !! Mirror of `hompack_result`.
      real(c_double) :: arc_length
         !! Arc length of the tracked zero curve.
      real(c_double) :: lambda
         !! Final homotopy parameter.
      integer(c_int) :: nfev
         !! Number of evaluations of `f` or `rho`, including those of finite differences.
      integer(c_int) :: njev
         !! Number of evaluations of `fjac` or `rhojac`.
      integer(c_int) :: steps
         !! Cumulative number of steps taken along the curve, across restarts.
      real(c_double) :: rtol_min
         !! Lower bound set by the solver on the relative tolerances, or zero.
      real(c_double) :: atol_min
         !! Lower bound set by the solver on the absolute tolerances, or zero.
   end type result_c

   type :: capi_context
   !! Solver context behind the opaque C handle of any solver.
      class(hompack_solver_base), allocatable :: solver
         !! Fortran solver object; its dynamic type identifies the method.
      character(len=16) :: prefix = ""
         !! Prefix of the C functions of the method, e.g. `hompack_nf`.
      procedure(f_c), nopass, pointer :: f => null()
         !! User callback `f`.
      procedure(fjac_c), nopass, pointer :: fjac => null()
         !! User callback `fjac`.
      procedure(fjacs_c), nopass, pointer :: fjacs => null()
         !! User callback `fjacs`.
      procedure(rho_c), nopass, pointer :: rho => null()
         !! User callback `rho`.
      procedure(rhojac_c), nopass, pointer :: rhojac => null()
         !! User callback `rhojac`.
      procedure(rhojacs_c), nopass, pointer :: rhojacs => null()
         !! User callback `rhojacs`.
      procedure(rhoa_c), nopass, pointer :: rhoa => null()
         !! User callback `rhoa`.
      procedure(monitor_c), nopass, pointer :: monitor => null()
         !! User callback `monitor`.
      type(c_ptr) :: user_data = c_null_ptr
         !! User data forwarded to the C callbacks.
      character(kind=c_char, len=HOMPACK_MESSAGE_LEN + 1) :: message = c_null_char
         !! NUL-terminated message of the most recent operation.
   end type capi_context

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

   function hompack_status_string(code) result(string) bind(C)
   !! Return the generic description of a status code.

      integer(c_int), value :: code
         !! Status code. Unknown codes are allowed.
      type(c_ptr) :: string
         !! Pointer to a NUL-terminated string with static storage; never null.

      string = c_loc(status_strings(hompack_status_row(int(code))))

   end function hompack_status_string

   ! ------------------------------------------------------------------------------------------
   ! Handle lifecycle
   ! ------------------------------------------------------------------------------------------

   type(c_ptr) function create_handle(prefix, solver) result(handle)
   !! Create a handle to an uninitialized solver.

      character(len=*), intent(in) :: prefix
         !! Prefix of the C functions of the method.
      class(hompack_solver_base), intent(in) :: solver
         !! Default-initialized solver object of the method, which is copied.

      type(capi_context), pointer :: context
      integer :: ierr
      integer(c_int) :: code

      handle = c_null_ptr
      allocate (context, stat=ierr)
      if (ierr /= 0) return
      allocate (context%solver, source=solver, stat=ierr)
      if (ierr /= 0) then
         deallocate (context)
         return
      end if

      context%prefix = prefix
      code = set_status(context, HOMPACK_NONE, trim(prefix)//"_create", "Solver object created.")
      handle = c_loc(context)

   end function create_handle

   subroutine destroy_handle(handle)
   !! Release a solver handle and all its state. A null handle is ignored.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.

      type(capi_context), pointer :: context

      if (.not. get_context(handle, context)) return
      deallocate (context)

   end subroutine destroy_handle

   logical function get_context(handle, context) result(found)
   !! Convert a C handle into a pointer to the solver context. It returns false if the
   !! handle is null.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      type(capi_context), pointer, intent(out) :: context
         !! Solver context, or a null pointer.

      found = c_associated(handle)
      if (found) then
         call c_f_pointer(handle, context)
      else
         context => null()
      end if
   end function get_context

   ! ------------------------------------------------------------------------------------------
   ! Initialization
   ! ------------------------------------------------------------------------------------------

   logical function prepare_f_init(handle, problem_type, f, fjac, monitor, data, context, &
                                   callbacks) result(ready)
   !! Start the initialization of a solver for a fixed-point or zero-finding problem: reset
   !! it and bind the C callbacks. It returns false, with the reason stored in the context,
   !! if the handle or the problem type are invalid.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      integer(c_int), intent(in) :: problem_type
         !! Problem type given by the user.
      type(c_funptr), intent(in) :: f
         !! C function of type `hompack_f_fn`, or null.
      type(c_funptr), intent(in) :: fjac
         !! C function of type `hompack_fjac_fn` or `hompack_fjacs_fn`, according to the
         !! type of `callbacks`, or null.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.
      type(capi_context), pointer, intent(out) :: context
         !! Solver context.
      class(problem_callbacks), intent(out) :: callbacks
         !! Fortran callbacks of the solver.

      ready = .false.
      if (.not. get_context(handle, context)) return
      call reset_context(context)
      if (.not. check_f_problem(context, problem_type)) return
      call bind_f_callbacks(context, f, fjac, monitor, data, callbacks)
      ready = .true.

   end function prepare_f_init

   logical function prepare_rho_init(handle, rho, rhojac, monitor, data, context, callbacks, &
                                     rhoa) result(ready)
   !! Start the initialization of a solver for a curve-tracking problem: reset it and bind
   !! the C callbacks. It returns false if the handle is null.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      type(c_funptr), intent(in) :: rho
         !! C function of type `hompack_rho_fn`, or null.
      type(c_funptr), intent(in) :: rhojac
         !! C function of type `hompack_rhojac_fn` or `hompack_rhojacs_fn`, according to the
         !! type of `callbacks`, or null.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.
      type(capi_context), pointer, intent(out) :: context
         !! Solver context.
      class(problem_callbacks), intent(out) :: callbacks
         !! Fortran callbacks of the solver.
      type(c_funptr), intent(in), optional :: rhoa
         !! C function of type `hompack_rhoa_fn`, or null, for the methods that use it.

      ready = .false.
      if (.not. get_context(handle, context)) return
      call reset_context(context)
      call bind_rho_callbacks(context, rho, rhojac, monitor, data, callbacks)
      if (present(rhoa)) then
         if (c_associated(rhoa)) then
            call c_f_procpointer(rhoa, context%rhoa)
            callbacks%rhoa => rhoa_adapter
         end if
      end if
      ready = .true.

   end function prepare_rho_init

   logical function convert_pattern(context, problem_type, n, row_ptr_c, col_ind_c, row_ptr, &
                                    col_ind, code) result(valid)
   !! Copy the sparsity pattern given by the user, with indices starting at 0, to one with
   !! indices starting at 1. It returns false, with the reason stored in the context, if the
   !! pattern is invalid. It returns an empty pattern if `n` is invalid, because then the
   !! arrays cannot be read; the solver reports that error.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      integer, intent(in) :: problem_type
         !! Problem type.
      integer, intent(in) :: n
         !! Problem dimension.
      type(c_ptr), intent(in) :: row_ptr_c
         !! Pointer to the position of the first nonzero of each row, `n + 1` values.
      type(c_ptr), intent(in) :: col_ind_c
         !! Pointer to the column of each nonzero, `row_ptr_c[n]` values. It may be null if
         !! there are none.
      integer, allocatable, intent(out) :: row_ptr(:)
         !! Position of the first nonzero of each row, starting at 1.
      integer, allocatable, intent(out) :: col_ind(:)
         !! Column of each nonzero, starting at 1.
      integer(c_int), intent(out) :: code
         !! `HOMPACK_SUCCESS` if valid, the code of the error otherwise.

      integer(c_int), pointer, contiguous :: ptr(:), ind(:)
      integer(c_int), target :: none(0)
      integer :: nnz, stat
      character(len=:), allocatable :: message

      valid = .false.
      code = HOMPACK_SUCCESS
      if (n < 1) then
         allocate (row_ptr(0), col_ind(0))
         valid = .true.
         return
      end if

      nnz = 0
      if (c_associated(row_ptr_c)) then
         call c_f_pointer(row_ptr_c, ptr, [n + 1])
         nnz = max(0, int(ptr(n + 1)))
      else
         message = "argument `row_ptr` must not be null"
      end if
      if (nnz == 0) then
         ind => none
      else if (c_associated(col_ind_c)) then
         call c_f_pointer(col_ind_c, ind, [nnz])
      else
         message = "argument `col_ind` must not be null"
      end if
      stat = 0
      if (.not. allocated(message)) &
         call check_csr_pattern(n, n, ptr, ind, message, stat, base=0)
      if (allocated(message)) then
         code = set_status(context, HOMPACK_INPUT_ERROR, &
                           trim(init_source(context, problem_type)), &
                           "Invalid sparsity pattern: "//message//".")
         return
      end if

      if (stat == 0) allocate (row_ptr(n + 1), col_ind(nnz), stat=stat)
      if (stat /= 0) then
         code = set_status(context, HOMPACK_MEMORY_ERROR, &
                           trim(init_source(context, problem_type)), &
                           "Memory allocation failed.")
         return
      end if
      row_ptr = int(ptr) + 1
      col_ind = int(ind) + 1
      valid = .true.

   end function convert_pattern

   subroutine reset_context(context)
   !! Forget the callbacks of a previous initialization, and leave the solver uninitialized
   !! until the new initialization succeeds.

      type(capi_context), intent(inout) :: context
         !! Solver context.

      context%solver%initialized = .false.
      context%f => null()
      context%fjac => null()
      context%fjacs => null()
      context%rho => null()
      context%rhojac => null()
      context%rhojacs => null()
      context%rhoa => null()
      context%monitor => null()
      context%user_data = c_null_ptr

   end subroutine reset_context

   logical function check_f_problem(context, problem_type) result(valid)
   !! Check that the problem type is one of those defined by a function `f`.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      integer(c_int), intent(in) :: problem_type
         !! Problem type given by the user.

      integer(c_int) :: code

      valid = problem_type == HOMPACK_PROBLEM_FIX_POINT .or. &
              problem_type == HOMPACK_PROBLEM_ZERO_FIND
      if (.not. valid) then
         code = set_status(context, HOMPACK_INPUT_ERROR, trim(context%prefix)//"_init_f", &
                           "`problem_type` must be `HOMPACK_PROBLEM_FIX_POINT` or &
                           &`HOMPACK_PROBLEM_ZERO_FIND`. Use `"//trim(context%prefix)// &
                           "_init_rho` for curve tracking.")
      end if

   end function check_f_problem

   subroutine bind_f_callbacks(context, f, fjac, monitor, data, callbacks)
   !! Bind the C callbacks of a fixed-point or zero-finding problem.

      type(capi_context), intent(inout), target :: context
         !! Solver context.
      type(c_funptr), intent(in) :: f
         !! C function of type `hompack_f_fn`, or null.
      type(c_funptr), intent(in) :: fjac
         !! C function of type `hompack_fjac_fn` or `hompack_fjacs_fn`, according to the
         !! type of `callbacks`, or null.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.
      class(problem_callbacks), intent(out) :: callbacks
         !! Fortran callbacks of the solver.

      if (c_associated(f)) then
         call c_f_procpointer(f, context%f)
         callbacks%f => f_adapter
      end if
      if (c_associated(fjac)) then
         select type (callbacks)
         type is (xf_callbacks)
            call c_f_procpointer(fjac, context%fjac)
            callbacks%fjac => fjac_adapter
         type is (xs_callbacks)
            call c_f_procpointer(fjac, context%fjacs)
            callbacks%fjacs => fjacs_adapter
         end select
      end if
      call bind_common(context, monitor, data, callbacks)

   end subroutine bind_f_callbacks

   subroutine bind_rho_callbacks(context, rho, rhojac, monitor, data, callbacks)
   !! Bind the C callbacks of a curve-tracking problem.

      type(capi_context), intent(inout), target :: context
         !! Solver context.
      type(c_funptr), intent(in) :: rho
         !! C function of type `hompack_rho_fn`, or null.
      type(c_funptr), intent(in) :: rhojac
         !! C function of type `hompack_rhojac_fn` or `hompack_rhojacs_fn`, according to the
         !! type of `callbacks`, or null.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.
      class(problem_callbacks), intent(out) :: callbacks
         !! Fortran callbacks of the solver.

      if (c_associated(rho)) then
         call c_f_procpointer(rho, context%rho)
         callbacks%rho => rho_adapter
      end if
      if (c_associated(rhojac)) then
         select type (callbacks)
         type is (xf_callbacks)
            call c_f_procpointer(rhojac, context%rhojac)
            callbacks%rhojac => rhojac_adapter
         type is (xs_callbacks)
            call c_f_procpointer(rhojac, context%rhojacs)
            callbacks%rhojacs => rhojacs_adapter
         end select
      end if
      call bind_common(context, monitor, data, callbacks)

   end subroutine bind_rho_callbacks

   subroutine bind_common(context, monitor, data, callbacks)
   !! Bind the monitor and the user data, which are common to all problem types.

      type(capi_context), intent(inout), target :: context
         !! Solver context.
      type(c_funptr), intent(in) :: monitor
         !! C function of type `hompack_monitor_fn`, or null.
      type(c_ptr), intent(in) :: data
         !! User data pointer.
      class(problem_callbacks), intent(inout) :: callbacks
         !! Fortran callbacks of the solver.

      if (c_associated(monitor)) then
         call c_f_procpointer(monitor, context%monitor)
         callbacks%monitor => monitor_adapter
      end if
      context%user_data = data
      callbacks%data = c_loc(context)

   end subroutine bind_common

   ! ------------------------------------------------------------------------------------------
   ! Solution and queries
   ! ------------------------------------------------------------------------------------------

   integer(c_int) function solve_handle(handle, x0_ptr, a_ptr, x_ptr, result_ptr) result(code)
   !! Implementation of the `solve` function of every solver.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      type(c_ptr), intent(in) :: x0_ptr
         !! Pointer to the initial point, `n` values.
      type(c_ptr), intent(in) :: a_ptr
         !! Pointer to the parameter vector `a`, `dima` values, for curve tracking; null
         !! otherwise.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_result`, or null.

      real(c_double), pointer :: a(:), x0(:)
      type(capi_context), pointer :: context
      type(hompack_result) :: result
      character(len=:), allocatable :: source

      call clear_result(result_ptr)
      if (.not. get_context(handle, context)) then
         code = HOMPACK_INPUT_ERROR
         return
      end if
      source = trim(context%prefix)//"_solve"
      if (.not. check_ready(context, source, x_ptr, code)) return
      if (.not. c_associated(x0_ptr)) then
         code = set_status(context, HOMPACK_INPUT_ERROR, source, "Argument `x0` must not be null.")
         return
      end if

      call c_f_pointer(x0_ptr, x0, [context%solver%n])
      if (context%solver%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (.not. c_associated(a_ptr)) then
            code = set_status(context, HOMPACK_INPUT_ERROR, source, &
                              "Argument `a` must not be null for curve tracking.")
            return
         end if
         call c_f_pointer(a_ptr, a, [context%solver%dima])
         result = context%solver%solve(x0, a)
      else
         if (c_associated(a_ptr)) then
            code = set_status(context, HOMPACK_INPUT_ERROR, source, &
                              "Argument `a` must be null for fixed-point and zero-finding &
                              &problems.")
            return
         end if
         result = context%solver%solve(x0)
      end if

      code = publish_result(context, source, result, x_ptr, result_ptr)

   end function solve_handle

   integer(c_int) function restart_handle(handle, x_ptr, result_ptr) result(code)
   !! Implementation of the `restart` function of every solver.

      type(c_ptr), intent(in) :: handle
         !! Solver handle.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution, `n` values. Left untouched on an input error.
      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_result`, or null.

      type(capi_context), pointer :: context
      type(hompack_result) :: result

      call clear_result(result_ptr)
      if (.not. get_context(handle, context)) then
         code = HOMPACK_INPUT_ERROR
         return
      end if
      if (.not. check_ready(context, trim(context%prefix)//"_restart", x_ptr, code)) return

      result = context%solver%restart()
      code = publish_result(context, trim(context%prefix)//"_restart", result, x_ptr, &
                            result_ptr)

   end function restart_handle

   type(c_ptr) function message_handle(handle) result(message)
   !! Implementation of the `message` function of every solver.

      type(c_ptr), intent(in) :: handle
         !! Solver handle. May be null.

      type(capi_context), pointer :: context

      if (get_context(handle, context)) then
         message = c_loc(context%message)
      else
         message = c_loc(null_handle_message)
      end if

   end function message_handle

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
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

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
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%fjac(int(n, c_int), x, jac, context%user_data))

   end subroutine fjac_adapter

   subroutine fjacs_adapter(n, nnz, x, values, ierr, data)
   !! Adapt the C callback `fjacs` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: nnz
         !! Number of nonzeros in the sparsity pattern.
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: values(nnz)
         !! Nonzeros of the Jacobian of \(f(x)\).
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%fjacs(int(n, c_int), int(nnz, c_int), x, values, context%user_data))

   end subroutine fjacs_adapter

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
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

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
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rhojac(int(n, c_int), int(dima, c_int), a, lambda, x, jac, &
                                context%user_data))

   end subroutine rhojac_adapter

   subroutine rhojacs_adapter(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
   !! Adapt the C callback `rhojacs` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(in) :: nnz
         !! Number of nonzeros in the sparsity pattern.
      real(dp), intent(in) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: values(nnz)
         !! Nonzeros of the Jacobian of \(\rho\) with respect to \(x\).
      real(dp), intent(out) :: drho_dlambda(n)
         !! Derivative of \(\rho\) with respect to \(\lambda\).
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rhojacs(int(n, c_int), int(dima, c_int), int(nnz, c_int), a, lambda, &
                                 x, values, drho_dlambda, context%user_data))

   end subroutine rhojacs_adapter

   subroutine rhoa_adapter(n, dima, a, lambda, x, ierr, data)
   !! Adapt the C callback `rhoa` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      real(dp), intent(inout) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      integer, intent(out) :: ierr
         !! Error flag returned by the user callback.
      type(c_ptr), value :: data
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rhoa(int(n, c_int), int(dima, c_int), a, lambda, x, &
                              context%user_data))

   end subroutine rhoa_adapter

   subroutine monitor_adapter(n, step, nfev, njev, s, lambda, x, ierr, data)
   !! Adapt the C callback `monitor` to the Fortran interface expected by the solver.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: step
         !! Cumulative number of steps taken along the curve.
      integer, intent(in) :: nfev
         !! Number of evaluations of `f` or `rho`.
      integer, intent(in) :: njev
         !! Number of evaluations of `fjac` or `rhojac`.
      real(dp), intent(in) :: s
         !! Arc length of the curve followed so far.
      real(dp), intent(in) :: lambda
         !! Current value of the homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Current value of the independent variable \(x\).
      integer, intent(out) :: ierr
         !! Value returned by the user callback; nonzero stops the solve.
      type(c_ptr), value :: data
         !! Pointer to the solver context `capi_context`.

      type(capi_context), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%monitor(int(n, c_int), int(step, c_int), int(nfev, c_int), &
                                 int(njev, c_int), s, lambda, x, context%user_data))

   end subroutine monitor_adapter

   ! --------------------------------------------------------------------------------------
   ! Helpers
   ! --------------------------------------------------------------------------------------

   logical function check_ready(context, source, x_ptr, code) result(ready)
   !! Check the preconditions shared by solve and restart.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      character(len=*), intent(in) :: source
         !! Name of the calling routine.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution array.
      integer(c_int), intent(out) :: code
         !! `HOMPACK_SUCCESS` if ready, `HOMPACK_INPUT_ERROR` otherwise.

      ready = .false.
      if (.not. context%solver%initialized) then
         code = set_status(context, HOMPACK_INPUT_ERROR, source, &
                           "Solver has not been initialized. Call `"//trim(context%prefix)// &
                           "_init_f` or `"//trim(context%prefix)//"_init_rho` first.")
         return
      end if
      if (.not. c_associated(x_ptr)) then
         code = set_status(context, HOMPACK_INPUT_ERROR, source, &
                           "Argument `x` must not be null.")
         return
      end if
      code = HOMPACK_SUCCESS
      ready = .true.

   end function check_ready

   integer(c_int) function publish_result(context, source, result, x_ptr, result_ptr) &
      result(code)
   !! Copy the solution to `x`, the metadata to the optional C result, and store the status.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      character(len=*), intent(in) :: source
         !! Name of the C function that was called.
      type(hompack_result), intent(in) :: result
         !! Result of the Fortran solver.
      type(c_ptr), intent(in) :: x_ptr
         !! Pointer to the solution array, `n` values.
      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_result`, or null.

      real(c_double), pointer :: x(:)
      type(result_c), pointer :: c_result
      type(hompack_status) :: status

      if (allocated(result%x)) then
         call c_f_pointer(x_ptr, x, [size(result%x)])
         x = result%x
      end if
      if (c_associated(result_ptr)) then
         call c_f_pointer(result_ptr, c_result)
         c_result%arc_length = result%arc_length
         c_result%lambda = result%lambda
         c_result%nfev = int(result%nfev, c_int)
         c_result%njev = int(result%njev, c_int)
         c_result%steps = int(result%steps, c_int)
         c_result%rtol_min = result%rtol_min
         c_result%atol_min = result%atol_min
      end if
      status = result%status
      status%source = source
      code = store_status(context, status)
   end function publish_result

   subroutine clear_result(result_ptr)
   !! Set all the fields of the optional C result to zero.

      type(c_ptr), intent(in) :: result_ptr
         !! Pointer to a `hompack_result`, or null.

      type(result_c), pointer :: c_result

      if (.not. c_associated(result_ptr)) return
      call c_f_pointer(result_ptr, c_result)
      c_result = result_c(arc_length=0.0_c_double, lambda=0.0_c_double, nfev=0, njev=0, steps=0, &
                          rtol_min=0.0_c_double, atol_min=0.0_c_double)
   end subroutine clear_result

   integer(c_int) function store_init_status(context, problem_type, status) result(code)
   !! Store the status of the initialization of a solver, under the name of the C function
   !! that was called, and return its code.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      integer, intent(in) :: problem_type
         !! Problem type given to `initialize`.
      type(hompack_status), intent(in) :: status
         !! Status returned by `initialize`.

      type(hompack_status) :: renamed

      renamed = status
      renamed%source = init_source(context, problem_type)
      code = store_status(context, renamed)

   end function store_init_status

   pure function init_source(context, problem_type) result(source)
   !! Name of the C function that initializes a solver for a problem type.

      type(capi_context), intent(in) :: context
         !! Solver context.
      integer, intent(in) :: problem_type
         !! Problem type.
      character(len=len(context%prefix) + 9) :: source
         !! Name of the function.

      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         source = trim(context%prefix)//"_init_rho"
      else
         source = trim(context%prefix)//"_init_f"
      end if

   end function init_source

   integer(c_int) function set_status(context, code, source, text) result(code_c)
   !! Store a status built by the C layer, and return its code.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      integer, intent(in) :: code
         !! Status code to store.
      character(len=*), intent(in) :: source
         !! Name of the routine that generated the status.
      character(len=*), intent(in) :: text
         !! Detailed status message.

      type(hompack_status) :: status

      status%code = code
      status%source = source
      status%text = text
      code_c = store_status(context, status)

   end function set_status

   integer(c_int) function store_status(context, status) result(code)
   !! Store the message of a status in the context, and return its code.

      type(capi_context), intent(inout) :: context
         !! Solver context.
      type(hompack_status), intent(in) :: status
         !! Status to store.

      context%message = trim(status%message())//c_null_char
      code = int(status%code, c_int)
   end function store_status

end module hompack_capi
