module hompack_nf_capi
!! C bindings for the [[hompack_nf]] object interface.
!!
!! The user callbacks are C functions. Each one is converted once, at initialization, to a
!! Fortran procedure pointer stored in the solver context, and is called through a thin
!! adapter whose interface matches the explicit-shape Fortran callback interface. The
!! adapters are module procedures that reach the context through the `data` pointer of
!! [[hompack_f_callbacks]], so no trampolines are needed and no arrays are copied.

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, c_f_procpointer, &
                            c_funptr, c_int, c_loc, c_null_char, c_null_ptr, c_ptr
   use hompack_kinds, only: dp
   use hompack_core, only: HOMPACK_PROBLEM_CURVE_TRACK, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, hompack_f_callbacks
   use hompack_nf, only: HOMPACK_NF_INPUT_ERROR, HOMPACK_NF_NONE, HOMPACK_NF_SUCCESS, &
                         NF_MESSAGE_LEN, NF_STATUS_TEXT, NF_STATUS_TEXT_LEN
   use hompack_nf, only: nf_config, nf_result, nf_solver, nf_status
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

   integer, parameter :: STATUS_LAST = ubound(NF_STATUS_TEXT, 1)
      !! Last row of [[NF_STATUS_TEXT]], used for unknown status codes.
   integer :: k_
      !! Implied-do variable of the initialization of [[status_strings]].

   character(kind=c_char, len=NF_STATUS_TEXT_LEN + 1), target :: &
      status_strings(HOMPACK_NF_NONE:STATUS_LAST) = &
      [character(kind=c_char, len=NF_STATUS_TEXT_LEN + 1) :: &
       (trim(NF_STATUS_TEXT(k_))//c_null_char, k_=HOMPACK_NF_NONE, STATUS_LAST)]
      !! NUL-terminated copies of [[NF_STATUS_TEXT]]. Never modified, hence thread-safe.

   character(kind=c_char, len=*), parameter :: NULL_HANDLE_TEXT = &
                                               "[ERROR, `hompack_nf_message`] Argument `solver` is null."//c_null_char
   character(kind=c_char, len=len(NULL_HANDLE_TEXT)), target :: &
      null_handle_message = NULL_HANDLE_TEXT
      !! Message returned for a null handle. Never modified, hence thread-safe.

   abstract interface
      function f_c(n, x, v, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: v(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function f_c

      function fjac_c(n, x, jac, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: jac(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function fjac_c

      function rho_c(n, dima, a, lambda, x, v, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
         integer(c_int), value :: dima
         real(c_double), intent(in) :: a(*)
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: v(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function rho_c

      function rhojac_c(n, dima, a, lambda, x, jac, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
         integer(c_int), value :: dima
         real(c_double), intent(in) :: a(*)
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: jac(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function rhojac_c

      function monitor_c(n, step, nfe, s, lambda, x, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: n
         integer(c_int), value :: step
         integer(c_int), value :: nfe
         real(c_double), value :: s
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function monitor_c
   end interface

   type, bind(C) :: nf_config_c
   !! Mirror of `hompack_nf_config`.
      real(c_double) :: arcre
      real(c_double) :: arcae
      real(c_double) :: ansre
      real(c_double) :: ansae
      real(c_double) :: cursw
      real(c_double) :: lideal
      real(c_double) :: rideal
      real(c_double) :: dideal
      real(c_double) :: hmin
      real(c_double) :: hmax
      real(c_double) :: bmin
      real(c_double) :: bmax
      real(c_double) :: p
      integer(c_int) :: max_steps
   end type nf_config_c

   type, bind(C) :: nf_result_c
   !! Mirror of `hompack_nf_result`.
      real(c_double) :: arc_length
      real(c_double) :: lambda
      integer(c_int) :: nfe
      integer(c_int) :: steps
   end type nf_result_c

   type :: nf_solver_c
   !! Solver context behind the opaque C handle.
      type(nf_solver) :: solver
      procedure(f_c), nopass, pointer :: f => null()
      procedure(fjac_c), nopass, pointer :: fjac => null()
      procedure(rho_c), nopass, pointer :: rho => null()
      procedure(rhojac_c), nopass, pointer :: rhojac => null()
      procedure(monitor_c), nopass, pointer :: monitor => null()
      type(c_ptr) :: user_data = c_null_ptr
      integer :: dima = 0
      character(kind=c_char, len=NF_MESSAGE_LEN + 1) :: message = c_null_char
         !! NUL-terminated message of the most recent operation.
   end type nf_solver_c

contains

   ! --------------------------------------------------------------------------------------
   ! Library information
   ! --------------------------------------------------------------------------------------

   function hompack_abi_version() result(version) bind(C)
      integer(c_int) :: version

      version = ABI_VERSION
   end function hompack_abi_version

   function hompack_nf_status_string(code) result(string) bind(C)
      integer(c_int), value :: code
      type(c_ptr) :: string

      if (code >= HOMPACK_NF_NONE .and. code < STATUS_LAST) then
         string = c_loc(status_strings(code))
      else
         string = c_loc(status_strings(STATUS_LAST))
      end if
   end function hompack_nf_status_string

   ! --------------------------------------------------------------------------------------
   ! Lifecycle
   ! --------------------------------------------------------------------------------------

   function hompack_nf_create() result(handle) bind(C)
      type(c_ptr) :: handle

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
      type(c_ptr), value :: handle

      type(nf_solver_c), pointer :: context

      if (.not. c_associated(handle)) return
      call c_f_pointer(handle, context)
      deallocate (context)
   end subroutine hompack_nf_destroy

   subroutine hompack_nf_config_defaults(config_ptr) bind(C)
      type(c_ptr), value :: config_ptr

      type(nf_config) :: config

      if (.not. c_associated(config_ptr)) return
      call config_to_c(config, config_ptr)
   end subroutine hompack_nf_config_defaults

   ! --------------------------------------------------------------------------------------
   ! Initialization
   ! --------------------------------------------------------------------------------------

   function hompack_nf_init_f(handle, problem_type, n, f, fjac, monitor, data, config_ptr) &
      result(code) bind(C)
      type(c_ptr), value :: handle
      integer(c_int), value :: problem_type
      integer(c_int), value :: n
      type(c_funptr), value :: f
      type(c_funptr), value :: fjac
      type(c_funptr), value :: monitor
      type(c_ptr), value :: data
      type(c_ptr), value :: config_ptr
      integer(c_int) :: code

      character(len=*), parameter :: source = "hompack_nf_init_f"
      type(nf_solver_c), pointer :: context
      type(hompack_f_callbacks) :: callbacks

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
      type(c_ptr), value :: handle
      integer(c_int), value :: n
      integer(c_int), value :: dima
      type(c_funptr), value :: rho
      type(c_funptr), value :: rhojac
      type(c_funptr), value :: monitor
      type(c_ptr), value :: data
      type(c_ptr), value :: config_ptr
      integer(c_int) :: code

      type(nf_solver_c), pointer :: context
      type(hompack_f_callbacks) :: callbacks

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

   ! --------------------------------------------------------------------------------------
   ! Solution
   ! --------------------------------------------------------------------------------------

   function hompack_nf_solve(handle, x0_ptr, a_ptr, x_ptr, result_ptr) result(code) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr), value :: x0_ptr
      type(c_ptr), value :: a_ptr
      type(c_ptr), value :: x_ptr
      type(c_ptr), value :: result_ptr
      integer(c_int) :: code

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
      type(c_ptr), value :: handle
      type(c_ptr), value :: x_ptr
      type(c_ptr), value :: result_ptr
      integer(c_int) :: code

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

   ! --------------------------------------------------------------------------------------
   ! Queries (they do not change the status of the solver)
   ! --------------------------------------------------------------------------------------

   function hompack_nf_get_config(handle, config_ptr) result(code) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr), value :: config_ptr
      integer(c_int) :: code

      type(nf_solver_c), pointer :: context

      code = HOMPACK_NF_INPUT_ERROR
      if (.not. get_context(handle, context)) return
      if (.not. c_associated(config_ptr)) return
      if (.not. context%solver%initialized) return

      call config_to_c(context%solver%config, config_ptr)
      code = HOMPACK_NF_SUCCESS
   end function hompack_nf_get_config

   function hompack_nf_message(handle) result(message) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr) :: message

      type(nf_solver_c), pointer :: context

      if (get_context(handle, context)) then
         message = c_loc(context%message)
      else
         message = c_loc(null_handle_message)
      end if
   end function hompack_nf_message

   ! --------------------------------------------------------------------------------------
   ! Callback adapters: explicit-shape Fortran interface -> C function
   ! --------------------------------------------------------------------------------------

   subroutine f_adapter(n, x, v, ierr, data)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%f(int(n, c_int), x, v, context%user_data))
   end subroutine f_adapter

   subroutine fjac_adapter(n, x, jac, ierr, data)
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%fjac(int(n, c_int), x, jac, context%user_data))
   end subroutine fjac_adapter

   subroutine rho_adapter(n, dima, a, lambda, x, v, ierr, data)
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rho(int(n, c_int), int(dima, c_int), a, lambda, x, v, &
                             context%user_data))
   end subroutine rho_adapter

   subroutine rhojac_adapter(n, dima, a, lambda, x, jac, ierr, data)
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%rhojac(int(n, c_int), int(dima, c_int), a, lambda, x, jac, &
                                context%user_data))
   end subroutine rhojac_adapter

   subroutine monitor_adapter(n, step, nfe, s, lambda, x, ierr, data)
      integer, intent(in) :: n
      integer, intent(in) :: step
      integer, intent(in) :: nfe
      real(dp), intent(in) :: s
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      ierr = int(context%monitor(int(n, c_int), int(step, c_int), int(nfe, c_int), s, lambda, &
                                 x, context%user_data))
   end subroutine monitor_adapter

   ! --------------------------------------------------------------------------------------
   ! Helpers
   ! --------------------------------------------------------------------------------------

   logical function get_context(handle, context) result(found)
      type(c_ptr), intent(in) :: handle
      type(nf_solver_c), pointer, intent(out) :: context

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
      type(nf_solver_c), intent(inout), target :: context
      type(hompack_f_callbacks), intent(inout) :: callbacks
      type(c_funptr), intent(in) :: monitor
      type(c_ptr), intent(in) :: data

      if (c_associated(monitor)) then
         call c_f_procpointer(monitor, context%monitor)
         callbacks%monitor => monitor_adapter
      end if
      context%user_data = data
      callbacks%data = c_loc(context)
   end subroutine bind_common

   integer(c_int) function finish_init(context, callbacks, problem_type, n, dima, config_ptr) &
      result(code)
      type(nf_solver_c), intent(inout) :: context
      type(hompack_f_callbacks), intent(in) :: callbacks
      integer, intent(in) :: problem_type
      integer, intent(in) :: n
      integer, intent(in) :: dima
      type(c_ptr), intent(in) :: config_ptr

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
      character(len=*), intent(in) :: source
      type(c_ptr), intent(in) :: x_ptr
      integer(c_int), intent(out) :: code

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
      type(nf_result), intent(in) :: result
      type(c_ptr), intent(in) :: x_ptr
      type(c_ptr), intent(in) :: result_ptr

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
      type(c_ptr), intent(in) :: result_ptr

      type(nf_result_c), pointer :: result_c

      if (.not. c_associated(result_ptr)) return
      call c_f_pointer(result_ptr, result_c)
      result_c = nf_result_c(arc_length=0.0_c_double, lambda=0.0_c_double, nfe=0, steps=0)
   end subroutine clear_result

   integer(c_int) function set_status(context, code, source, text) result(code_c)
   !! Store a status built by the C layer, and return its code.
      type(nf_solver_c), intent(inout) :: context
      integer, intent(in) :: code
      character(len=*), intent(in) :: source
      character(len=*), intent(in) :: text

      type(nf_status) :: status

      status%code = code
      status%source = source
      status%text = text
      code_c = store_status(context, status)
   end function set_status

   integer(c_int) function store_status(context, status) result(code)
   !! Store the message of a status in the context, and return its code.
      type(nf_solver_c), intent(inout) :: context
      type(nf_status), intent(in) :: status

      context%message = trim(status%message())//c_null_char
      code = int(status%code, c_int)
   end function store_status

   subroutine config_from_c(config_ptr, config)
      type(c_ptr), intent(in) :: config_ptr
      type(nf_config), intent(out) :: config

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
      type(nf_config), intent(in) :: config
      type(c_ptr), intent(in) :: config_ptr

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
