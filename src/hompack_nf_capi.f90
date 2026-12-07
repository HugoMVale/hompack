module hompack_nf_capi
!! C bindings for the [[hompack_nf]] object interface.

   use iso_c_binding, only: c_associated, c_char, c_double, c_f_pointer, &
                            c_f_procpointer, c_funptr, c_int, c_loc, c_null_char, &
                            c_null_funptr, c_null_ptr, c_ptr, c_size_t
   use hompack_kinds, only: dp
   use hompack_core, only: HOMPACK_PROBLEM_CURVE_TRACK, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND
   use hompack_core, only: hompack_f_callbacks
   use hompack_nf, only: HOMPACK_NF_INPUT_ERROR, HOMPACK_NF_NONE, HOMPACK_NF_SUCCESS
   use hompack_nf, only: nf_config, nf_result, nf_solver, nf_status
   use hompack_io, only: copy_string_fortran_to_c
   implicit none
   private

   integer(c_int), parameter :: STATUS_MESSAGE_SIZE = 512
   real(c_double), parameter :: zero_c = 0.0_c_double

   abstract interface
      function nf_f_c_callback(x, v, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: v(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function nf_f_c_callback

      function nf_fjac_c_callback(x, jac, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: jac(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function nf_fjac_c_callback

      function nf_rho_c_callback(a, lambda, x, v, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         real(c_double), intent(in) :: a(*)
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: v(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function nf_rho_c_callback

      function nf_rhojac_c_callback(a, lambda, x, jac, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         real(c_double), intent(in) :: a(*)
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         real(c_double), intent(out) :: jac(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function nf_rhojac_c_callback

      function nf_monitor_c_callback(step, nfe, s, lambda, x, data) result(ierr) bind(C)
         import :: c_double, c_int, c_ptr
         integer(c_int), value :: step
         integer(c_int), value :: nfe
         real(c_double), value :: s
         real(c_double), value :: lambda
         real(c_double), intent(in) :: x(*)
         type(c_ptr), value :: data
         integer(c_int) :: ierr
      end function nf_monitor_c_callback
   end interface

   type, bind(C) :: nf_callbacks_c
      type(c_funptr) :: f = c_null_funptr
      type(c_funptr) :: fjac = c_null_funptr
      type(c_funptr) :: rho = c_null_funptr
      type(c_funptr) :: rhojac = c_null_funptr
      type(c_funptr) :: monitor = c_null_funptr
      type(c_ptr) :: data = c_null_ptr
   end type nf_callbacks_c

   type, bind(C) :: nf_config_c
      real(c_double) :: arcre = zero_c
      real(c_double) :: arcae = zero_c
      real(c_double) :: ansre = zero_c
      real(c_double) :: ansae = zero_c
      real(c_double) :: cursw = zero_c
      real(c_double) :: sspar(8) = zero_c
      integer(c_int) :: max_steps = 0
   end type nf_config_c

   type, bind(C) :: nf_status_c
      integer(c_int) :: code = HOMPACK_NF_NONE
      character(kind=c_char) :: message(STATUS_MESSAGE_SIZE) = c_null_char
   end type nf_status_c

   type, bind(C) :: nf_result_c
      real(c_double) :: arc_length = zero_c
      real(c_double) :: lambda = zero_c
      integer(c_int) :: nfe = 0
      type(nf_status_c) :: status
   end type nf_result_c

   type :: nf_solver_c
      type(nf_solver) :: solver
      type(c_funptr) :: f = c_null_funptr
      type(c_funptr) :: fjac = c_null_funptr
      type(c_funptr) :: rho = c_null_funptr
      type(c_funptr) :: rhojac = c_null_funptr
      type(c_funptr) :: monitor = c_null_funptr
      type(c_ptr) :: user_data = c_null_ptr
      type(nf_status) :: last_status
      integer(c_int) :: n = 0
      integer(c_int) :: dima = 0
   end type nf_solver_c

   public :: hompack_nf_create
   public :: hompack_nf_destroy
   public :: hompack_nf_config_defaults
   public :: hompack_nf_initialize
   public :: hompack_nf_solve
   public :: hompack_nf_restart
   public :: hompack_nf_get_status

contains

   function hompack_nf_create() result(handle) bind(C)

      type(c_ptr) :: handle

      type(nf_solver_c), pointer :: context
      integer :: ierr

      handle = c_null_ptr
      allocate (context, stat=ierr)
      if (ierr /= 0) return

      context%last_status%code = HOMPACK_NF_NONE
      context%last_status%source = "hompack_nf_create"
      context%last_status%text = "Solver object created."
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

      type(nf_config_c), pointer :: config_c
      type(nf_config) :: config

      if (.not. c_associated(config_ptr)) return
      call c_f_pointer(config_ptr, config_c)
      config_c%arcre = real(config%arcre, c_double)
      config_c%arcae = real(config%arcae, c_double)
      config_c%ansre = real(config%ansre, c_double)
      config_c%ansae = real(config%ansae, c_double)
      config_c%cursw = real(config%cursw, c_double)
      config_c%sspar = real(config%sspar, c_double)
      config_c%max_steps = int(config%max_steps, c_int)
   end subroutine hompack_nf_config_defaults

   function hompack_nf_initialize(handle, problem_type, n, dima, callbacks_ptr, config_ptr) &
      result(code) bind(C)
      type(c_ptr), value :: handle
      integer(c_int), value :: problem_type
      integer(c_int), value :: n
      integer(c_int), value :: dima
      type(c_ptr), value :: callbacks_ptr
      type(c_ptr), value :: config_ptr
      integer(c_int) :: code

      type(nf_solver_c), pointer :: context
      type(nf_callbacks_c), pointer :: callbacks_c
      type(hompack_f_callbacks) :: callbacks
      type(nf_config) :: config

      if (.not. get_context(handle, context)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if

      ! A failed initialization always leaves the solver uninitialized, whatever the cause
      context%solver%initialized = .false.

      if (.not. c_associated(callbacks_ptr)) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_initialize", &
                         "Argument `callbacks` must not be null.")
         code = context%last_status%code
         return
      end if
      call c_f_pointer(callbacks_ptr, callbacks_c)

      if (c_associated(callbacks_c%monitor)) callbacks%monitor => nf_monitor_adapter

      if (problem_type == HOMPACK_PROBLEM_FIX_POINT .or. problem_type == HOMPACK_PROBLEM_ZERO_FIND) then
         if (c_associated(callbacks_c%f)) callbacks%f => nf_f_adapter
         if (c_associated(callbacks_c%fjac)) callbacks%fjac => nf_fjac_adapter
      else if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (c_associated(callbacks_c%rho)) callbacks%rho => nf_rho_adapter
         if (c_associated(callbacks_c%rhojac)) callbacks%rhojac => nf_rhojac_adapter
      end if

      context%f = callbacks_c%f
      context%fjac = callbacks_c%fjac
      context%rho = callbacks_c%rho
      context%rhojac = callbacks_c%rhojac
      context%monitor = callbacks_c%monitor
      context%user_data = callbacks_c%data
      context%n = n
      context%dima = dima
      callbacks%data = c_loc(context)

      if (c_associated(config_ptr)) call config_from_c(config_ptr, config)
      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         context%last_status = context%solver%initialize( &
                               int(problem_type), callbacks, int(n), dima=int(dima), config=config)
      else
         context%last_status = context%solver%initialize( &
                               int(problem_type), callbacks, int(n), config=config)
      end if

      code = int(context%last_status%code, c_int)
   end function hompack_nf_initialize

   function hompack_nf_solve(handle, x0_ptr, x0_length, a_ptr, a_length, x_ptr, x_length, &
                             result_ptr) result(code) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr), value :: x0_ptr
      integer(c_size_t), value :: x0_length
      type(c_ptr), value :: a_ptr
      integer(c_size_t), value :: a_length
      type(c_ptr), value :: x_ptr
      integer(c_size_t), value :: x_length
      type(c_ptr), value :: result_ptr
      integer(c_int) :: code

      real(c_double), pointer :: a(:)
      real(c_double), pointer :: x0(:)
      type(nf_solver_c), pointer :: context
      type(nf_result) :: result
      type(nf_status) :: status

      if (.not. get_context(handle, context)) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%source = "hompack_nf_solve"
         status%text = "Argument `solver` must not be null."
         code = publish_failure(status, result_ptr)
         return
      end if

      if (.not. context%solver%initialized) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_solve", &
                         "Solver has not been initialized. Call `hompack_nf_initialize` first.")
         code = publish_failure(context%last_status, result_ptr)
         return
      end if
      if (x0_length /= int(context%n, c_size_t) .or. .not. c_associated(x0_ptr)) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_solve", &
                         "Argument `x0` must contain exactly `n` elements and must not be null.")
         code = publish_failure(context%last_status, result_ptr)
         return
      end if
      if (x_length /= int(context%n, c_size_t) .or. .not. c_associated(x_ptr)) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_solve", &
                         "Argument `x` must contain exactly `n` elements and must not be null.")
         code = publish_failure(context%last_status, result_ptr)
         return
      end if

      call c_f_pointer(x0_ptr, x0, [context%n])
      if (context%solver%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (a_length /= int(context%dima, c_size_t) .or. .not. c_associated(a_ptr)) then
            call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_solve", &
                            "Argument `a` must contain exactly `dima` elements for curve tracking.")
            code = publish_failure(context%last_status, result_ptr)
            return
         end if
         call c_f_pointer(a_ptr, a, [context%dima])
         result = context%solver%solve(x0, a)
      else
         if (a_length /= 0_c_size_t .or. c_associated(a_ptr)) then
            call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_solve", &
                            "Argument `a` must be null and have length zero for this problem type.")
            code = publish_failure(context%last_status, result_ptr)
            return
         end if
         result = context%solver%solve(x0)
      end if

      context%last_status = result%status
      call publish_result(context%last_status, result, context%n, x_ptr, result_ptr)
      code = int(context%last_status%code, c_int)
   end function hompack_nf_solve

   function hompack_nf_restart(handle, x_ptr, x_length, result_ptr) result(code) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr), value :: x_ptr
      integer(c_size_t), value :: x_length
      type(c_ptr), value :: result_ptr
      integer(c_int) :: code

      type(nf_solver_c), pointer :: context
      type(nf_result) :: result
      type(nf_status) :: status

      if (.not. get_context(handle, context)) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%source = "hompack_nf_restart"
         status%text = "Argument `solver` must not be null."
         code = publish_failure(status, result_ptr)
         return
      end if
      if (.not. context%solver%initialized) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_restart", &
                         "Solver has not been initialized. Call `hompack_nf_initialize` first.")
         code = publish_failure(context%last_status, result_ptr)
         return
      end if
      if (x_length /= int(context%n, c_size_t) .or. .not. c_associated(x_ptr)) then
         call set_status(context, HOMPACK_NF_INPUT_ERROR, "hompack_nf_restart", &
                         "Argument `x` must contain exactly `n` elements and must not be null.")
         code = publish_failure(context%last_status, result_ptr)
         return
      end if

      result = context%solver%restart()
      context%last_status = result%status
      call publish_result(context%last_status, result, context%n, x_ptr, result_ptr)
      code = int(context%last_status%code, c_int)
   end function hompack_nf_restart

   function hompack_nf_get_status(handle, status_ptr) result(code) bind(C)
      type(c_ptr), value :: handle
      type(c_ptr), value :: status_ptr
      integer(c_int) :: code

      type(nf_solver_c), pointer :: context
      type(nf_status) :: status

      if (.not. c_associated(status_ptr)) then
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if
      if (.not. get_context(handle, context)) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%source = "hompack_nf_get_status"
         status%text = "Argument `solver` must not be null."
         call publish_status(status, status_ptr)
         code = HOMPACK_NF_INPUT_ERROR
         return
      end if

      call publish_status(context%last_status, status_ptr)
      code = HOMPACK_NF_SUCCESS
   end function hompack_nf_get_status

   logical function get_context(handle, context) result(found)
      type(c_ptr), intent(in) :: handle
      type(nf_solver_c), pointer, intent(out) :: context

      found = c_associated(handle)
      if (found) call c_f_pointer(handle, context)
   end function get_context

   subroutine nf_f_adapter(x, v, ierr, data)
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      procedure(nf_f_c_callback), pointer :: callback
      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      call c_f_procpointer(context%f, callback)
      ierr = int(callback(x, v, context%user_data))
   end subroutine nf_f_adapter

   subroutine nf_fjac_adapter(x, jac, ierr, data)
   !! Pass the column-major `jac` (leading dimension `n`) to the C callback. The actual argument is a
   !! full-height column slice of the solver workspace, hence contiguous: no copy is made.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: jac(:, :)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      procedure(nf_fjac_c_callback), pointer :: callback
      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      call c_f_procpointer(context%fjac, callback)
      ierr = int(callback(x, jac, context%user_data))
   end subroutine nf_fjac_adapter

   subroutine nf_rho_adapter(a, lambda, x, v, ierr, data)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      procedure(nf_rho_c_callback), pointer :: callback
      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      call c_f_procpointer(context%rho, callback)
      ierr = int(callback(a, lambda, x, v, context%user_data))
   end subroutine nf_rho_adapter

   subroutine nf_rhojac_adapter(a, lambda, x, jac, ierr, data)
   !! Pass the column-major `jac` (leading dimension `n`) to the C callback. The actual argument is a
   !! full-height column slice of the solver workspace, hence contiguous: no copy is made.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: jac(:, :)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      procedure(nf_rhojac_c_callback), pointer :: callback
      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      call c_f_procpointer(context%rhojac, callback)
      ierr = int(callback(a, lambda, x, jac, context%user_data))
   end subroutine nf_rhojac_adapter

   subroutine nf_monitor_adapter(step, nfe, s, lambda, x, ierr, data)
      integer, intent(in) :: step
      integer, intent(in) :: nfe
      real(dp), intent(in) :: s
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      procedure(nf_monitor_c_callback), pointer :: callback
      type(nf_solver_c), pointer :: context

      call c_f_pointer(data, context)
      call c_f_procpointer(context%monitor, callback)
      ierr = int(callback(int(step, c_int), int(nfe, c_int), s, lambda, x, context%user_data))
   end subroutine nf_monitor_adapter

   subroutine config_from_c(config_ptr, config)
      type(c_ptr), intent(in) :: config_ptr
      type(nf_config), intent(out) :: config

      type(nf_config_c), pointer :: config_c

      call c_f_pointer(config_ptr, config_c)
      config%arcre = config_c%arcre
      config%arcae = config_c%arcae
      config%ansre = config_c%ansre
      config%ansae = config_c%ansae
      config%cursw = config_c%cursw
      config%sspar = config_c%sspar
      config%max_steps = int(config_c%max_steps)
   end subroutine config_from_c

   subroutine set_status(context, code, source, text)
      type(nf_solver_c), intent(inout) :: context
      integer, intent(in) :: code
      character(len=*), intent(in) :: source
      character(len=*), intent(in) :: text

      context%last_status%code = code
      context%last_status%source = source
      context%last_status%text = text
   end subroutine set_status

   integer(c_int) function publish_failure(status, result_ptr) result(code)
      type(nf_status), intent(in) :: status
      type(c_ptr), intent(in) :: result_ptr

      type(nf_result_c), pointer :: result_c

      if (c_associated(result_ptr)) then
         call c_f_pointer(result_ptr, result_c)
         result_c%arc_length = zero_c
         result_c%lambda = zero_c
         result_c%nfe = 0
         call status_to_c(status, result_c%status)
      end if
      code = int(status%code, c_int)
   end function publish_failure

   subroutine publish_result(status, result, n, x_ptr, result_ptr)
      type(nf_status), intent(in) :: status
      type(nf_result), intent(in) :: result
      integer(c_int), intent(in) :: n
      type(c_ptr), intent(in) :: x_ptr
      type(c_ptr), intent(in) :: result_ptr

      real(c_double), pointer :: x(:)
      type(nf_result_c), pointer :: result_c

      call c_f_pointer(x_ptr, x, [n])
      if (allocated(result%x)) x = result%x

      if (c_associated(result_ptr)) then
         call c_f_pointer(result_ptr, result_c)
         result_c%arc_length = real(result%arc_length, c_double)
         result_c%lambda = real(result%lambda, c_double)
         result_c%nfe = int(result%nfe, c_int)
         call status_to_c(status, result_c%status)
      end if
   end subroutine publish_result

   subroutine publish_status(status, status_ptr)
      type(nf_status), intent(in) :: status
      type(c_ptr), intent(in) :: status_ptr

      type(nf_status_c), pointer :: status_c

      call c_f_pointer(status_ptr, status_c)
      call status_to_c(status, status_c)
   end subroutine publish_status

   subroutine status_to_c(status, status_c)
      type(nf_status), intent(in) :: status
      type(nf_status_c), intent(out) :: status_c

      call copy_string_fortran_to_c(status%message(), status_c%message)
      status_c%code = int(status%code, c_int)
   end subroutine status_to_c

end module hompack_nf_capi
