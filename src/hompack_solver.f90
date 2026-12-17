module hompack_solver
!! What the solvers have in common: the base type of the solver objects, with its `solve`
!! and `restart` procedures, the configuration and the state of the tracked curve shared by
!! all methods, and the result of a solve.
!!
!! A method extends [[solver_config]], [[curve_state]] and [[hompack_solver_base]]. Its
!! `initialize` validates its configuration and allocates its state between calls to
!! `begin_initialize` and `end_initialize`; its deferred procedures `reset_state` and
!! `track` do the work of `solve` and `restart`.

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks, HOMPACK_PROBLEM_NONE, &
                              HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
                              HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS, &
                                   HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR
   implicit none
   private

   public :: solver_config, check_solver_config
   public :: curve_state, hompack_result, hompack_solver_base

   integer, parameter, public :: TYPE_NAME_LEN = 32
      !! Length of the names of the solver types.

   type, abstract :: solver_config
   !! Configuration common to all solvers. A solver never modifies its configuration, other
   !! than by substituting the default values at initialization.
      integer :: max_steps = 1000
         !! Maximum number of steps allowed in each call of `solve` or `restart`.
   end type

   type :: curve_state
   !! State of the zero curve being tracked, common to all solvers. The state of each
   !! method extends this type.
      integer :: problem_type = HOMPACK_PROBLEM_NONE
         !! Problem type, set at the start of a solve.
      integer :: status = HOMPACK_NONE
         !! Status of the last tracking step: `HOMPACK_NONE` if no error occurred,
         !! otherwise an error code.
      integer :: limit = 0
         !! Number of steps still allowed in the current call.
      integer :: n = 0
         !! Problem dimension.
      integer :: steps = 0
         !! Cumulative number of steps taken along the zero curve, across restarts.
      integer :: nfev = 0
         !! Number of evaluations of `f` or `rho`, including those of finite differences.
      integer :: njev = 0
         !! Number of evaluations of the Jacobian callbacks `fjac` or `rhojac`.
      real(dp) :: s = zero
         !! Total arc length of the zero curve followed by the algorithm.
      real(dp) :: rtol_min = zero
         !! Lower bound that the solver has set on the relative tolerances, because smaller
         !! ones cannot be achieved. Zero if none.
      real(dp) :: atol_min = zero
         !! Lower bound that the solver has set on the absolute tolerances. Zero if none.
      real(dp), allocatable :: a(:)
         !! Parameter vector \(a\) for curve-tracking problems, or initial point for the
         !! fixed-point and zero-finding problems.
      real(dp), allocatable :: y(:)
         !! Current point `(lambda, x)` on the zero curve.
      real(dp), allocatable :: yold(:)
         !! Previous point found on the zero curve.
      real(dp), allocatable :: yp(:)
         !! Unit tangent vector to the zero curve at `y`.
      real(dp), allocatable :: ypold(:)
         !! Unit tangent vector to the zero curve at `yold`.
   contains
      procedure :: alloc => curve_state_alloc
      procedure :: reset => curve_state_reset
      procedure :: result => curve_state_result
      procedure :: report_step => curve_state_report_step
   end type

   type :: hompack_result
   !! Results of a solve or restart.
      real(dp) :: arc_length = zero
         !! Arc length of the zero curve until the solution was found.
      real(dp) :: lambda = zero
         !! Final value of the homotopy parameter \(\lambda\) at the solution.
      real(dp), allocatable :: x(:)
         !! Final value of the independent variable \(x\) at the solution.
      integer :: nfev = 0
         !! Number of evaluations of `f` or `rho`, including those of finite differences.
      integer :: njev = 0
         !! Number of evaluations of the Jacobian callbacks `fjac` or `rhojac`. Zero if the
         !! Jacobian is approximated by finite differences.
      integer :: steps = 0
         !! Cumulative number of steps taken along the zero curve, across restarts.
      real(dp) :: rtol_min = zero
         !! Lower bound on the relative tolerances, set by the solver when the requested
         !! ones cannot be achieved (`HOMPACK_TOL_INCREASED`). Zero if none. Requested
         !! tolerances below it are replaced by it.
      real(dp) :: atol_min = zero
         !! Lower bound on the absolute tolerances, like `rtol_min`.
      type(hompack_status) :: status
         !! Status.
   end type

   type, abstract :: hompack_solver_base
   !! Base type of the solver objects. Each solver has its own `initialize`, because the
   !! configuration differs between methods; `solve` and `restart` are common to all.
      integer :: problem_type = HOMPACK_PROBLEM_NONE
         !! Problem type.
      integer :: n = 0
         !! Problem dimension.
      integer :: dima = 0
         !! Dimension of the parameter vector \(a\).
      logical :: initialized = .false.
         !! Whether the last initialization succeeded.
      integer :: last_code = HOMPACK_NONE
         !! Status code of the last solve or restart.
      type(problem_callbacks), private :: callbacks
         !! User-supplied callbacks. Private, because the state can hold a copy of them: to change
         !! them, initialize the solver again.
   contains
      procedure, non_overridable :: solve => hompack_solver_base_solve
      procedure, non_overridable :: restart => hompack_solver_base_restart
      procedure, non_overridable :: begin_initialize => hompack_solver_base_begin_initialize
      procedure, non_overridable :: end_initialize => hompack_solver_base_end_initialize
      procedure, private :: check_solve => hompack_solver_base_check_solve
      procedure, private :: check_restart => hompack_solver_base_check_restart
      procedure(type_name_i), deferred :: type_name
      procedure(reset_state_i), deferred :: reset_state
      procedure(track_i), deferred :: track
   end type

   abstract interface
      pure function type_name_i(self) result(name)
      !! Name of the solver type, used to identify the source of a status.
      !! It has a fixed length, because gfortran stores the length of an allocatable result in
      !! static memory, which is not thread-safe.
         import :: hompack_solver_base, TYPE_NAME_LEN
         class(hompack_solver_base), intent(in) :: self
         character(len=TYPE_NAME_LEN) :: name
      end function type_name_i

      pure subroutine reset_state_i(self, x0, a)
      !! Set the start conditions of a new solve.
         import :: dp, hompack_solver_base
         class(hompack_solver_base), intent(inout) :: self
         real(dp), intent(in) :: x0(:)
         real(dp), intent(in), optional :: a(:)
      end subroutine reset_state_i

      subroutine track_i(self, callbacks, new_budget, result)
      !! Track the zero curve from the current state, and populate the result. If
      !! `new_budget`, `config%max_steps` steps are allowed; otherwise, those left over by
      !! the previous call.
         import :: hompack_solver_base, hompack_result, problem_callbacks
         class(hompack_solver_base), intent(inout) :: self
         type(problem_callbacks), intent(in) :: callbacks
         logical, intent(in) :: new_budget
         type(hompack_result), intent(inout) :: result
      end subroutine track_i
   end interface

contains

   pure subroutine curve_state_alloc(self, n, dima, stat)
   !! (Re)allocate the arrays of the curve state and set them to zero.

      class(curve_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(5)

      self%n = 0
      if (allocated(self%y)) deallocate (self%y)
      if (allocated(self%yold)) deallocate (self%yold)
      if (allocated(self%yp)) deallocate (self%yp)
      if (allocated(self%ypold)) deallocate (self%ypold)
      if (allocated(self%a)) deallocate (self%a)

      allocate (self%y(n + 1), source=zero, stat=ierr(1))
      allocate (self%yold(n + 1), source=zero, stat=ierr(2))
      allocate (self%yp(n + 1), source=zero, stat=ierr(3))
      allocate (self%ypold(n + 1), source=zero, stat=ierr(4))
      allocate (self%a(dima), source=zero, stat=ierr(5))

      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         return
      end if
      stat = 0

      ! Set problem dimension now that allocation is successful
      self%n = n

   end subroutine curve_state_alloc

   pure subroutine curve_state_reset(self, problem_type, x0, a)
   !! Set the start conditions of a new solve. The arrays must have been allocated.

      class(curve_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: problem_type
         !! Problem type.
      real(dp), intent(in) :: x0(:)
         !! Initial point at \(\lambda=0\), of size `self%n`.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector of the homotopy, for curve-tracking problems. For fixed-point
         !! and zero-finding problems, it is the initial point `x0`.

      self%problem_type = problem_type
      self%status = HOMPACK_NONE
      self%s = zero
      self%rtol_min = zero
      self%atol_min = zero
      self%nfev = 0
      self%njev = 0
      self%steps = 0

      self%y = zero
      self%yold = zero
      self%yp = zero
      self%ypold = zero
      self%y(2:) = x0
      self%yp(1) = one
      self%ypold(1) = one
      if (present(a)) then
         self%a(:) = a
      else
         self%a(:) = x0
      end if

   end subroutine curve_state_reset

   pure subroutine curve_state_result(self, code, result)
   !! Populate the result of a solve or restart. The status source of the result is left
   !! unchanged.

      class(curve_state), intent(in) :: self
         !! State object.
      integer, intent(in) :: code
         !! Status code of the call.
      type(hompack_result), intent(inout) :: result
         !! Result object.

      result%arc_length = self%s
      result%lambda = self%y(1)
      result%x = self%y(2:self%n + 1)
      result%nfev = self%nfev
      result%njev = self%njev
      result%steps = self%steps
      result%rtol_min = self%rtol_min
      result%atol_min = self%atol_min
      result%status%code = code

   end subroutine curve_state_result

   subroutine curve_state_report_step(self, callbacks, stop_requested)
   !! Count an accepted step along the curve, and report it to the user, if requested.

      class(curve_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(out) :: stop_requested
         !! Whether the `monitor` asked to stop.

      integer :: ierr

      stop_requested = .false.
      self%steps = self%steps + 1
      if (associated(callbacks%monitor)) then
         call callbacks%monitor(self%n, self%steps, self%nfev, self%njev, self%s, &
                                self%y(1), self%y(2:self%n + 1), ierr, callbacks%data)
         stop_requested = ierr /= 0
      end if

   end subroutine curve_state_report_step

   subroutine check_solver_config(config, status)
   !! Validate the configuration common to all solvers.

      class(solver_config), intent(in) :: config
         !! Configuration.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if an argument is invalid.

      if (config%max_steps < 1) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.max_steps` must be greater than zero."
      end if

   end subroutine check_solver_config

   function hompack_solver_base_solve(self, x0, a) result(result)
   !! Solve an initialized problem from the supplied initial point. Each call starts anew;
   !! use `restart` to continue the previous one.

      class(hompack_solver_base), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point for the solver. For fixed-point and zero-finding problems, this is
         !! the initial guess \(a\). For curve-tracking problems, this is the initial solution
         !! \(x_0\) at \(\lambda=0\).
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector \(a\) for curve-tracking problems. Required if the solver was
         !! initialized with `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(hompack_result) :: result

      result%status%source = trim(self%type_name())//".solve"
      call self%check_solve(x0, a, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      call self%reset_state(x0, a)
      call self%track(self%callbacks, .true., result)
      self%last_code = result%status%code

   end function hompack_solver_base_solve

   function hompack_solver_base_restart(self) result(result)
   !! Continue a solve whose previous status permits restart. After an iteration limit, a
   !! full budget of steps is granted; after a tolerance increase, the remaining steps of the
   !! interrupted call are used.

      class(hompack_solver_base), intent(inout) :: self
         !! Solver object.
      type(hompack_result) :: result

      result%status%source = trim(self%type_name())//".restart"
      call self%check_restart(result%status)
      if (result%status%code /= HOMPACK_NONE) return

      call self%track(self%callbacks, self%last_code == HOMPACK_ITER_LIMIT, result)
      self%last_code = result%status%code

   end function hompack_solver_base_restart

   subroutine hompack_solver_base_begin_initialize(self, problem_type, callbacks, n, dima, &
                                                   status)
   !! First part of `initialize`: validate the arguments common to all solvers, and store
   !! them. The solver stays uninitialized until `end_initialize`.

      class(hompack_solver_base), intent(inout) :: self
         !! Solver object.
      integer, intent(in) :: problem_type
         !! Problem type.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector `a`. Required for curve-tracking problems, and
         !! must be absent otherwise.
      type(hompack_status), intent(inout) :: status
         !! Its source is set, and its code is set to `HOMPACK_INPUT_ERROR`, with a
         !! description, if an argument is invalid.

      status%source = trim(self%type_name())//".initialize"
      self%initialized = .false.

      if (problem_type /= HOMPACK_PROBLEM_FIX_POINT .and. &
          problem_type /= HOMPACK_PROBLEM_ZERO_FIND .and. &
          problem_type /= HOMPACK_PROBLEM_CURVE_TRACK) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`problem_type` must be `HOMPACK_PROBLEM_FIX_POINT`, &
         &`HOMPACK_PROBLEM_ZERO_FIND`, or `HOMPACK_PROBLEM_CURVE_TRACK`."
         return
      end if

      if (n <= 0) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`n` must be greater or equal than one."
         return
      end if

      if (problem_type /= HOMPACK_PROBLEM_CURVE_TRACK) then
         if (.not. associated(callbacks%f)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Callback `f` must be provided for fixed-point and zero-finding problems."
            return
         end if
         if (present(dima)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Parameter vector dimension `dima` must not be provided for &
            &fixed-point and zero-finding problems."
            return
         end if
      else
         if (.not. associated(callbacks%rho)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Callback `rho` must be provided for curve-tracking problems."
            return
         end if
         if (.not. present(dima)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Parameter vector dimension `dima` must be provided for curve-tracking problems."
            return
         end if
         if (dima <= 0) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Parameter vector dimension `dima` must be greater than zero."
            return
         end if
      end if

      self%problem_type = problem_type
      self%n = n
      if (present(dima)) then
         self%dima = dima
      else
         self%dima = n
      end if
      self%callbacks = callbacks ! copy is intentional

   end subroutine hompack_solver_base_begin_initialize

   subroutine hompack_solver_base_end_initialize(self, stat, status)
   !! Last part of `initialize`, after the state has been allocated.

      class(hompack_solver_base), intent(inout) :: self
         !! Solver object.
      integer, intent(in) :: stat
         !! Error status of the allocation of the state.
      type(hompack_status), intent(inout) :: status
         !! Status of the initialization.

      if (stat /= 0) then
         status%code = HOMPACK_MEMORY_ERROR
         return
      end if

      self%last_code = HOMPACK_NONE
      self%initialized = .true.
      status%code = HOMPACK_SUCCESS
      status%text = "Initialization successful."

   end subroutine hompack_solver_base_end_initialize

   subroutine hompack_solver_base_check_solve(self, x0, a, status)
   !! Validate a call to `solve`.

      class(hompack_solver_base), intent(in) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if the call is invalid.

      if (.not. self%initialized) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Solver has not been initialized. Call `initialize` before `solve`."
         return
      end if

      if (size(x0) /= self%n) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Length of `x0` must be equal to `n` specified during initialization."
         return
      end if
      if (.not. all(ieee_is_finite(x0))) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "All elements of `x0` must be finite."
         return
      end if

      if (self%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (.not. present(a)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Parameter vector `a` must be provided for curve-tracking problems."
            return
         end if
         if (size(a) /= self%dima) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "Length of parameter vector `a` must match the dimension specified during initialization."
            return
         end if
         if (.not. all(ieee_is_finite(a))) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "All elements of parameter vector `a` must be finite."
            return
         end if
      else if (present(a)) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Parameter vector `a` must not be provided for fixed-point and &
         &zero-finding problems."
         return
      end if

   end subroutine hompack_solver_base_check_solve

   subroutine hompack_solver_base_check_restart(self, status)
   !! Validate a call to `restart`.

      class(hompack_solver_base), intent(in) :: self
         !! Solver object.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if the call is invalid.

      if (.not. self%initialized) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Solver has not been initialized. Call `initialize`, then `solve`."
         return
      end if

      if (self%last_code /= HOMPACK_TOL_INCREASED .and. &
          self%last_code /= HOMPACK_ITER_LIMIT) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Restart is only allowed if previous `solve` or `restart` ended &
         &with status code `HOMPACK_TOL_INCREASED` or `HOMPACK_ITER_LIMIT`."
         return
      end if

   end subroutine hompack_solver_base_check_restart

end module hompack_solver
