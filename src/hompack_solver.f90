module hompack_solver
!! What the solver objects have in common: the state of the curve being tracked, the result
!! of a solve, the abstract solver type and the validation of its arguments.

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: xf_callbacks, HOMPACK_PROBLEM_NONE, &
                              HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
                              HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_TOL_INCREASED, &
                                   HOMPACK_ITER_LIMIT, HOMPACK_INPUT_ERROR
   implicit none
   private

   public :: curve_state, hompack_result, hompack_solver_base

   type :: curve_state
   !! State of the zero curve being tracked, common to all solvers. The state of each
   !! method extends this type.
      integer :: problem_type = HOMPACK_PROBLEM_NONE
         !! Problem type, set at the start of a solve.
      integer :: status = HOMPACK_NONE
         !! Status of the last tracking step: `HOMPACK_NONE` if no error occurred,
         !! otherwise an error code.
      integer :: last_code = HOMPACK_NONE
         !! Status code of the last solve or restart.
      integer :: limit = 0
         !! Number of steps still allowed in the current call.
      integer :: n = 0
         !! Problem dimension.
      integer :: steps = 0
         !! Cumulative number of steps taken along the zero curve, across restarts.
      integer :: nfe = 0
         !! Number of homotopy Jacobian evaluations. If the Jacobian is approximated by
         !! finite differences, each count also involves `n` (or `n+1`) extra evaluations
         !! of `f` (or `rho`).
      real(dp) :: s = zero
         !! Total arc length of the zero curve followed by the algorithm.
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
      procedure :: alloc_curve => curve_state_alloc_curve
      procedure :: reset_curve => curve_state_reset_curve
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
      integer :: nfe = 0
         !! Number of homotopy Jacobian evaluations.
      integer :: steps = 0
         !! Cumulative number of steps taken along the zero curve, across restarts.
      type(hompack_status) :: status
         !! Status.
   end type

   type, abstract :: hompack_solver_base
   !! Base type of the solver objects. Each solver has its own `initialize`, because the
   !! configuration differs between methods, and implements `solve` and `restart`.
      integer :: problem_type = HOMPACK_PROBLEM_NONE
         !! Problem type.
      integer :: n = 0
         !! Problem dimension.
      integer :: dima = 0
         !! Dimension of the parameter vector \(a\).
      logical :: initialized = .false.
         !! Whether the last initialization succeeded.
      type(xf_callbacks) :: callbacks
         !! User-supplied callbacks.
   contains
      procedure(solve_i), deferred :: solve
      procedure(restart_i), deferred :: restart
      procedure :: check_problem => hompack_solver_base_check_problem
      procedure :: check_solve => hompack_solver_base_check_solve
      procedure :: check_restart => hompack_solver_base_check_restart
   end type

   abstract interface
      function solve_i(self, x0, a) result(result)
      !! Solve an initialized problem from the supplied initial point.
         import :: dp, hompack_solver_base, hompack_result
         class(hompack_solver_base), intent(inout) :: self
         real(dp), intent(in) :: x0(:)
         real(dp), intent(in), optional :: a(:)
         type(hompack_result) :: result
      end function solve_i

      function restart_i(self) result(result)
      !! Continue a solve whose previous status permits restart.
         import :: hompack_solver_base, hompack_result
         class(hompack_solver_base), intent(inout) :: self
         type(hompack_result) :: result
      end function restart_i
   end interface

contains

   pure subroutine curve_state_alloc_curve(self, n, dima, stat)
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

   end subroutine curve_state_alloc_curve

   pure subroutine curve_state_reset_curve(self, problem_type, x0, a)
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
      self%nfe = 0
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

   end subroutine curve_state_reset_curve

   subroutine curve_state_result(self, code, result)
   !! Record the outcome of a solve or restart, and populate its result. The status source
   !! of the result is left unchanged.

      class(curve_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: code
         !! Status code of the call.
      type(hompack_result), intent(inout) :: result
         !! Result object.

      self%last_code = code

      result%arc_length = self%s
      result%lambda = self%y(1)
      result%x = self%y(2:self%n + 1)
      result%nfe = self%nfe
      result%steps = self%steps
      result%status%code = code

   end subroutine curve_state_result

   subroutine curve_state_report_step(self, callbacks, stop_requested)
   !! Count an accepted step along the curve, and report it to the user, if requested.

      class(curve_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(out) :: stop_requested
         !! Whether the `monitor` asked to stop.

      integer :: ierr

      stop_requested = .false.
      self%steps = self%steps + 1
      if (associated(callbacks%monitor)) then
         call callbacks%monitor(self%n, self%steps, self%nfe, self%s, self%y(1), &
                                self%y(2:self%n + 1), ierr, callbacks%data)
         stop_requested = ierr /= 0
      end if

   end subroutine curve_state_report_step

   subroutine hompack_solver_base_check_problem(self, problem_type, callbacks, n, dima, &
                                                dima_used, status)
   !! Validate the arguments of `initialize` that are common to all solvers.

      class(hompack_solver_base), intent(in) :: self
         !! Solver object.
      integer, intent(in) :: problem_type
         !! Problem type.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector `a`. Required for curve-tracking problems, and
         !! must be absent otherwise.
      integer, intent(out) :: dima_used
         !! Dimension of the parameter vector: `dima` for curve tracking, `n` otherwise.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if an argument is invalid.

      dima_used = 0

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
         dima_used = n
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
         dima_used = dima
      end if

   end subroutine hompack_solver_base_check_problem

   subroutine hompack_solver_base_check_solve(self, last_code, x0, a, status)
   !! Validate a call to `solve`.

      class(hompack_solver_base), intent(in) :: self
         !! Solver object.
      integer, intent(in) :: last_code
         !! Status code of the last solve or restart.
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

      ! 'solve' can only be called once after 'initialize'. The tolerances and other
      ! parameters in the configuration may have been modified by the previous run, so they
      ! are only meant to be reused by 'restart'.
      if (last_code /= HOMPACK_NONE) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`solve` can only be called once after `initialize`. Use `restart`, &
         &or call `initialize` again."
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

   subroutine hompack_solver_base_check_restart(self, last_code, status)
   !! Validate a call to `restart`.

      class(hompack_solver_base), intent(in) :: self
         !! Solver object.
      integer, intent(in) :: last_code
         !! Status code of the last solve or restart.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if the call is invalid.

      if (.not. self%initialized) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Solver has not been initialized. Call `initialize`, then `solve`."
         return
      end if

      if (last_code /= HOMPACK_TOL_INCREASED .and. last_code /= HOMPACK_ITER_LIMIT) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Restart is only allowed if previous `solve` or `restart` ended &
         &with status code `HOMPACK_TOL_INCREASED` or `HOMPACK_ITER_LIMIT`."
         return
      end if

   end subroutine hompack_solver_base_check_restart

end module hompack_solver
