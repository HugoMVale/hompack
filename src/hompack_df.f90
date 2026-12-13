module hompack_df
!! Specific routines for the [[fixpdf]] solver, which follows the zero curve of the
!! homotopy map by integrating the ordinary differential equation that defines it.

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one
   use hompack_core, only: xf_callbacks, hompack_status, HOMPACK_STATUS_TABLE, &
                           homotopy_jacobian, factor_jacobian, kernel_tangent, root, root_state
   use hompack_core, only: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_core, only: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, &
                           HOMPACK_ITER_LIMIT, HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, &
                           HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, &
                           HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, HOMPACK_NONFINITE, &
                           HOMPACK_INACCURATE
   use hompack_ode, only: ode_system, adams_integrator
   use hompack_solver, only: curve_state, hompack_result, hompack_solver_base
   implicit none
   private

   public :: df_state, df_config, df_solver

   ! Shared entities, re-exported so that users of this solver need no other module
   public :: xf_callbacks, hompack_status, hompack_result, HOMPACK_STATUS_TABLE
   public :: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
             HOMPACK_PROBLEM_CURVE_TRACK
   public :: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
             HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, HOMPACK_INPUT_ERROR, &
             HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, HOMPACK_INTERNAL_ERROR, &
             HOMPACK_STOPPED, HOMPACK_NONFINITE, HOMPACK_INACCURATE

   real(dp), parameter :: INITIAL_STEP = 0.1_dp
      !! Nominal initial step size of the ODE integrator.
   real(dp), parameter :: LAMBDA_FINAL_STAGE = 0.99_dp
      !! Value of \(\lambda\) from which the curve is tracked with the final tolerance.
   real(dp), parameter :: MAX_ARC_FACTOR = 7.0_dp
      !! The curve is restarted when the arc length since the last restart exceeds this
      !! factor times \(\sqrt{n+1}\).

   type :: df_workspace
   !! Workspace of [[df_solver]].
      real(dp), allocatable :: qr(:, :)
         !! Homotopy Jacobian and its QR factorization. `Shape: (n, n+1)`.
      real(dp), allocatable :: tau(:)
         !! Scalar factors of the QR factorization. `Shape: (n+1)`.
      real(dp), allocatable :: work(:)
         !! Workspace of the QR factorization. `Shape: (3*n+3)`.
      real(dp), allocatable :: z(:)
         !! Workspace of the tangent computation. `Shape: (n+1)`.
      integer, allocatable :: pivot(:)
         !! Pivot indices of the QR factorization. `Shape: (n+1)`.
      real(dp), allocatable :: wt(:)
         !! Weights of the error criterion of the integrator. `Shape: (n+1)`.
      real(dp), allocatable :: yi(:)
         !! Interpolated point. `Shape: (n+1)`.
      real(dp), allocatable :: ypi(:)
         !! Interpolated derivative. `Shape: (n+1)`.
      real(dp), allocatable :: aold(:)
         !! Previous parameter vector. `Shape: (dima)`.
   end type

   type, extends(curve_state) :: df_state
   !! State variables for [[df_solver]].
      real(dp) :: tracktol = zero
         !! Local error tolerance currently used by the integrator.
      real(dp) :: arc_offset = zero
         !! Arc length followed before the last restart of the arc length.
      logical :: final_stage = .false.
         !! Whether \(\lambda\) has passed `LAMBDA_FINAL_STAGE`, so that the final tolerance
         !! is in use.
      type(adams_integrator) :: integrator
         !! ODE integrator, whose independent variable is the arc length.
      type(df_workspace) :: workspace
         !! Workspace.
   contains
      procedure :: alloc => df_state_alloc
      procedure :: reset => df_state_reset
   end type

   type, extends(ode_system) :: tangent_field
   !! Differential equation \(dy/ds\) satisfied by the zero curve: the unit tangent vector.
      type(df_state), pointer :: state => null()
         !! State of the solver.
      type(xf_callbacks) :: callbacks
         !! User-supplied callbacks.
   contains
      procedure :: derivative => tangent_field_derivative
   end type

   type :: df_config
   !! Container to hold the configuration for a call to [[df_solver]].
      real(dp) :: arctol = zero
         !! Local error tolerance of the integrator while tracking the zero curve. If
         !! nonpositive, the default value `arctol=0.5*sqrt(anstol)` is used, or a hundredth
         !! of it for curve-tracking problems without the `rhoa` callback.
      real(dp) :: anstol = 1e-10_dp
         !! Local error tolerance of the integrator near the solution. For fixed-point and
         !! zero-finding problems, and for curve tracking with `rhoa`, it is approximately
         !! the mixed absolute and relative error of the final solution. Without `rhoa`, the
         !! error made while tracking with `arctol` remains, and the solution is typically
         !! less accurate than `anstol`.
      integer :: max_steps = 1000
         !! Maximum number of steps allowed in the main loop.
   end type

   type, extends(hompack_solver_base) :: df_solver
   !! Container to hold the state variables and user-supplied callbacks for [[fixpdf]].
      type(df_state) :: state
      type(df_config) :: config
   contains
      procedure :: initialize => df_solver_initialize
      procedure :: solve => df_solver_solve
      procedure :: restart => df_solver_restart
   end type

contains

   type(hompack_status) function df_solver_initialize( &
      self, problem_type, callbacks, n, dima, config) result(status)
   !! This function initializes a [[df_solver]] object for a specified problem type,
   !! user-supplied callbacks, and configuration parameters.

      class(df_solver), intent(inout) :: self
         !! Solver object.
      integer, intent(in) :: problem_type
         !! Problem type. Must be one of the following:
         !! * `HOMPACK_PROBLEM_FIX_POINT` : solve \( F(x) = x \).
         !! * `HOMPACK_PROBLEM_ZERO_FIND` : solve \( F(x) = 0 \).
         !! * `HOMPACK_PROBLEM_CURVE_TRACK` : track a zero curve of \( \rho(a,\lambda,x) = 0 \).
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines. Required callbacks
         !! depend on `problem_type` as follows:
         !! * For `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`, callback `f`
         !!   must be provided. Callback `fjac` is optional.
         !! * For `HOMPACK_PROBLEM_CURVE_TRACK`, callback `rho` must be provided. Callbacks
         !!   `rhojac` and `rhoa` are optional. Without `rhoa`, the parameter vector `a`
         !!   stays fixed; with it, `a` is recomputed when the curve is restarted, which
         !!   removes the integration error accumulated until then, provided that the
         !!   solutions of \( \rho(a,1,x) = 0 \) do not depend on \(a\). Providing `rhoa`
         !!   is recommended if such a function can be written.
         !!
         !! If the Jacobian callback is not provided, the Jacobian is approximated by forward
         !! finite differences. Since this solver has no Newton correction, the accuracy of
         !! the solution is then limited by that of the approximation.
      integer, intent(in) :: n
         !! Problem dimension, i.e., the dimension of the independent variable \(x\).
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector \(a\) for curve-tracking problems. Required if
         !! `problem_type` is `HOMPACK_PROBLEM_CURVE_TRACK`.
      type(df_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.

      integer :: dima_, ierr
      type(df_config) :: config_

      status%source = "df_solver.initialize"
      self%initialized = .false.

      call self%check_problem(problem_type, callbacks, n, dima, dima_, status)
      if (status%code /= HOMPACK_NONE) return

      if (present(config)) config_ = config

      ! Validate configuration parameters
      if (config_%max_steps < 1) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.max_steps` must be greater than zero."
         return
      end if
      ! Check finiteness first: comparisons with NaN are always false
      if (.not. all(ieee_is_finite([config_%arctol, config_%anstol]))) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.arctol` and `anstol` must be finite."
         return
      end if
      if (config_%anstol <= zero) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.anstol` must be greater than zero."
         return
      end if

      ! Substitute the default of the optional parameter, so that the configuration stored
      ! in the solver is the one in effect
      if (config_%arctol <= zero) then
         config_%arctol = sqrt(config_%anstol)/2
         ! Without 'rhoa', nothing removes the error made along the curve
         if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK .and. &
             .not. associated(callbacks%rhoa)) config_%arctol = config_%arctol/100
      end if

      self%state%last_code = HOMPACK_NONE
      call self%state%alloc(n, dima_, stat=ierr)
      if (ierr /= 0) then
         status%code = HOMPACK_MEMORY_ERROR
         return
      end if

      ! Update object fields now that initialization is successful
      self%problem_type = problem_type
      self%n = n
      self%dima = dima_
      self%callbacks = callbacks ! copy is intentional
      self%config = config_
      self%initialized = .true.

      status%code = HOMPACK_SUCCESS
      status%text = "Initialization successful."

   end function df_solver_initialize

   function df_solver_solve(self, x0, a) result(result)
   !! Solve an initialized problem from the supplied initial point. It can be called only once
   !! after [[df_solver_initialize]]; use [[df_solver_restart]] to continue.

      class(df_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point for the solver. For fixed-point and zero-finding problems, this is
         !! the initial guess \(a\). For curve-tracking problems, this is the initial solution
         !! \(x_0\) at \(\lambda=0\).
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector \(a\) for curve-tracking problems. Required if the solver was
         !! initialized with `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(hompack_result) :: result

      integer :: code

      result%status%source = "df_solver.solve"
      call self%check_solve(self%state%last_code, x0, a, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Set the start conditions and call the solver
      call self%state%reset(self%problem_type, x0, a)
      self%state%tracktol = self%config%arctol
      self%state%limit = self%config%max_steps
      call fixpdf(self%state, self%callbacks, self%config, code)

      call self%state%result(code, result)

   end function df_solver_solve

   function df_solver_restart(self) result(result)
   !! Continue a solve whose previous status permits restart.

      class(df_solver), intent(inout) :: self
         !! Solver object.
      type(hompack_result) :: result

      integer :: code

      result%status%source = "df_solver.restart"
      call self%check_restart(self%state%last_code, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Call the solver. After an iteration limit, a full budget of steps is granted; after a
      ! tolerance increase, the remaining steps of the interrupted call are used.
      code = self%state%last_code
      if (code == HOMPACK_ITER_LIMIT) self%state%limit = self%config%max_steps
      call fixpdf(self%state, self%callbacks, self%config, code)

      call self%state%result(code, result)

   end function df_solver_restart

   subroutine fixpdf(state, callbacks, config, code)
   !! This subroutine finds a fixed point or zero of the N-dimensional vector function
   !! \( F(x) \), or tracks a zero curve of a general homotopy map \( \rho(a,\lambda,x) \).
   !! The homotopy maps and the assumptions on them are those of [[track_curve]].
   !!
   !! The zero curve is parameterized by arc length \(s\), and is followed by solving the
   !! ordinary differential equation \( d\rho(a,\lambda(s),x(s))/ds = 0 \) for
   !! \( y(s) = (\lambda(s), x(s)) \) with a variable-order Adams method.
   !!
   !! To limit the accumulation of integration error, the curve is restarted from the
   !! current point, with a new parameter vector \(a\), when the arc length becomes large,
   !! and when \(\lambda\) approaches 1. From then on, the tolerance `anstol` is used.
   !!
   !! This code is based on the algorithm in L. T. Watson, "A globally convergent algorithm
   !! for computing fixed points of C2 maps", Appl. Math. Comput., 5 (1979) 297-311. It is
   !! generally more robust than the `nf` solver, but may be slower by a factor of two.

      type(df_state), intent(inout), target :: state
         !! State, set to the start conditions by [[df_state_reset]]. On a restart, the
         !! state left by the previous call. `state%limit` is the number of steps allowed in
         !! this call.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      type(df_config), intent(inout) :: config
         !! Configuration parameters, with defaults already substituted. If `code` is
         !! `HOMPACK_TOL_INCREASED`, the tolerance in use is increased on output: `arctol`,
         !! and also `anstol` if the final stage had been reached.
      integer, intent(out) :: code
         !! Status code:
         !!
         !! * `HOMPACK_SUCCESS` : normal return.
         !! * `HOMPACK_TOL_INCREASED` : requested tolerances cannot be achieved; tolerances
         !!   have been increased and the routine may be called again.
         !! * `HOMPACK_ITER_LIMIT` : iteration limit reached; call again to continue.
         !! * `HOMPACK_RANK_LOSS` : Jacobian matrix lost full rank.
         !! * `HOMPACK_LOST_CURVE` : the algorithm lost the zero curve; `arctol` or `anstol`
         !!   were too lenient.
         !! * `HOMPACK_CALLBACK_ERROR` : a user callback returned a nonzero error flag.
         !! * `HOMPACK_NONFINITE` : a callback returned a non-finite value that could not be
         !!   avoided by reducing the step size.
         !! * `HOMPACK_STOPPED` : the `monitor` callback returned a nonzero flag.
         !! * `HOMPACK_INACCURATE` : the point at \(\lambda=1\) could not be located
         !!   accurately.
         !! * `HOMPACK_INTERNAL_ERROR` : a BLAS or LAPACK routine rejected an argument.

      type(tangent_field) :: field
      integer :: iter, n
      logical :: restart_curve

      n = state%n
      field%state => state
      field%callbacks = callbacks
      code = HOMPACK_NONE

      do iter = 1, state%limit

         ! Tracking algorithm lost the zero curve
         if (state%y(1) < zero) then
            code = HOMPACK_LOST_CURVE
            return
         end if

         restart_curve = .false.
         if (state%integrator%t > MAX_ARC_FACTOR*sqrt(real(n + 1, dp))) then
            ! The arc length is getting too long: restart it, with a new 'a'
            state%arc_offset = state%s
            state%integrator%t = zero
            restart_curve = .true.
         else if (state%y(1) > LAMBDA_FINAL_STAGE .and. .not. state%final_stage) then
            state%final_stage = .true.
            state%tracktol = config%anstol
            restart_curve = .true.
         end if

         ! Take a step along the curve. A second step is taken in the same iteration when
         ! the first one has to be taken back.
         do
            if (restart_curve) then
               call update_parameters(state, callbacks, code)
               if (code /= HOMPACK_NONE) return
               call state%integrator%restart(state%integrator%t)
            end if

            call take_step(state, field, config, iter, code)
            if (code /= HOMPACK_NONE) return

            if (state%y(1) < one) exit

            if (state%final_stage) then
               call find_end_point(state, config%anstol, code)
               return
            end if

            ! 'lambda' passed 1 before the final stage: back up and restart
            call back_up(state, code)
            if (code /= HOMPACK_NONE) return
            state%final_stage = .true.
            state%tracktol = config%anstol
            restart_curve = .true.
         end do

      end do

      ! Lambda has not reached 1 in 'state%limit' steps
      state%limit = 0
      code = HOMPACK_ITER_LIMIT

   end subroutine fixpdf

   subroutine take_step(state, field, config, iter, code)
   !! Take one step of the integrator along the zero curve, and report it.

      type(df_state), intent(inout), target :: state
         !! State of the solver.
      type(tangent_field), intent(inout) :: field
         !! Differential equation of the zero curve.
      type(df_config), intent(inout) :: config
         !! Configuration parameters.
      integer, intent(in) :: iter
         !! Iteration of the main loop.
      integer, intent(out) :: code
         !! `HOMPACK_NONE` if the tracking can continue, otherwise the status of the solve.

      logical :: crash, stop_requested

      associate (ws => state%workspace, integrator => state%integrator)

         ! Error relative to 1 + |y|, component by component
         ws%wt = abs(state%y) + one

         call integrator%step(field, state%y, ws%wt, state%tracktol, crash, code)
         state%s = state%arc_offset + integrator%t
         if (code /= HOMPACK_NONE) return

         ! No step was taken, because the step size or the tolerance were too small
         if (crash) then
            code = HOMPACK_TOL_INCREASED
            config%arctol = max(config%arctol, state%tracktol)
            ! Before the final stage, the requested accuracy of the answer is kept
            if (state%final_stage) config%anstol = state%tracktol
            state%limit = state%limit - iter
            return
         end if

      end associate

      call state%report_step(field%callbacks, stop_requested)
      if (stop_requested) code = HOMPACK_STOPPED

   end subroutine take_step

   subroutine update_parameters(state, callbacks, code)
   !! Compute a parameter vector `a` whose zero curve passes through the current point.

      type(df_state), intent(inout) :: state
         !! State of the solver.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(out) :: code
         !! `HOMPACK_NONE`, or an error code.

      integer :: ierr, n

      n = state%n
      code = HOMPACK_NONE
      ierr = 0

      associate (a => state%a, aold => state%workspace%aold, y => state%y, &
                 f => state%workspace%ypi)

         aold = a
         if (state%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
            if (associated(callbacks%rhoa)) then
               call callbacks%rhoa(n, size(a), a, y(1), y(2:n + 1), ierr, callbacks%data)
            end if
         else
            call callbacks%f(n, y(2:n + 1), f(1:n), ierr, callbacks%data)
            if (ierr == 0) then
               if (state%problem_type == HOMPACK_PROBLEM_ZERO_FIND) then
                  a = y(1)*f(1:n)/(one - y(1)) + y(2:n + 1)
               else
                  a = (y(2:n + 1) - y(1)*f(1:n))/(one - y(1))
               end if
            end if
         end if

         if (ierr /= 0) then
            code = HOMPACK_CALLBACK_ERROR
         else if (.not. all(ieee_is_finite(a))) then
            code = HOMPACK_NONFINITE
         else if (any(abs(a - aold) > one + abs(aold))) then
            ! If the new and old 'a' differ by too much, tracking should not continue
            code = HOMPACK_LOST_CURVE
         end if

      end associate

   end subroutine update_parameters

   pure subroutine back_up(state, code)
   !! Go back to a point of the last step with \(\lambda < 1\).

      type(df_state), intent(inout) :: state
         !! State of the solver.
      integer, intent(out) :: code
         !! `HOMPACK_NONE`, or `HOMPACK_INACCURATE` if there is no such point, which happens
         !! only if \(\lambda\) was equal to 1 to within round-off at the start of the step.

      real(dp) :: s, closer

      code = HOMPACK_NONE

      associate (ws => state%workspace, integrator => state%integrator)

         s = integrator%t - 0.5_dp*integrator%hold
         do
            call integrator%interpolate(s, state%y, ws%yi, ws%ypi)
            if (ws%yi(1) < one) exit
            ! Halve the distance to the start of the step, until no number is left between
            closer = 0.5_dp*(integrator%t - integrator%hold + s)
            if (closer >= s) then
               ! The point found is the best estimate of the one at lambda = 1
               state%y = ws%yi
               state%s = state%arc_offset + s
               code = HOMPACK_INACCURATE
               return
            end if
            s = closer
         end do

         state%y = ws%yi
         state%ypold = ws%ypi
         integrator%t = s
         state%s = state%arc_offset + s

      end associate

   end subroutine back_up

   subroutine find_end_point(state, tol, code)
   !! Find the point of the last step at which \(\lambda = 1\), by inverse interpolation.

      type(df_state), intent(inout) :: state
         !! State of the solver.
      real(dp), intent(in) :: tol
         !! Tolerance on the arc length of the point.
      integer, intent(out) :: code
         !! `HOMPACK_SUCCESS` or `HOMPACK_INACCURATE`.

      real(dp) :: sa, sb, sout, residual
      integer :: flag
      type(root_state) :: state_root

      associate (ws => state%workspace, integrator => state%integrator)

         sa = integrator%t - integrator%hold
         sb = integrator%t
         residual = zero
         flag = 1 ! forces initialization of 'root'
         do
            call root(sout, residual, sa, sb, tol, tol, flag, state_root)
            if (flag > 0) exit
            call integrator%interpolate(sout, state%y, ws%yi, ws%ypi)
            residual = ws%yi(1) - one
         end do

         code = HOMPACK_SUCCESS
         if (flag > 2) code = HOMPACK_INACCURATE

         ! lambda(sa) = 1
         call integrator%interpolate(sa, state%y, ws%yi, ws%ypi)
         state%y = ws%yi
         state%s = state%arc_offset + sa

      end associate

   end subroutine find_end_point

   subroutine tangent_field_derivative(self, t, y, yp, status)
   !! Compute the unit tangent vector to the zero curve at `y`, oriented like the previous
   !! one.

      class(tangent_field), intent(inout) :: self
         !! Differential equation.
      real(dp), intent(in) :: t
         !! Arc length (not used: the system is autonomous).
      real(dp), intent(in), contiguous :: y(:)
         !! Point `(lambda, x)`.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, or an error code.

      integer :: n

      associate (state => self%state, ws => self%state%workspace)

         n = state%n
         state%nfe = state%nfe + 1

         call homotopy_jacobian(self%callbacks, state%problem_type, n, state%a, y(1), &
                                y(2:n + 1), ws%qr, status)
         if (status /= HOMPACK_NONE) return

         call factor_jacobian(n, ws%qr, ws%pivot, ws%tau, ws%work, status)
         if (status /= HOMPACK_NONE) return

         call kernel_tangent(n, ws%qr, ws%pivot, state%ypold, ws%z, yp)
         state%ypold = yp

      end associate

   end subroutine tangent_field_derivative

   pure subroutine df_state_alloc(self, n, dima, stat)
   !! (Re)allocate all the arrays of [[df_state]] and set them to zero.

      class(df_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(11)

      ierr = 0
      call self%alloc_curve(n, dima, stat=ierr(1))
      call self%integrator%initialize(n + 1, zero, INITIAL_STEP, stat=ierr(2))

      associate (ws => self%workspace)
         if (allocated(ws%qr)) deallocate (ws%qr, ws%tau, ws%work, ws%z, ws%pivot, ws%wt, &
                                           ws%yi, ws%ypi, ws%aold)
         allocate (ws%qr(n, n + 1), source=zero, stat=ierr(3))
         allocate (ws%tau(n + 1), source=zero, stat=ierr(4))
         allocate (ws%work(3*n + 3), source=zero, stat=ierr(5))
         allocate (ws%z(n + 1), source=zero, stat=ierr(6))
         allocate (ws%pivot(n + 1), source=0, stat=ierr(7))
         allocate (ws%wt(n + 1), source=zero, stat=ierr(8))
         allocate (ws%yi(n + 1), source=zero, stat=ierr(9))
         allocate (ws%ypi(n + 1), source=zero, stat=ierr(10))
         allocate (ws%aold(dima), source=zero, stat=ierr(11))
      end associate

      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         self%n = 0
         return
      end if
      stat = 0

   end subroutine df_state_alloc

   pure subroutine df_state_reset(self, problem_type, x0, a)
   !! Set the start conditions of a new solve. The arrays must have been allocated with
   !! `alloc`.

      class(df_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: problem_type
         !! Problem type.
      real(dp), intent(in) :: x0(:)
         !! Initial point at \(\lambda=0\), of size `self%n`.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector of the homotopy, for curve-tracking problems.

      call self%reset_curve(problem_type, x0, a)
      self%arc_offset = zero
      self%final_stage = .false.
      self%integrator%h = INITIAL_STEP
      self%integrator%hold = one
      call self%integrator%restart(zero)

   end subroutine df_state_reset

end module hompack_df
