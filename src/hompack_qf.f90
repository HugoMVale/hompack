module hompack_qf
!! The augmented Jacobian matrix solver: a predictor-corrector algorithm whose corrector is a
!! quasi-Newton iteration on the homotopy map augmented with one linear equation, which keeps
!! the iterates on a hyperplane normal to the predictor. The QR factorization of the
!! augmented Jacobian is updated with Broyden's formula (see
!! [[hompack_qr_factorization]]), so that the Jacobian is usually evaluated only once per
!! step, which pays off if it is expensive.
!! The problem formulations and the parts shared with other predictor-corrector solvers are
!! in [[hompack_predictor_corrector]].

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_core, only: xf_callbacks, hompack_status, HOMPACK_STATUS_TABLE, &
                           homotopy_map, homotopy_jacobian, qofs
   use hompack_core, only: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_core, only: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, &
                           HOMPACK_ITER_LIMIT, HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, &
                           HOMPACK_NEWTON_FAILED, HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, &
                           HOMPACK_CALLBACK_ERROR, HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, &
                           HOMPACK_NONFINITE, HOMPACK_INACCURATE
   use hompack_solver, only: hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: step_bounds, pc_config, pc_state, &
                                          check_pc_config, check_step_bounds, &
                                          resolve_pc_config, resolve_step_bounds, &
                                          iteration_limit, track_curve
   use hompack_qr_factorization, only: qr_factorization
   implicit none
   private

   public :: qf_state, step_bounds, qf_config, qf_solver

   ! Shared entities, re-exported so that users of this solver need no other module
   public :: xf_callbacks, hompack_status, hompack_result, HOMPACK_STATUS_TABLE
   public :: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
             HOMPACK_PROBLEM_CURVE_TRACK
   public :: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
             HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, HOMPACK_NEWTON_FAILED, &
             HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, &
             HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, HOMPACK_NONFINITE, HOMPACK_INACCURATE

   type, extends(pc_config) :: qf_config
   !! Container to hold the configuration for a call to [[qf_solver]].
      type(step_bounds) :: sspar = step_bounds()
         !! Step-size control parameters. Nonpositive components are replaced by defaults.
   end type

   type, extends(pc_state) :: qf_state
   !! State variables for [[qf_solver]].
      type(step_bounds) :: sspar
         !! Step-size control parameters in effect.
      real(dp) :: wk = zero
         !! Curvature estimate of the last step.
      type(qr_factorization) :: qr
         !! Factorization of the approximate augmented Jacobian. Its first `n` rows
         !! approximate the Jacobian of the homotopy map, and its last row is a tangent
         !! vector.
      real(dp), allocatable :: jac(:, :)
         !! Workspace for the Jacobian of the homotopy map. `Shape: (n, n+1)`.
      real(dp), allocatable :: augmented(:, :)
         !! Workspace for the augmented Jacobian. `Shape: (n+1, n+1)`.
      real(dp), allocatable :: rho(:)
         !! Homotopy map at the last accepted point `y`. `Shape: (n)`.
      real(dp), allocatable :: z_prev(:)
         !! Point of the last evaluation of the augmented map by the quasi-Newton
         !! iteration. `Shape: (n+1)`.
      real(dp), allocatable :: f_prev(:)
         !! Augmented map at `z_prev`. `Shape: (n+1)`.
   contains
      procedure :: alloc => qf_state_alloc
      procedure :: take_step => qf_state_take_step
      procedure :: correct => qf_state_correct
      procedure :: begin_end_game => qf_state_begin_end_game
   end type

   type, extends(hompack_solver_base) :: qf_solver
   !! Container to hold the state variables and user-supplied callbacks of the solver.
      type(qf_state) :: state
      type(qf_config) :: config
   contains
      procedure :: initialize => qf_solver_initialize
      procedure :: solve => qf_solver_solve
      procedure :: restart => qf_solver_restart
   end type

contains

   type(hompack_status) function qf_solver_initialize( &
      self, problem_type, callbacks, n, dima, config) result(status)
   !! This function initializes a [[qf_solver]] object for a specified problem type,
   !! user-supplied callbacks, and configuration parameters.
   !! It validates the inputs, allocates necessary state variables (deallocation included),
   !! and binds the callbacks to the solver object.

      class(qf_solver), intent(inout) :: self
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
         !! * For `HOMPACK_PROBLEM_CURVE_TRACK`, callback `rho` must be provided. Callback
         !!   `rhojac` is optional.
         !!
         !! If the Jacobian callback is not provided, the Jacobian is approximated by forward
         !! finite differences, which costs `n` (or `n+1`) additional evaluations of `f` (or
         !! `rho`) per Jacobian and limits its relative accuracy to about `sqrt(epsilon)`.
         !! In this case, rank loss of the Jacobian may not be detected, and may instead be
         !! reported as a lost curve or a Newton failure.
      integer, intent(in) :: n
         !! Problem dimension, i.e., the dimension of the independent variable \(x\).
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector \(a\). Required if `problem_type` is
         !! `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(qf_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.

      integer :: dima_, ierr
      type(qf_config) :: config_

      status%source = "qf_solver.initialize"
      self%initialized = .false.

      call self%check_problem(problem_type, callbacks, n, dima, dima_, status)
      if (status%code /= HOMPACK_NONE) return

      if (present(config)) config_ = config

      ! Validate configuration parameters
      call check_pc_config(config_, status)
      if (status%code /= HOMPACK_NONE) return

      ! Check finiteness first: comparisons with NaN are always false
      if (.not. all(ieee_is_finite( &
                    [config_%sspar%hmin, config_%sspar%hmax, config_%sspar%bmin, &
                     config_%sspar%bmax]))) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.sspar` must be finite."
         return
      end if

      ! Substitute the defaults of the optional parameters, so that the configuration stored
      ! in the solver is the one in effect, and check the consistency of the result
      call resolve_pc_config(config_)
      call resolve_step_bounds(config_%sspar, n, bmax=7.0_dp)
      call check_step_bounds(config_%sspar, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. The scalar
      ! fields are reset at the start of each solve.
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

      ! Finalize
      status%code = HOMPACK_SUCCESS
      status%text = "Initialization successful."

   end function qf_solver_initialize

   function qf_solver_solve(self, x0, a) result(result)
   !! Solve an initialized problem from the supplied initial point. It can be called only once
   !! after [[qf_solver_initialize]]; use [[qf_solver_restart]] to continue.

      class(qf_solver), intent(inout) :: self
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

      result%status%source = "qf_solver.solve"
      call self%check_solve(self%state%last_code, x0, a, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Set the start conditions and call the solver
      call self%state%reset_pc(self%problem_type, x0, a)
      self%state%limit = self%config%max_steps
      call run(self, code)

      call self%state%result(code, result)

   end function qf_solver_solve

   function qf_solver_restart(self) result(result)
   !! Continue a solve whose previous status permits restart.

      class(qf_solver), intent(inout) :: self
         !! Solver object.
      type(hompack_result) :: result

      integer :: code

      result%status%source = "qf_solver.restart"
      call self%check_restart(self%state%last_code, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Call the solver. After an iteration limit, a full budget of steps is granted; after a
      ! tolerance increase, the remaining steps of the interrupted call are used.
      code = self%state%last_code
      if (code == HOMPACK_ITER_LIMIT) self%state%limit = self%config%max_steps
      call run(self, code)

      call self%state%result(code, result)

   end function qf_solver_restart

   subroutine run(self, code)
   !! Track the zero curve from the current state of the solver.

      class(qf_solver), intent(inout) :: self
         !! Solver object.
      integer, intent(out) :: code
         !! Status code, see [[track_curve]].

      self%state%sspar = self%config%sspar
      call track_curve(self%state, self%callbacks, self%config, code)

   end subroutine run

   subroutine qf_state_take_step(self, callbacks, config)
   !! Take one step along the zero curve with [[stepqf]].

      class(qf_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      class(pc_config), intent(in) :: config
         !! Configuration, from which the tolerances of the step are taken.

      self%relerr = config%arcre
      self%abserr = config%arcae
      call stepqf(self, callbacks, self%sspar)

   end subroutine qf_state_take_step

   subroutine qf_state_begin_end_game(self, callbacks)
   !! Start the quasi-Newton iteration of the search for the point at \(\lambda=1\) from
   !! the last point found on the zero curve.

      class(qf_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.

      call anchor_at_current_point(self)

   end subroutine qf_state_begin_end_game

   pure subroutine anchor_at_current_point(state)
   !! Make `y`, where the homotopy map is known, the previous point of the quasi-Newton
   !! iteration.

      class(qf_state), intent(inout) :: state
         !! State object.

      state%z_prev = state%y
      state%f_prev(1:state%n) = state%rho
      state%f_prev(state%n + 1) = dot_product(state%yp, state%y)

   end subroutine anchor_at_current_point

   subroutine augmented_map(state, callbacks, z, f)
   !! Evaluate the homotopy map augmented with the linear equation `dot_product(yp, z)`.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(out) :: f(state%n + 1)
         !! Value of the augmented map.

      associate (n => state%n)
         call homotopy_map(callbacks, state%problem_type, n, state%a, z(1), z(2:n + 1), &
                           f(1:n), state%status)
         f(n + 1) = dot_product(state%yp, z)
      end associate

   end subroutine augmented_map

   subroutine quasi_newton_step(state, f, dz)
   !! Compute the step that cancels the homotopy map, according to the current approximation
   !! of the augmented Jacobian, without moving out of the hyperplane of the linear
   !! equation.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      real(dp), intent(in) :: f(state%n + 1)
         !! Augmented map at the current point.
      real(dp), intent(out) :: dz(state%n + 1)
         !! Step.

      real(dp) :: rhs(state%n + 1)

      rhs(1:state%n) = -f(1:state%n)
      rhs(state%n + 1) = zero
      call state%qr%solve(rhs, dz, state%status)

   end subroutine quasi_newton_step

   subroutine qf_state_correct(self, callbacks, z, dz)
   !! Compute the quasi-Newton step at `z`: update the augmented Jacobian with the change of
   !! the map since the previous point, and solve for the step.

      class(qf_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Current estimate. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Quasi-Newton step. `Shape: (n+1)`.

      real(dp) :: f(self%n + 1)

      call augmented_map(self, callbacks, z, f)
      if (self%status /= HOMPACK_NONE) return

      call self%qr%broyden(z - self%z_prev, self%f_prev, f)
      self%z_prev = z
      self%f_prev = f

      call quasi_newton_step(self, f, dz)

   end subroutine qf_state_correct

   subroutine factorize_augmented(state, callbacks, z, last_row, rho)
   !! Evaluate the Jacobian of the homotopy map at `z`, append `last_row` to it, and
   !! factorize the result.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(in) :: last_row(state%n + 1)
         !! Last row of the augmented Jacobian.
      real(dp), intent(out) :: rho(state%n)
         !! Homotopy map at `z`.

      associate (n => state%n)

         state%nfe = state%nfe + 1
         call homotopy_jacobian(callbacks, state%problem_type, n, state%a, z(1), &
                                z(2:n + 1), state%jac, state%status, rho=rho)
         if (state%status /= HOMPACK_NONE) return

         state%augmented(1:n, :) = state%jac
         state%augmented(n + 1, :) = last_row
         call state%qr%factorize(state%augmented, state%status)

      end associate

   end subroutine factorize_augmented

   subroutine tangent(state, callbacks, z, ypold, yp, rho)
   !! Compute the unit tangent vector to the zero curve at `z`, from a new Jacobian. The
   !! factorization is left with that vector as its last row.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(in) :: ypold(state%n + 1)
         !! Tangent vector at the previous point, which orients the new one.
      real(dp), intent(out) :: yp(state%n + 1)
         !! Unit tangent vector.
      real(dp), intent(out) :: rho(state%n)
         !! Homotopy map at `z`.

      real(dp) :: e(state%n + 1)

      call factorize_augmented(state, callbacks, z, ypold, rho)
      if (state%status /= HOMPACK_NONE) return

      ! The solution of [d rho; ypold] yp = e is in the kernel of d rho, and makes an acute
      ! angle with ypold
      e = zero
      e(state%n + 1) = one
      call state%qr%solve(e, yp, state%status)
      if (state%status /= HOMPACK_NONE) return
      yp = yp/norm2(yp)

      ! Replace the last row, ypold, by yp
      call state%qr%update(e, yp - ypold)

   end subroutine tangent

   subroutine stepqf(state, callbacks, sspar)
   !! This subroutine takes one step along the zero curve of the homotopy map using a
   !! predictor-corrector algorithm. The predictor uses a Hermite cubic interpolant, and the
   !! corrector is a quasi-Newton iteration on the augmented map, see [[hompack_qf]]. If the
   !! iteration fails, the Jacobian is evaluated anew at the predicted point, and the step
   !! size is reduced. [[stepqf]] also estimates a step size `h` for the next step along the
   !! zero curve.

      type(qf_state), intent(inout) :: state
         !! State variables of the solver.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      type(step_bounds), intent(in) :: sspar
         !! Step-size control parameters.

      real(dp), parameter :: twou = 2*eps64, fouru = 4*eps64
      real(dp) :: alpha, gamma, hfail, hnew, hprev, idlerr, temp, wkold
      real(dp) :: z(state%n + 1), yp(state%n + 1), rho(state%n)
      integer :: j
      logical :: failed, accepted

      state%status = HOMPACK_NONE
      state%crash = .true.

      ! The arclength 's' must be nonnegative
      if (state%s < zero) return

      ! If step size is too small, determine an acceptable one
      if (state%h < fouru*(one + state%s)) then
         state%h = fouru*(one + state%s)
         return
      end if

      ! If error tolerances are too small, increase them to acceptable values
      temp = norm2(state%y) + one
      if (0.5_dp*(state%relerr*temp + state%abserr) < twou*temp) then
         if (state%relerr /= zero) then
            state%relerr = fouru*(one + fouru)
            state%abserr = max(state%abserr, zero)
         else
            state%abserr = fouru*temp
         end if
         return
      end if

      state%crash = .false.

      ! On the first step, compute the tangent at the initial point. 'reset_pc' sets 'yp'
      ! and 'ypold' to the direction of increasing lambda, which orients it
      if (state%start) then
         call tangent(state, callbacks, state%y, state%ypold, state%yp, state%rho)
         if (state%status /= HOMPACK_NONE) return
      end if

      failed = .false.

      do
         ! Predict with a linear extrapolation on the first step, and with the Hermite
         ! cubic interpolant afterwards
         if (state%start) then
            z = state%y + state%h*state%yp
         else
            do j = 1, state%n + 1
               z(j) = qofs(state%yold(j), state%ypold(j), state%y(j), state%yp(j), &
                           state%hold, state%hold + state%h)
            end do
         end if

         call correct_prediction(state, callbacks, failed, z, accepted)

         ! Check that the tangent at the new point has not turned too much
         if (accepted) then
            call tangent(state, callbacks, z, state%yp, yp, rho)
            accepted = state%status == HOMPACK_NONE
            if (accepted) accepted = dot_product(yp, state%yp) >= 0.5_dp
         end if

         if (accepted) exit

         ! Failures to converge and non-finite values are cured by reducing 'h'
         if (state%status /= HOMPACK_NONE .and. state%status /= HOMPACK_NONFINITE) return
         if (state%h <= fouru*(one + state%s)) then
            if (state%status == HOMPACK_NONE) state%status = HOMPACK_NEWTON_FAILED
            return
         end if
         state%status = HOMPACK_NONE
         failed = .true.
         hfail = state%h
         state%h = state%h/2

      end do

      ! Accept the step
      alpha = acos(min(dot_product(yp, state%yp), one))

      state%yold = state%y
      state%y = z
      state%ypold = state%yp
      state%yp = yp
      state%rho = rho

      hprev = state%hold
      state%hold = norm2(state%y - state%yold)
      state%s = state%s + state%hold

      ! Optimal step size, from the ideal error of the predictor and an estimate of the
      ! curvature of the zero curve
      idlerr = sqrt(sqrt(state%abserr + state%relerr*norm2(state%y)))
      idlerr = min(0.5_dp*state%hold, idlerr)

      wkold = state%wk
      state%wk = 2*abs(sin(alpha/2))/state%hold
      if (state%start) then
         gamma = state%wk
      else
         gamma = state%wk + state%hold/(state%hold + hprev)*(state%wk - wkold)
      end if
      gamma = max(gamma, 0.01_dp)

      hnew = sqrt(2*idlerr/gamma)
      state%h = min(max(sspar%hmin, sspar%bmin*state%hold, hnew), &
                    sspar%bmax*state%hold, &
                    sspar%hmax)

      ! Don't choose a step size larger than one that failed
      if (failed) state%h = min(state%h, hfail)

      state%start = .false.

   end subroutine stepqf

   subroutine correct_prediction(state, callbacks, rebuild, z, converged)
   !! Return the predicted point `z` to the zero curve with the quasi-Newton iteration.
   !! `state%status` is set if an evaluation fails; otherwise, `converged` tells whether
   !! the tolerances were reached.

      class(qf_state), intent(inout) :: state
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(in) :: rebuild
         !! Whether to start from a new Jacobian at the predicted point, as is done after a
         !! failure, instead of the current approximation.
      real(dp), intent(inout), contiguous :: z(:)
         !! Predicted point on input, corrected point on output.
      logical, intent(out) :: converged
         !! Whether the iteration converged.

      real(dp) :: dz(state%n + 1), rho(state%n)
      integer :: iter

      converged = .false.

      if (rebuild) then
         ! Newton step from the predicted point
         call factorize_augmented(state, callbacks, z, state%yp, rho)
         if (state%status /= HOMPACK_NONE) return

         state%z_prev = z
         state%f_prev(1:state%n) = rho
         state%f_prev(state%n + 1) = dot_product(state%yp, z)

         call quasi_newton_step(state, state%f_prev, dz)
         if (state%status == HOMPACK_NONE) z = z + dz
      else
         call anchor_at_current_point(state)
      end if

      if (state%status == HOMPACK_NONE) then
         do iter = 1, iteration_limit(state%relerr, state%abserr)

            call state%correct(callbacks, z, dz)
            if (state%status /= HOMPACK_NONE) exit

            z = z + dz
            if (norm2(dz) <= state%relerr*norm2(z) + state%abserr) then
               converged = .true.
               return
            end if

         end do
      end if

      ! A step that is not finite, because the approximate Jacobian became singular, is
      ! only a failure to converge
      if (state%status == HOMPACK_RANK_LOSS) state%status = HOMPACK_NONE

   end subroutine correct_prediction

   pure subroutine qf_state_alloc(self, n, dima, stat)
   !! Initializes [[qf_state]], i.e., (re)allocates all allocatable arrays and sets them to
   !! zero.

      class(qf_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(7)

      if (allocated(self%jac)) deallocate (self%jac)
      if (allocated(self%augmented)) deallocate (self%augmented)
      if (allocated(self%rho)) deallocate (self%rho)
      if (allocated(self%z_prev)) deallocate (self%z_prev)
      if (allocated(self%f_prev)) deallocate (self%f_prev)

      call self%alloc_curve(n, dima, stat=ierr(1))
      call self%qr%alloc(n + 1, stat=ierr(2))
      allocate (self%jac(n, n + 1), source=zero, stat=ierr(3))
      allocate (self%augmented(n + 1, n + 1), source=zero, stat=ierr(4))
      allocate (self%rho(n), source=zero, stat=ierr(5))
      allocate (self%z_prev(n + 1), source=zero, stat=ierr(6))
      allocate (self%f_prev(n + 1), source=zero, stat=ierr(7))

      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         self%n = 0
         return
      end if
      stat = 0

   end subroutine qf_state_alloc

end module hompack_qf
