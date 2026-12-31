module hompack_predictor_corrector
!! What the solvers that follow the zero curve with a predictor-corrector algorithm have in
!! common: the tolerances and step-size bounds of the configuration, the loop that tracks
!! the curve, and the search for the point at \(\lambda=1\).
!!
!! Each method extends [[pc_state]] with its own step along the curve and its own
!! correction towards the zero curve.

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_problem, only: problem_callbacks, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS, &
                                   HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
                                   HOMPACK_LOST_CURVE, HOMPACK_NEWTON_FAILED, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_STOPPED, &
                                   HOMPACK_NONFINITE, HOMPACK_RANK_LOSS
   use hompack_numerics, only: root_finder, ROOT_RUNNING, qofs
   use hompack_solver, only: curve_state, solver_config, check_solver_config
   implicit none
   private

   public :: step_bounds, pc_config, pc_state
   public :: check_pc_config, check_step_bounds, resolve_pc_config, resolve_step_bounds
   public :: iteration_limit, track_curve

   real(dp), parameter :: LAMBDA_MIN = -one, LAMBDA_MAX = 2*one
      !! Interval of \(\lambda\) in which the map of a curve-tracking problem is evaluated by
      !! the corrector. It is only assumed to exist in \([0, 1)\), but the iterates that lead
      !! to a point close to the ends of that interval can be on the other side of them.

   type :: step_bounds
   !! Bounds on the step size along the zero curve.
      real(dp) :: hmin = zero
         !! Minimum step size.
      real(dp) :: hmax = zero
         !! Maximum step size. If nonpositive, the default value `max(1, 0.1*sqrt(n))` is used.
      real(dp) :: bmin = zero
         !! Minimum step-size reduction factor.
      real(dp) :: bmax = zero
         !! Maximum step-size expansion factor.
   contains
      procedure :: clamp => step_bounds_clamp
   end type

   type, abstract, extends(solver_config) :: pc_config
   !! Configuration common to the predictor-corrector solvers.
      real(dp) :: track_rtol = zero
         !! Relative error tolerance for the corrector iteration used while tracking the
         !! zero curve. If nonpositive, the default value `track_rtol=0.5*sqrt(answer_rtol)` is used.
      real(dp) :: track_atol = zero
         !! Absolute error tolerance for the corrector iteration used while tracking the
         !! zero curve. If nonpositive, the default value `track_atol=0.5*sqrt(answer_atol)` is used.
      real(dp) :: answer_rtol = 1e-10_dp
         !! Relative error tolerance required of the final solution at `lambda=1`.
      real(dp) :: answer_atol = 1e-10_dp
         !! Absolute error tolerance required of the final solution at `lambda=1`.
   end type

   type, abstract, extends(curve_state) :: pc_state
   !! State of a predictor-corrector solver. `status` is set by the deferred procedures to
   !! report a failure.
      real(dp) :: abserr = zero
         !! Absolute error tolerance.
      real(dp) :: relerr = zero
         !! Relative error tolerance.
      real(dp) :: h = zero
         !! Optimal step size for the next step to be attempted.
      real(dp) :: hold = one
         !! Length of the previous step, ||y - yold||.
      logical :: start = .true.
         !! Flag to indicate the first step.
      logical :: retry = .false.
         !! Whether the last step was undone, because the search for the point at
         !! \(\lambda=1\) failed after it. `h` is half its length, and nothing else kept by the
         !! method from the previous step can be relied on.
      logical :: crash = .false.
         !! Set by `take_step` if no step was taken because the error tolerances were too
         !! small.
   contains
      procedure :: reset => pc_state_reset
      procedure :: set_tolerances => pc_state_set_tolerances
      procedure :: begin_step => pc_state_begin_step
      procedure :: min_step => pc_state_min_step
      procedure :: accept_point => pc_state_accept_point
      procedure :: undo_step => pc_state_undo_step
      procedure :: is_in_domain => pc_state_is_in_domain
      procedure :: is_past_start => pc_state_is_past_start
      procedure(take_step_i), deferred :: take_step
      procedure(correct_i), deferred :: correct
      procedure :: begin_end_game => pc_state_begin_end_game
   end type

   abstract interface
      subroutine take_step_i(self, callbacks, config)
      !! Take one step along the zero curve, with the tolerances and step-size parameters
      !! of `config`, which must be the configuration of the method.
         import :: pc_state, problem_callbacks, pc_config
         class(pc_state), intent(inout) :: self
         type(problem_callbacks), intent(in) :: callbacks
         class(pc_config), intent(in) :: config
      end subroutine take_step_i

      subroutine correct_i(self, callbacks, z, dz)
      !! Compute the step `dz` that brings the point `z` closer to the zero curve.
         import :: dp, pc_state, problem_callbacks
         class(pc_state), intent(inout) :: self
         type(problem_callbacks), intent(in) :: callbacks
         real(dp), intent(in), contiguous :: z(:)
         real(dp), intent(out), contiguous :: dz(:)
      end subroutine correct_i
   end interface

contains

   pure subroutine pc_state_reset(self, problem_type, x0, a)
   !! Set the start conditions of a new solve. The arrays must have been allocated.

      class(pc_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: problem_type
         !! Problem type.
      real(dp), intent(in) :: x0(:)
         !! Initial point at \(\lambda=0\), of size `self%n`.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector of the homotopy, for curve-tracking problems.

      call self%curve_state%reset(problem_type, x0, a)
      self%abserr = zero
      self%relerr = zero
      self%h = 0.1_dp
      self%hold = one
      self%start = .true.
      self%retry = .false.
      self%crash = .false.

   end subroutine pc_state_reset

   pure subroutine pc_state_set_tolerances(self, relerr, abserr)
   !! Set the tolerances of the next step: the requested ones, unless they are below what has
   !! been found achievable.

      class(pc_state), intent(inout) :: self
         !! State object.
      real(dp), intent(in) :: relerr
         !! Requested relative error tolerance.
      real(dp), intent(in) :: abserr
         !! Requested absolute error tolerance.

      self%relerr = max(relerr, self%rtol_min)
      self%abserr = max(abserr, self%atol_min)

   end subroutine pc_state_set_tolerances

   pure subroutine pc_state_begin_step(self)
   !! Prepare a step with the step size `h` and the tolerances in `relerr` and `abserr`. A
   !! step size that is too small is raised to the smallest meaningful one. If the tolerances
   !! are too small, raise them to acceptable values, and set `crash`: the step cannot be
   !! attempted with the requested ones.

      class(pc_state), intent(inout) :: self
         !! State object.

      real(dp) :: temp

      self%status = HOMPACK_NONE
      self%crash = .true.

      ! Step size too small. This says nothing about the tolerances, so the step is attempted
      self%h = max(self%h, self%min_step())

      ! Error tolerances too small
      temp = norm2(self%y) + one
      if (0.5_dp*(self%relerr*temp + self%abserr) < 2*eps64*temp) then
         if (self%relerr /= zero) then
            self%relerr = 4*eps64*(one + 4*eps64)
            self%abserr = max(self%abserr, zero)
         else
            self%abserr = 4*eps64*temp
         end if
         return
      end if

      self%crash = .false.

   end subroutine pc_state_begin_step

   pure real(dp) function pc_state_min_step(self) result(h)
   !! Smallest step size that is meaningful at the current arc length.

      class(pc_state), intent(in) :: self
         !! State object.

      h = 4*eps64*(one + self%s)

   end function pc_state_min_step

   pure subroutine pc_state_accept_point(self, y, yp)
   !! Make `y`, with tangent `yp`, the current point of the zero curve, and update the
   !! lengths of the step and of the curve.

      class(pc_state), intent(inout) :: self
         !! State object.
      real(dp), intent(in) :: y(:)
         !! New point `(lambda, x)`.
      real(dp), intent(in) :: yp(:)
         !! Unit tangent vector at `y`.

      self%yold = self%y
      self%ypold = self%yp
      self%y = y
      self%yp = yp

      self%hold = norm2(self%y - self%yold)
      self%s = self%s + self%hold

   end subroutine pc_state_accept_point

   pure subroutine pc_state_undo_step(self, points, hold, s, start)
   !! Return to the point of the zero curve before the last step, and prepare another step
   !! with half its length.

      class(pc_state), intent(inout) :: self
         !! State object.
      real(dp), intent(in) :: points(:, :)
         !! Values of `y`, `yp`, `yold` and `ypold` before the step. `Shape: (n+1, 4)`.
      real(dp), intent(in) :: hold
         !! Value of `hold` before the step.
      real(dp), intent(in) :: s
         !! Arc length before the step.
      logical, intent(in) :: start
         !! Value of `start` before the step.

      self%h = self%hold/2
      self%y = points(:, 1)
      self%yp = points(:, 2)
      self%yold = points(:, 3)
      self%ypold = points(:, 4)
      self%hold = hold
      self%s = s
      self%start = start
      self%retry = .true.

   end subroutine pc_state_undo_step

   pure logical function pc_state_is_in_domain(self, z) result(is_in_domain)
   !! Whether the homotopy map may be evaluated at `z`, an iterate of the corrector. If not,
   !! the step size is too long. The maps of fixed-point and zero-finding problems exist for
   !! any \(\lambda\).

      class(pc_state), intent(in) :: self
         !! State object.
      real(dp), intent(in) :: z(:)
         !! Point `(lambda, x)`.

      is_in_domain = self%problem_type /= HOMPACK_PROBLEM_CURVE_TRACK .or. &
                     (z(1) >= LAMBDA_MIN .and. z(1) <= LAMBDA_MAX)

   end function pc_state_is_in_domain

   pure logical function pc_state_is_past_start(self, z, yp) result(is_past_start)
   !! Whether the zero curve can go from the current point to `z`, with tangent `yp`, as far
   !! as \(\lambda=0\) is concerned. The curve can only cross it if \(\lambda\) was decreasing.
   !! Otherwise, the step was too long, and a shorter one will not cross it.

      class(pc_state), intent(in) :: self
         !! State object.
      real(dp), intent(in) :: z(:)
         !! New point `(lambda, x)`.
      real(dp), intent(in) :: yp(:)
         !! Unit tangent vector at `z`.

      is_past_start = z(1) >= zero .or. (self%yp(1) < zero .and. yp(1) < zero)

   end function pc_state_is_past_start

   pure real(dp) function step_bounds_clamp(self, h, hold) result(clamped)
   !! Bring a proposed step size within the bounds, relative to the previous step and
   !! absolute.

      class(step_bounds), intent(in) :: self
         !! Step-size bounds.
      real(dp), intent(in) :: h
         !! Proposed step size.
      real(dp), intent(in) :: hold
         !! Length of the previous step.

      clamped = min(max(h, self%bmin*hold, self%hmin), self%bmax*hold, self%hmax)

   end function step_bounds_clamp

   subroutine pc_state_begin_end_game(self, callbacks)
   !! Prepare the corrector for the search of the point at \(\lambda=1\), which starts at
   !! `self%y`. By default, nothing needs to be done.

      class(pc_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.

   end subroutine pc_state_begin_end_game

   subroutine check_pc_config(config, status)
   !! Validate the arguments of the configuration common to the predictor-corrector
   !! solvers, before the defaults are substituted.

      class(pc_config), intent(in) :: config
         !! Configuration.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if an argument is invalid.

      call check_solver_config(config, status)
      if (status%code /= HOMPACK_NONE) return

      ! Check finiteness first: comparisons with NaN are always false
      if (.not. all(ieee_is_finite( &
                    [config%track_rtol, config%track_atol, config%answer_rtol, config%answer_atol]))) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.track_rtol`, `track_atol`, `answer_rtol` and `answer_atol` must be finite."
         return
      end if
      if (config%answer_rtol <= zero) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.answer_rtol` must be greater than zero."
         return
      end if
      if (config%answer_atol < zero) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.answer_atol` must be greater or equal than zero."
         return
      end if

   end subroutine check_pc_config

   subroutine check_step_bounds(sspar, status)
   !! Check the consistency of the step-size bounds, after the defaults are substituted.

      class(step_bounds), intent(in) :: sspar
         !! Step-size bounds.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if the bounds are invalid.

      if (sspar%hmin > sspar%hmax) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.sspar.hmin` must not exceed `config.sspar.hmax`."
         return
      end if
      if (sspar%bmin > one .or. sspar%bmax < one) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.sspar.bmin` must not exceed one, and `config.sspar.bmax` &
         &must not be less than one."
         return
      end if

   end subroutine check_step_bounds

   pure subroutine resolve_pc_config(config)
   !! Substitute the default values of the optional (nonpositive) tolerances. The arc
   !! tolerances default to `0.5*sqrt(answer_rtol)` and `0.5*sqrt(answer_atol)`.

      class(pc_config), intent(inout) :: config
         !! Configuration.

      if (config%track_rtol <= zero) config%track_rtol = sqrt(config%answer_rtol)/2
      if (config%track_atol <= zero) config%track_atol = sqrt(config%answer_atol)/2

   end subroutine resolve_pc_config

   pure subroutine resolve_step_bounds(sspar, n, bmax)
   !! Substitute the default values of the optional (nonpositive) step-size bounds.

      class(step_bounds), intent(inout) :: sspar
         !! Step-size bounds.
      integer, intent(in) :: n
         !! Problem dimension, on which the default `hmin` and `hmax` depend.
      real(dp), intent(in) :: bmax
         !! Default maximum step-size expansion factor, which depends on the method.

      if (sspar%hmin <= zero) sspar%hmin = (sqrt(real(n + 1, dp)) + 4.0_dp)*eps64
      ! The arc length of similar curves grows with sqrt(n), and so must the step size, or the
      ! number of steps would grow too. Much larger values can make the solver jump to
      ! another curve
      if (sspar%hmax <= zero) sspar%hmax = max(one, 0.1_dp*sqrt(real(n, dp)))
      if (sspar%bmin <= zero) sspar%bmin = 0.1_dp
      if (sspar%bmax <= zero) sspar%bmax = bmax

   end subroutine resolve_step_bounds

   pure integer function iteration_limit(relerr, abserr) result(limit)
   !! Number of corrector iterations needed to reach the tolerances, assuming a modest rate
   !! of convergence.

      real(dp), intent(in) :: relerr
         !! Relative error tolerance.
      real(dp), intent(in) :: abserr
         !! Absolute error tolerance.

      limit = 2*(int(abs(log10(abserr + relerr))) + 1)

   end function iteration_limit

   subroutine track_curve(state, callbacks, config, code)
   !! This subroutine finds a fixed point or zero of the N-dimensional vector function
   !! \( F(x) \), or tracks a zero curve of a general homotopy map \( \rho(a,\lambda,x) \).
   !!
   !! For the fixed-point problem, \( F(x) \) is assumed to be a \(C^2\) map of some ball
   !! into itself. The equation \( x = F(x) \) is solved by following the zero curve of
   !! the homotopy map
   !!
   !! $$ \rho_a(\lambda, x) = \lambda (x - F(x)) + (1 - \lambda) (x - a) $$
   !!
   !! starting from \( \lambda=0, x=a \). The curve is parameterized by arc length \(s\),
   !! and is followed by solving the ordinary differential equation \( d \rho/ d s = 0 \)
   !! for \( y(s) = (\lambda(s), x(s)) \) using a Hermite cubic predictor and a corrector
   !! which returns to the zero curve.
   !!
   !! For the zero-finding problem, \( F(x) \) is assumed to be a \(C^2\) map such that
   !! for some \(r > 0\),  \(x F(x) \ge 0\) whenever \( ||x|| = r \). The equation
   !! \( F(x) = 0 \) is solved by following the zero curve of the homotopy map
   !!
   !! $$ \rho_a(\lambda, x) = \lambda F(x) + (1 - \lambda) (x - a) $$
   !!
   !! emanating from \( \lambda = 0 \), \(x = a \). Parameter \(a\)  must be an interior
   !! point of the above mentioned balls.
   !!
   !! For the curve tracking problem, \( \rho(a,\lambda,x) \) is assumed to be a \(C^2\)
   !! map from \( E^m \times [0,1) \times E^n \) into \( E^n \), which for almost all
   !! parameter vectors \( a \) in some nonempty open subset of \( E^m \) satisfies
   !!
   !!  $$\operatorname{rank} \left[ \frac{\partial \rho(a,\lambda,x)}{\partial \lambda}, \frac{\partial \rho(a,\lambda,x)}{\partial x} \right] = N$$
   !!
   !! for all points \( (\lambda,x) \) such that \( \rho(a,\lambda,x)=0 \). It is further
   !! assumed that
   !!
   !! $$\operatorname{rank} \left[ \frac{\partial \rho(a,0,x_0)}{\partial x} \right] = N $$
   !!
   !! With \(a\) fixed, the zero curve of \( \rho(a,\lambda,x) \) emanating from
   !! \( \lambda=0 \), \( x=x_0 \) is tracked until \( \lambda=1 \) by solving the
   !! ordinary differential equation \( d\rho(a,\lambda(s),x(s))/ds = 0 \) for
   !! \( y(s) = (\lambda(s), x(s)) \), where \(s\) is the arc length along the zero curve.
   !! Also the homotopy map \( \rho(a,\lambda,x) \) is assumed to be constructed such that
   !! \( d\lambda(0) / ds > 0 \).
   !!
   !! For the fixed point and zero finding problems, the user must supply a subroutine
   !! `f(x,v)` which evaluates \(F(x)\) at \(x\) and returns the vector \(F(x)\) in `v`,
   !! and, optionally, a subroutine `fjac(x,jac)` which returns in `jac` the full
   !! \( N \times N \) Jacobian matrix of \(F(x)\) evaluated at \(x\). If `fjac` is not
   !! supplied, the Jacobian is approximated by forward finite differences.
   !!
   !! For the curve tracking problem, the user must supply a subroutine `rho(a,lambda,x,v)`
   !! which evaluates the homotopy map \(\rho\) at \( (a,\lambda,x) \) and returns the
   !! corresponding vector in `v`, and, optionally, a subroutine `rhojac(a,lambda,x,jac)` which
   !! returns in `jac` the full \( N \times (N+1) \) Jacobian matrix
   !! \( [\partial \rho/\partial \lambda, \partial \rho/\partial x] \) evaluated
   !! at \( (a,\lambda,x) \). If `rhojac` is not supplied, the Jacobian is approximated by
   !! forward finite differences.

      class(pc_state), intent(inout) :: state
         !! State of the solver, set to the start conditions by `pc_state%reset`. On a
         !! restart (after `HOMPACK_TOL_INCREASED` or `HOMPACK_ITER_LIMIT`), the state left
         !! by the previous call. `state%limit` is the number of steps allowed in this call.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      class(pc_config), intent(in) :: config
         !! Configuration of the solver, with defaults already substituted.
      integer, intent(out) :: code
         !! Status flag:
         !!
         !! * `HOMPACK_SUCCESS` : normal return.
         !! * `HOMPACK_TOL_INCREASED` : requested tolerances cannot be achieved; lower bounds
         !!   on them have been set in `state` and the routine may be called again.
         !! * `HOMPACK_ITER_LIMIT` : iteration limit reached; call again to continue.
         !! * `HOMPACK_RANK_LOSS` : Jacobian matrix lost full rank.
         !! * `HOMPACK_LOST_CURVE` : tracking algorithm lost the zero curve and is not
         !!   making progress; the tolerances `track_rtol`, `track_atol`, `answer_rtol` and `answer_atol` were too lenient. Retry with
         !!   smaller tolerances.
         !! * `HOMPACK_NEWTON_FAILED` : corrector iteration failed to converge; tolerances
         !!   `answer_rtol` and `answer_atol` may be too stringent.
         !! * `HOMPACK_CALLBACK_ERROR` : a user callback returned a nonzero error flag.
         !! * `HOMPACK_NONFINITE` : a callback returned a non-finite value that could not
         !!   be avoided by reducing the step size.
         !! * `HOMPACK_LINEAR_FAILED` : a linear system could not be solved, which could not
         !!   be avoided by reducing the step size. Only with a sparse Jacobian.
         !! * `HOMPACK_STOPPED` : the `monitor` callback returned a nonzero flag; the solve
         !!   was stopped at the current point, and cannot be restarted.
         !! * `HOMPACK_INTERNAL_ERROR` : a BLAS or LAPACK routine rejected an argument;
         !!   this indicates a bug in the library.

      integer :: iter
      logical :: stop_requested, start
      real(dp) :: points(state%n + 1, 4), y(state%n + 1), y_end(state%n + 1), hold, s

      ! Main loop
      do iter = 1, state%limit

         ! Tracking algorithm lost the zero curve
         if (state%y(1) < zero) then
            code = HOMPACK_LOST_CURVE
            return
         end if

         ! Save the current position, to which it may be necessary to return
         points(:, 1) = state%y
         points(:, 2) = state%yp
         points(:, 3) = state%yold
         points(:, 4) = state%ypold
         hold = state%hold
         s = state%s
         start = state%start

         ! Take a step along the curve
         call state%take_step(callbacks, config)

         ! Check if the step failed
         if (state%status /= HOMPACK_NONE) then
            code = state%status
            return
         end if

         ! No step was taken, because the error tolerances were too small
         if (state%crash) then
            ! Return code for error tolerance too small
            code = HOMPACK_TOL_INCREASED
            ! Do not request less than this from now on
            state%rtol_min = max(state%rtol_min, state%relerr)
            state%atol_min = max(state%atol_min, state%abserr)
            ! Change limit on number of iterations; this one took no step
            state%limit = state%limit - (iter - 1)
            return
         end if

         ! Use Hermite cubic interpolation and the corrector to get the answer at lambda=1
         y = state%y
         if (y(1) >= one) then

            call find_end_point(state, callbacks, max(config%answer_rtol, state%rtol_min), &
                                max(config%answer_atol, state%atol_min))

            if (state%status /= HOMPACK_NONE) then
               code = state%status
               ! The iterates of the search are not on the curve, but the previous point is
               call state%undo_step(points, hold, s, start)
               ! The search can succeed after a shorter step
               if (all(code /= [HOMPACK_NEWTON_FAILED, HOMPACK_NONFINITE, HOMPACK_RANK_LOSS])) &
                  return
               if (state%h < state%min_step()) return
               cycle
            end if

            y_end = state%y
            state%y = y

         end if

         ! Report the new point on the curve to the user, if requested. The step can no longer
         ! be undone
         call state%report_step(callbacks, stop_requested)
         ! The user asked to stop; the current point is returned as is
         if (stop_requested) then
            code = HOMPACK_STOPPED
            return
         end if

         if (y(1) >= one) then
            state%y = y_end
            ! Calculate final arc length
            state%s = state%s - state%hold + norm2(y_end - points(:, 1))
            code = HOMPACK_SUCCESS
            return
         end if

      end do

      ! Lambda has not reached 1 in 'state%limit' steps
      state%limit = 0
      code = HOMPACK_ITER_LIMIT

   end subroutine track_curve

   subroutine find_end_point(state, callbacks, relerr, abserr)
   !! This subroutine finds the point `ybar = (1, xbar)` on the zero curve of the homotopy
   !! map. It starts with two points `yold = (lambdaold, xold)` and `y = (lambda, x)` such
   !! that `lambdaold < 1 <= lambda` , and alternates between secant estimates of `ybar`
   !! and corrector steps until convergence. On failure, `state%status` is set.

      class(pc_state), intent(inout) :: state
         !! State of the solver.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      real(dp), intent(in) :: relerr
         !! Relative convergence tolerance.
         !! Iteration is considered converged when `|y(1) - 1| <= relerr + abserr` and the
         !! correction satisfies `||dw|| <= relerr*||x|| + abserr`.
      real(dp), intent(in) :: abserr
         !! Absolute convergence tolerance.
         !! Used together with `relerr` in the convergence criteria.

      real(dp) :: dels, aerr, rerr, sa
      integer :: iter
      logical :: bracket, use_opposite
      type(root_finder) :: finder
      real(dp) :: w(state%n + 1), dw(state%n + 1), yopp(state%n + 1)

      rerr = max(relerr, eps64)
      aerr = max(abserr, zero)
      state%status = HOMPACK_NONE

      dels = norm2(state%y - state%yold)

      ! Using two points and tangents on the homotopy zero curve, construct the Hermite
      ! cubic interpolant q(s). Then find the 's' corresponding to 'lambda=1'. The two
      ! points on the zero curve are always chosen to bracket 'lambda=1', with the
      ! bracketing interval always being [0, dels].
      call finder%start(zero, dels, rerr, aerr)
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(qofs(state%yold(1), state%ypold(1), state%y(1), state%yp(1), &
                                 dels, finder%t) - one)
      end do

      ! If lambda=1 were bracketed, the search cannot fail
      if (.not. finder%converged()) then
         state%status = HOMPACK_NEWTON_FAILED
         return
      end if
      sa = finder%b

      ! Calculate 'q(sa)' as the initial point of the corrector iteration
      w = qofs(state%yold, state%ypold, state%y, state%yp, dels, sa)

      call state%begin_end_game(callbacks)
      if (state%status /= HOMPACK_NONE) return

      ! 'yopp' is the most recent point which is on the opposite side of the hyperplane
      ! 'lambda=1' from 'y'. Initially, 'y' and 'yold' bracket 'lambda=1', thus
      ! 'yopp = yold'
      yopp = state%yold
      bracket = .true.

      ! Main loop
      do iter = 1, iteration_limit(rerr, aerr)

         ! Calculate the correction at the current estimate 'w'
         call state%correct(callbacks, w, dw)
         if (state%status /= HOMPACK_NONE) return

         ! Next point = current point + correction
         w = w + dw

         ! Check for convergence
         if ((abs(w(1) - one) <= rerr + aerr) .and. &
             (norm2(dw) <= rerr*norm2(w(2:)) + aerr)) then
            state%y = w
            return
         end if

         ! If 'w' is on the hyperplane 'lambda=1', correct it again without computing a new
         ! predictor
         if (abs(w(1) - one) <= rerr + aerr) cycle

         ! Update 'y' and 'yold'
         state%yold = state%y
         state%y = w

         ! Update 'yopp' such that it is the most recent point opposite of 'lambda=1' from
         ! 'y'. Set bracket=.true. iff 'y' and 'yold' bracket 'lambda=1' so that
         ! yopp = yold .
         if ((state%y(1) - one)*(state%yold(1) - one) > 0) then
            bracket = .false.
         else
            bracket = .true.
            yopp = state%yold
         end if

         ! Compute dels=||y-yopp||
         dels = norm2(state%y - yopp)

         ! The secant is not defined if 'y' and 'yold' have the same lambda. It is with
         ! 'yopp', because 'y' is not on the hyperplane 'lambda=1' here
         use_opposite = state%yold(1) == state%y(1)

         if (.not. use_opposite) then
            ! Compute dw for the linear predictor w = y + dw, where dw = sa*(yold-y).
            sa = (one - state%y(1))/(state%yold(1) - state%y(1))
            dw = sa*(state%yold - state%y)

            ! To insure stability, the linear prediction must be no farther from y than
            ! yopp is. This is guaranteed if bracket=true. If linear prediction is too far
            ! away, use bracketing points to compute linear prediction.
            if (.not. bracket) use_opposite = norm2(dw) > dels
         end if

         if (use_opposite) then
            ! Compute dw = sa*(yopp-y)
            sa = (one - state%y(1))/(yopp(1) - state%y(1))
            dw = sa*(yopp - state%y)
         end if

         ! Compute estimate w = y + dw
         w = w + dw

      end do

      ! The alternating secant estimation and correction has not converged
      state%status = HOMPACK_NEWTON_FAILED

   end subroutine find_end_point

end module hompack_predictor_corrector
