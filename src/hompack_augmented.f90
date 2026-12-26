module hompack_augmented
!! The augmented Jacobian algorithm: a predictor-corrector algorithm whose corrector solves
!! the homotopy map augmented with one linear equation, which keeps the iterates on a
!! hyperplane normal to the tangent at the previous point. How the augmented system is solved
!! is left to the methods, which extend [[augmented_state]]. The problem formulations and the
!! parts shared with other predictor-corrector algorithms are in
!! [[hompack_predictor_corrector]].

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_NEWTON_FAILED, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_INTERNAL_ERROR, &
                                   HOMPACK_NONFINITE, HOMPACK_LINEAR_FAILED, &
                                   HOMPACK_RANK_LOSS
   use hompack_numerics, only: qofs
   use hompack_predictor_corrector, only: step_bounds, pc_config, pc_state, &
                                          check_pc_config, check_step_bounds, &
                                          resolve_pc_config, resolve_step_bounds
   implicit none
   private

   public :: qf_config, resolve_qf_config, augmented_state

   type, extends(pc_config) :: qf_config
   !! Container to hold the configuration of the augmented Jacobian solvers.
      type(step_bounds) :: sspar = step_bounds()
         !! Step-size control parameters. Nonpositive components are replaced by defaults.
   end type

   real(dp), parameter :: MIN_COS_TURN = 0.5_dp
      !! Cosine of the largest angle by which the tangent may turn in a step.
   real(dp), parameter :: MAX_DISTANCE = 10.0_dp
      !! Largest distance from a new point to the zero curve, relative to the tolerance.

   type, abstract, extends(pc_state) :: augmented_state
   !! State of an augmented Jacobian method.
      real(dp) :: wk = zero
         !! Curvature estimate of the last step.
      real(dp) :: wk_old = zero
         !! Curvature estimate of the step before it.
   contains
      procedure :: take_step => augmented_state_take_step
      procedure(tangent_i), deferred :: tangent
      procedure(correct_prediction_i), deferred :: correct_prediction
      procedure :: distance_to_curve => augmented_state_distance_to_curve
   end type

   abstract interface
      subroutine tangent_i(self, callbacks, z, ypold, yp)
      !! Compute the unit tangent vector to the zero curve at `z`, from a new Jacobian. The
      !! outcome is left in `status`.
         import :: dp, augmented_state, problem_callbacks
         class(augmented_state), intent(inout) :: self
         type(problem_callbacks), intent(in) :: callbacks
            !! User-supplied callbacks.
         real(dp), intent(in), contiguous :: z(:)
            !! Point `(lambda, x)`. `Shape: (n+1)`.
         real(dp), intent(in), contiguous :: ypold(:)
            !! Tangent vector that orients the new one. `Shape: (n+1)`.
         real(dp), intent(out), contiguous :: yp(:)
            !! Unit tangent vector. `Shape: (n+1)`.
      end subroutine tangent_i

      subroutine correct_prediction_i(self, callbacks, rebuild, z, converged)
      !! Return the predicted point `z` to the zero curve, in the hyperplane normal to `yp`.
      !! `status` is set if an evaluation fails; otherwise, `converged` tells whether the
      !! tolerances were reached.
         import :: dp, augmented_state, problem_callbacks
         class(augmented_state), intent(inout) :: self
         type(problem_callbacks), intent(in) :: callbacks
            !! User-supplied callbacks.
         logical, intent(in) :: rebuild
            !! Whether a previous attempt of the same step failed, so that nothing kept from
            !! the previous step should be relied on.
         real(dp), intent(inout), contiguous :: z(:)
            !! Predicted point on input, corrected point on output. `Shape: (n+1)`.
         logical, intent(out) :: converged
            !! Whether the iteration converged.
      end subroutine correct_prediction_i
   end interface

contains

   subroutine resolve_qf_config(config, n, status)
   !! Validate a configuration, substitute the default values of the optional (nonpositive)
   !! parameters, and check the consistency of the result.

      class(qf_config), intent(inout) :: config
         !! Configuration.
      integer, intent(in) :: n
         !! Problem dimension, on which the default `hmin` depends.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if a value is invalid.

      call check_pc_config(config, status)
      if (status%code /= HOMPACK_NONE) return

      associate (sspar => config%sspar)

         ! Check finiteness first: comparisons with NaN are always false
         if (.not. all(ieee_is_finite([sspar%hmin, sspar%hmax, sspar%bmin, sspar%bmax]))) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "`config.sspar` must be finite."
            return
         end if

         call resolve_pc_config(config)
         call resolve_step_bounds(sspar, n, bmax=7.0_dp)
         call check_step_bounds(sspar, status)

      end associate

   end subroutine resolve_qf_config

   subroutine augmented_state_take_step(self, callbacks, config)
   !! Take one step along the zero curve with `step_augmented`.

      class(augmented_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      class(pc_config), intent(in) :: config
         !! Configuration, from which the tolerances of the step are taken.

      select type (config)
      class is (qf_config)
         call self%set_tolerances(config%track_rtol, config%track_atol)
         call step_augmented(self, callbacks, config%sspar)
      class default
         self%status = HOMPACK_INTERNAL_ERROR
      end select

   end subroutine augmented_state_take_step

   subroutine augmented_state_distance_to_curve(self, distance)
   !! Estimate the distance to the zero curve of the point where `tangent` was last called.
   !! `status` is set if it fails. By default, the corrector is trusted, and it is zero.

      class(augmented_state), intent(inout) :: self
         !! State object.
      real(dp), intent(out) :: distance
         !! Estimated distance.

      distance = zero

   end subroutine augmented_state_distance_to_curve

   subroutine check_new_point(state, callbacks, z, yp, accepted)
   !! Compute the tangent `yp` at `z`, to which the corrector has converged, and check that
   !! `z` is on the zero curve and close enough to the current point. If not, or if
   !! `state%status` is set, a smaller step should be tried.

      class(augmented_state), intent(inout) :: state
         !! State variables of the solver.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      real(dp), intent(in), contiguous :: z(:)
         !! New point `(lambda, x)`.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector at `z`, if it was computed.
      logical, intent(out) :: accepted
         !! Whether the step can be accepted.

      real(dp) :: distance

      ! If the tangent does not turn more than allowed along the step, neither does the line
      ! between the two points. This also bounds how far the corrector may move
      accepted = state%is_in_domain(z) .and. &
                 dot_product(z - state%y, state%yp) >= MIN_COS_TURN*norm2(z - state%y)
      if (.not. accepted) return

      call state%tangent(callbacks, z, state%yp, yp)
      accepted = state%status == HOMPACK_NONE
      if (.not. accepted) return

      accepted = dot_product(yp, state%yp) >= MIN_COS_TURN .and. state%is_past_start(z, yp)
      if (.not. accepted) return

      call state%distance_to_curve(distance)
      accepted = state%status == HOMPACK_NONE .and. &
                 distance <= MAX_DISTANCE*(state%relerr*norm2(z) + state%abserr)

   end subroutine check_new_point

   subroutine step_augmented(state, callbacks, sspar)
   !! This subroutine takes one step along the zero curve of the homotopy map using a
   !! predictor-corrector algorithm. The predictor uses a Hermite cubic interpolant, and the
   !! corrector is the one of the method. If it fails, or if the new point is not acceptable
   !! (see `check_new_point`), the step size is reduced.
   !! `step_augmented` also estimates a step size `h` for the next step along the zero curve.

      class(augmented_state), intent(inout) :: state
         !! State variables of the solver.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      type(step_bounds), intent(in) :: sspar
         !! Step-size control parameters.

      real(dp) :: alpha, gamma, hfail, hnew, hprev, idlerr
      real(dp) :: z(state%n + 1), yp(state%n + 1)
      logical :: failed, accepted

      call state%begin_step()
      if (state%crash) return

      ! On the first step, compute the tangent at the initial point. 'reset' sets 'yp'
      ! and 'ypold' to the direction of increasing lambda, which orients it
      if (state%start) then
         call state%tangent(callbacks, state%y, state%ypold, yp)
         if (state%status /= HOMPACK_NONE) return
         state%yp = yp
         state%h = min(max(state%h, sspar%hmin), sspar%hmax)
      end if

      ! If the last step was undone, it counts as a failure of this one
      failed = state%retry
      if (failed) then
         hfail = 2*state%h
         state%wk = state%wk_old
         state%retry = .false.
      end if

      do
         ! Predict with a linear extrapolation on the first step, and with the Hermite
         ! cubic interpolant afterwards
         if (state%start) then
            z = state%y + state%h*state%yp
         else
            z = qofs(state%yold, state%ypold, state%y, state%yp, state%hold, &
                     state%hold + state%h)
         end if

         call state%correct_prediction(callbacks, failed, z, accepted)

         if (accepted) call check_new_point(state, callbacks, z, yp, accepted)
         if (accepted) exit

         ! Failures to converge, non-finite values and linear systems that could not be solved
         ! are cured by reducing 'h'. So is a singular system if the curve has turned by 90
         ! degrees; a true loss of rank is reported when 'h' cannot be reduced further
         if (all(state%status /= [HOMPACK_NONE, HOMPACK_NONFINITE, HOMPACK_LINEAR_FAILED, &
                                  HOMPACK_RANK_LOSS])) return
         if (state%h <= state%min_step()) then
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

      hprev = state%hold
      call state%accept_point(z, yp)

      ! Optimal step size, from the ideal error of the predictor and an estimate of the
      ! curvature of the zero curve
      idlerr = sqrt(sqrt(state%abserr + state%relerr*norm2(state%y)))
      idlerr = min(0.5_dp*state%hold, idlerr)

      state%wk_old = state%wk
      state%wk = 2*abs(sin(alpha/2))/state%hold
      if (state%start) then
         gamma = state%wk
      else
         gamma = state%wk + state%hold/(state%hold + hprev)*(state%wk - state%wk_old)
      end if
      gamma = max(gamma, 0.01_dp)

      hnew = sqrt(2*idlerr/gamma)
      state%h = sspar%clamp(hnew, state%hold)

      ! Don't choose a step size larger than one that failed
      if (failed) state%h = min(state%h, hfail)

      state%start = .false.

   end subroutine step_augmented

end module hompack_augmented
