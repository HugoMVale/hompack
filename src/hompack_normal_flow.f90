module hompack_normal_flow
!! The normal-flow algorithm: a predictor-corrector algorithm whose corrector returns to the
!! zero curve along the flow normal to the Davidenko flow (which consists of the integral
!! curves of \( d \rho/ d s \)). It does not depend on how the Jacobian is stored, see
!! [[hompack_linearization]]. The problem formulations and the parts shared with other
!! predictor-corrector algorithms are in [[hompack_predictor_corrector]].

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_NEWTON_FAILED, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_INTERNAL_ERROR, &
                                   HOMPACK_NONFINITE, HOMPACK_LINEAR_FAILED
   use hompack_linearization, only: homotopy_linearization, iteration_budget, &
                                    extended_budget
   use hompack_numerics, only: qofs
   use hompack_predictor_corrector, only: step_bounds, pc_config, pc_state, &
                                          check_pc_config, check_step_bounds, &
                                          resolve_pc_config, resolve_step_bounds
   implicit none
   private

   public :: nf_step_bounds, nf_config, resolve_nf_config, normal_flow_state

   integer, parameter :: MAX_NEWTON = 4
      !! Newton iterations allowed in a step before the step size is reduced.

   type :: normal_flow_workspace
   !! Workspace of the normal-flow algorithm. The arrays have shape `(n+1)`, except `rho`.
      real(dp), allocatable :: tz(:)
         !! Newton step.
      real(dp), allocatable :: w(:)
         !! Current iterate of the corrector.
      real(dp), allocatable :: wp(:)
         !! Tangent vector at the last point where it was computed.
      real(dp), allocatable :: z0(:)
         !! Predicted point, used for estimating the optimal next step size.
      real(dp), allocatable :: z1(:)
         !! First iterate, used for estimating the optimal next step size.
      real(dp), allocatable :: rho(:)
         !! Homotopy map at the last point where it was evaluated. `Shape: (n)`.
   contains
      procedure :: alloc => normal_flow_workspace_alloc
   end type

   type, extends(step_bounds) :: nf_step_bounds
   !! Step-size control parameters of the normal-flow solvers.
      real(dp) :: lideal = zero
         !! Ideal contraction factor of the Newton iteration.
      real(dp) :: rideal = zero
         !! Ideal residual reduction factor.
      real(dp) :: dideal = zero
         !! Ideal distance factor.
      real(dp) :: p = zero
         !! Assumed operating order of the step-size estimate.
   end type

   type, extends(pc_config) :: nf_config
   !! Container to hold the configuration of the normal-flow solvers.
      real(dp) :: cursw = 10.0_dp
         !! Curvature switch. If the curvature of any component of `y` exceeds this value, the
         !! tolerances for the normal-flow iteration are switched from `track_rtol` and `track_atol` to
         !! the finer tolerances `answer_rtol` and `answer_atol`, respectively.
      type(nf_step_bounds) :: sspar = nf_step_bounds()
         !! Step-size control parameters. Nonpositive components are replaced by defaults.
   end type

   type, extends(pc_state) :: normal_flow_state
   !! State of the normal-flow algorithm.
      class(homotopy_linearization), allocatable :: linearization
         !! Linear algebra of the method, created by the initialization of the solver.
      type(normal_flow_workspace) :: workspace
         !! Workspace.
   contains
      procedure :: alloc => normal_flow_state_alloc
      procedure :: take_step => normal_flow_state_take_step
      procedure :: correct => normal_flow_state_correct
   end type

contains

   subroutine resolve_nf_config(config, n, status)
   !! Validate a configuration, substitute the default values of the optional (nonpositive)
   !! parameters, and check the consistency of the result.

      class(nf_config), intent(inout) :: config
         !! Configuration.
      integer, intent(in) :: n
         !! Problem dimension, on which the default `hmin` depends.
      type(hompack_status), intent(inout) :: status
         !! Set to `HOMPACK_INPUT_ERROR`, with a description, if a value is invalid.

      call check_pc_config(config, status)
      if (status%code /= HOMPACK_NONE) return

      associate (sspar => config%sspar)

         ! Check finiteness first: comparisons with NaN are always false
         if (.not. all(ieee_is_finite( &
                       [config%cursw, sspar%lideal, sspar%rideal, sspar%dideal, sspar%hmin, &
                        sspar%hmax, sspar%bmin, sspar%bmax, sspar%p]))) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "`config.cursw` and `sspar` must be finite."
            return
         end if
         if (config%cursw < zero) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "`config.cursw` must be greater or equal than zero."
            return
         end if

         call resolve_pc_config(config)

         ! Set optimal step size estimation parameters
         ! 'z[k]' denote the Newton iterates along the flow normal to the Davidenko flow
         ! and 'y' their limit
         call resolve_step_bounds(sspar, n, bmax=3.0_dp)

         ! Ideal contraction factor: ||z[2] - z[1]|| / ||z[1] - z[0]||
         if (sspar%lideal <= zero) sspar%lideal = 0.5_dp
         ! Ideal residual factor: ||rho(A, z[1])|| / ||rho(a, z[0])||
         if (sspar%rideal <= zero) sspar%rideal = 0.01_dp
         ! Ideal distance factor: ||z[1] - y|| / ||z[0] - y||
         if (sspar%dideal <= zero) sspar%dideal = 0.5_dp
         ! Assumed operating order 'p'
         if (sspar%p <= zero) sspar%p = 2.0_dp

         call check_step_bounds(sspar, status)

      end associate

   end subroutine resolve_nf_config

   subroutine normal_flow_state_take_step(self, callbacks, config)
   !! Take one step along the zero curve with `step_normal_flow`.

      class(normal_flow_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the linearization holds its own.
      class(pc_config), intent(in) :: config
         !! Configuration, from which the tolerances of the step are taken.

      select type (config)
      class is (nf_config)
         ! Set different error tolerance if the trajectory y(s) has any high curvature
         ! components
         call self%set_tolerances(config%track_rtol, config%track_atol)
         if (any(abs(self%yp - self%ypold) > config%cursw*self%hold)) &
            call self%set_tolerances(config%answer_rtol, config%answer_atol)

         call step_normal_flow(self, config%sspar)
      class default
         self%status = HOMPACK_INTERNAL_ERROR
      end select

   end subroutine normal_flow_state_take_step

   subroutine normal_flow_state_correct(self, callbacks, z, dz)
   !! Compute the Newton step at `z`, used to find the point at \(\lambda=1\). A failure of
   !! the linear solver ends the search, so its iterations are not limited.

      class(normal_flow_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the linearization holds its own.
      real(dp), intent(in), contiguous :: z(:)
         !! Current estimate. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Newton step. `Shape: (n+1)`.

      associate (ws => self%workspace)

         call tangent_and_step(self, z, self%ypold, ws%wp, dz)

         ! The tangent at 'z' orients the next one
         if (self%status == HOMPACK_NONE) self%ypold = ws%wp

      end associate

   end subroutine normal_flow_state_correct

   subroutine step_normal_flow(state, sspar)
   !! This subroutine takes one step along the zero curve of the homotopy map using a
   !! predictor-corrector algorithm. The predictor uses a Hermite cubic interpolant, and
   !! the corrector returns to the zero curve along the flow normal to the Davidenko flow.
   !! `step_normal_flow` also estimates a step size `h` for the next step along the zero curve.

      type(normal_flow_state), intent(inout) :: state
         !! State variables of the solver.
      type(nf_step_bounds), intent(in) :: sspar
         !! Step-size control parameters.

      real(dp) :: dcalc, hfail, ht, lcalc, rcalc
      integer :: itnum, failure, linear_limit
      logical :: first, failed, converged

      call state%begin_step()
      if (state%crash) return

      first = state%start
      state%start = .false.
      ! If the last step was undone, it counts as a failure of this one
      failed = state%retry
      if (failed) hfail = 2*state%h
      state%retry = .false.

      associate (ws => state%workspace)

         if (first) then
            ! Determine a suitable initial step size
            state%h = min(state%h, 0.1_dp, &
                          sqrt(sqrt(state%relerr*(norm2(state%y) + one) + state%abserr)))
            state%h = min(max(state%h, sspar%hmin), sspar%hmax)

            ! Compute the tangent at the initial point, oriented towards increasing lambda
            state%ypold = zero
            state%ypold(1) = one
            call tangent_and_step(state, state%y, state%ypold, ws%wp, ws%tz)
            if (state%status /= HOMPACK_NONE) return
            state%yp = ws%wp
         end if

         ! The last linear systems solved were those at the current point
         linear_limit = iteration_budget(state%linearization%iterations)

         do
            ! Predict with a linear extrapolation on the first step, and with the Hermite
            ! cubic interpolant afterwards, then correct. The tangents computed by the
            ! corrector are oriented like the latest accepted one
            if (first) then
               ws%w = state%y + state%h*state%yp
               ws%z0 = ws%w
               call newton_corrector(state, state%ypold, linear_limit, converged, failure, &
                                     itnum, lcalc, rcalc)
            else
               ws%w = qofs(state%yold, state%ypold, state%y, state%yp, state%hold, &
                           state%hold + state%h)
               ws%z0 = ws%w
               call newton_corrector(state, state%yp, linear_limit, converged, failure, &
                                     itnum, lcalc, rcalc)
            end if
            if (state%status /= HOMPACK_NONE) return
            if (converged) converged = state%is_past_start(ws%w, ws%wp)
            if (converged) exit

            ! No convergence: reduce 'h' and try again
            if (state%h <= state%min_step()) then
               state%status = failure
               return
            end if
            if (failure == HOMPACK_LINEAR_FAILED) linear_limit = extended_budget(linear_limit)
            ! Record the step size that failed, except on the first step
            if (.not. first) then
               failed = .true.
               hfail = state%h
            end if
            state%h = state%h/2
         end do

         call state%accept_point(ws%w, ws%wp)

         ! OPTIMAL STEP SIZE ESTIMATION SECTION

         ! Calculate the distance factor 'dcalc'
         ws%tz = ws%z0 - state%y
         ws%w = ws%z1 - state%y
         dcalc = norm2(ws%tz)
         if (dcalc /= zero) dcalc = norm2(ws%w)/dcalc

         ! The optimal step size hbar is defined by
         !
         !   ht = hold * [min(lideal/lcalc, rideal/rcalc, dideal/dcalc)]**(1/p)
         !
         !   hbar = min [ max(ht, bmin*hold, hmin), bmax*hold, hmax ]

         ! If convergence had occurred after 1 iteration, set the contraction factor 'lcalc'
         ! to zero.
         if (itnum == 1) lcalc = zero

         ! Formula for optimal step size
         if (lcalc + rcalc + dcalc == zero) then
            ht = sspar%bmax*state%hold
         else
            ht = (one/max(lcalc/sspar%lideal, rcalc/sspar%rideal, &
                          dcalc/sspar%dideal))**(one/sspar%p)*state%hold
         end if

         ! 'ht' contains the estimated optimal step size. Put it within reasonable bounds
         state%h = sspar%clamp(ht, state%hold)

         if (itnum == 1) then
            ! If convergence had occurred after 1 iteration, don't decrease 'h'.
            state%h = max(state%h, state%hold)
         else if (itnum == MAX_NEWTON) then
            ! If convergence required all the iterations, don't increase 'h'.
            state%h = min(state%h, state%hold)
         end if

         ! Don't choose a step size larger than one that failed
         if (failed) state%h = min(state%h, hfail)

      end associate

   end subroutine step_normal_flow

   subroutine newton_corrector(state, orientation, linear_limit, converged, failure, &
                               itnum, lcalc, rcalc)
   !! Return the predicted point `workspace%w` to the zero curve with at most `MAX_NEWTON`
   !! Newton iterations. On convergence, `workspace%w` is the corrected point,
   !! `workspace%wp` the tangent there, and `workspace%z1` the first iterate.
   !! `state%status` is set if the iteration fails for a reason that a smaller step size
   !! cannot avoid.

      type(normal_flow_state), intent(inout) :: state
         !! State variables of the solver.
      real(dp), intent(in), contiguous :: orientation(:)
         !! Tangent vector that orients the ones computed along the iteration.
      integer, intent(in) :: linear_limit
         !! Maximum number of iterations to solve each linear system, see `iteration_budget`.
      logical, intent(out) :: converged
         !! Whether the iteration converged.
      integer, intent(out) :: failure
         !! Reason for not converging, to be reported if the step size cannot be reduced:
         !! `HOMPACK_NEWTON_FAILED`, `HOMPACK_NONFINITE` or `HOMPACK_LINEAR_FAILED`.
      integer, intent(out) :: itnum
         !! Number of iterations performed.
      real(dp), intent(out) :: lcalc
         !! Contraction factor: ratio of the lengths of the second and first Newton steps.
      real(dp), intent(out) :: rcalc
         !! Residual factor: ratio of the norms of the map at the second and first iterates.

      integer :: iter

      converged = .false.
      failure = HOMPACK_NEWTON_FAILED
      itnum = 0
      lcalc = zero
      rcalc = zero

      associate (ws => state%workspace)

         do iter = 1, MAX_NEWTON

            ! The step size is too long if the map may not be defined at 'w'
            if (.not. state%is_in_domain(ws%w)) return

            ! Calculate the Newton step 'tz' at the current point 'w'
            call tangent_and_step(state, ws%w, orientation, ws%wp, ws%tz, linear_limit)
            if (state%status == HOMPACK_NONFINITE .or. &
                state%status == HOMPACK_LINEAR_FAILED) then
               failure = state%status
               state%status = HOMPACK_NONE
               return
            end if
            if (state%status /= HOMPACK_NONE) return

            ! Take the Newton step
            ws%w = ws%w + ws%tz
            itnum = iter

            ! Compute quantities used for optimal step size estimation
            if (iter == 1) then
               lcalc = norm2(ws%tz)
               rcalc = norm2(ws%rho)
               ws%z1 = ws%w
            else if (iter == 2) then
               lcalc = norm2(ws%tz)/lcalc
               rcalc = norm2(ws%rho)/rcalc
            end if

            if (norm2(ws%tz) <= state%relerr*norm2(ws%w) + state%abserr) then
               converged = .true.
               return
            end if

         end do

      end associate

   end subroutine newton_corrector

   subroutine tangent_and_step(state, y, ypold, yp, tz, max_iterations)
   !! Evaluate the homotopy map and its Jacobian at `y`, and compute the unit tangent vector
   !! and the Newton step. The value of the map is left in `workspace%rho`, and the outcome
   !! in `state%status`.

      class(normal_flow_state), intent(inout) :: state
         !! State object.
      real(dp), intent(in), contiguous :: y(:)
         !! Point `(lambda, x)`. `Shape: (n+1)`.
      real(dp), intent(in), contiguous :: ypold(:)
         !! Tangent vector that orients the new one. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: tz(:)
         !! Newton step. `Shape: (n+1)`.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations to solve each linear system, if not solved directly.

      associate (rho => state%workspace%rho)

         ! The section 'a(:)' avoids an array temporary of the allocatable component
         call state%linearization%evaluate(state%problem_type, state%a(:), y, state%nfev, &
                                           state%njev, state%status, rho)
         if (state%status /= HOMPACK_NONE) return

         call state%linearization%tangent(ypold, yp, state%status, max_iterations)
         if (state%status /= HOMPACK_NONE) return

         call state%linearization%newton_step(rho, yp, tz, state%status, max_iterations)

      end associate

   end subroutine tangent_and_step

   pure subroutine normal_flow_workspace_alloc(self, n, stat)
   !! (Re)allocate all the arrays of the workspace and set them to zero.

      class(normal_flow_workspace), intent(inout) :: self
         !! Workspace object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      ! Release every array first: after a failed allocation, only some of them exist
      if (allocated(self%tz)) deallocate (self%tz)
      if (allocated(self%w)) deallocate (self%w)
      if (allocated(self%wp)) deallocate (self%wp)
      if (allocated(self%z0)) deallocate (self%z0)
      if (allocated(self%z1)) deallocate (self%z1)
      if (allocated(self%rho)) deallocate (self%rho)

      allocate (self%tz(n + 1), self%w(n + 1), self%wp(n + 1), self%z0(n + 1), &
                self%z1(n + 1), self%rho(n), source=zero, stat=stat)

   end subroutine normal_flow_workspace_alloc

   pure subroutine normal_flow_state_alloc(self, n, dima, stat)
   !! (Re)allocate all the arrays of the state, except those of the linearization, and set
   !! them to zero.

      class(normal_flow_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      call self%curve_state%alloc(n, dima, stat=stat)
      if (stat == 0) call self%workspace%alloc(n, stat=stat)
      if (stat /= 0) self%n = 0

   end subroutine normal_flow_state_alloc

end module hompack_normal_flow
