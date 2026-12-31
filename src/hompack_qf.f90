module hompack_qf
!! The [[qf_solver]] solver: the algorithm of [[hompack_augmented]] with a dense Jacobian and a
!! quasi-Newton corrector. The QR factorization of the augmented Jacobian is updated with
!! Broyden's formula (see [[hompack_qr_factorization]]), so that the Jacobian is usually
!! evaluated only once per step, which pays off if it is expensive.

   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks, xf_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS, &
                                   HOMPACK_RANK_LOSS
   use hompack_homotopy, only: homotopy_map, homotopy_jacobian
   use hompack_solver, only: TYPE_NAME_LEN, hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: iteration_limit, track_curve
   use hompack_augmented, only: qf_config, resolve_qf_config, augmented_state
   use hompack_qr_factorization, only: qr_factorization
   implicit none
   private

   public :: qf_solver

   type, extends(augmented_state) :: qf_state
   !! State variables for [[qf_solver]].
      type(xf_callbacks) :: callbacks
         !! User-supplied callbacks, including those of the Jacobian.
      type(qr_factorization) :: qr
         !! Factorization of the approximate augmented Jacobian. Its first `n` rows
         !! approximate the Jacobian of the homotopy map, and its last row is a tangent
         !! vector.
      real(dp) :: row_scale = one
         !! Factor applied to the last row of the augmented Jacobian, so that it is not
         !! dominated by or negligible against the Jacobian of the homotopy map.
      real(dp), allocatable :: jac(:, :)
         !! Workspace for the Jacobian of the homotopy map. `Shape: (n, n+1)`.
      real(dp), allocatable :: augmented(:, :)
         !! Workspace for the augmented Jacobian. `Shape: (n+1, n+1)`.
      real(dp), allocatable :: rho(:)
         !! Homotopy map at the last point where the Jacobian was evaluated, which is `y`
         !! at the start of a step. `Shape: (n)`.
      real(dp), allocatable :: z_prev(:)
         !! Point of the last evaluation of the augmented map by the quasi-Newton
         !! iteration. `Shape: (n+1)`.
      real(dp), allocatable :: f_prev(:)
         !! Augmented map at `z_prev`. `Shape: (n+1)`.
   contains
      procedure :: alloc => qf_state_alloc
      procedure :: tangent => qf_state_tangent
      procedure :: correct_prediction => qf_state_correct_prediction
      procedure :: distance_to_curve => qf_state_distance_to_curve
      procedure :: correct => qf_state_correct
      procedure :: begin_end_game => qf_state_begin_end_game
   end type

   type, extends(hompack_solver_base) :: qf_solver
   !! Container to hold the state variables and user-supplied callbacks of the solver.
      type(qf_state) :: state
      type(qf_config) :: config
   contains
      procedure :: initialize => qf_solver_initialize
      procedure :: type_name => qf_solver_type_name
      procedure :: reset_state => qf_solver_reset_state
      procedure :: track => qf_solver_track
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

      integer :: stat
      type(qf_config) :: config_

      call self%begin_initialize(problem_type, callbacks%problem_callbacks, n, dima, status)
      if (status%code /= HOMPACK_NONE) return

      if (present(config)) config_ = config
      call resolve_qf_config(config_, n, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. Its other
      ! fields are set at the start of each solve.
      self%state%callbacks = callbacks
      call self%state%alloc(n, self%dima, stat=stat)
      call self%end_initialize(stat, status)
      if (status%code == HOMPACK_SUCCESS) self%config = config_

   end function qf_solver_initialize

   pure function qf_solver_type_name(self) result(name)
   !! Name of the solver type.

      class(qf_solver), intent(in) :: self
         !! Solver object.
      character(len=TYPE_NAME_LEN) :: name

      name = "qf_solver"

   end function qf_solver_type_name

   pure subroutine qf_solver_reset_state(self, x0, a)
   !! Set the start conditions of a new solve.

      class(qf_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector.

      call self%state%reset(self%problem_type, x0, a)

   end subroutine qf_solver_reset_state

   subroutine qf_solver_track(self, callbacks, new_budget, result)
   !! Track the zero curve from the current state of the solver.

      class(qf_solver), intent(inout) :: self
         !! Solver object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(in) :: new_budget
         !! Whether `config%max_steps` steps are allowed, instead of those left over.
      type(hompack_result), intent(inout) :: result
         !! Result of the call.

      integer :: code

      if (new_budget) self%state%limit = self%config%max_steps
      call track_curve(self%state, callbacks, self%config, code)
      call self%state%result(code, result)

   end subroutine qf_solver_track

   subroutine qf_state_begin_end_game(self, callbacks)
   !! Start the quasi-Newton iteration of the search for the point at \(\lambda=1\) from
   !! the last point found on the zero curve.

      class(qf_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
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
      state%f_prev(state%n + 1) = state%row_scale*dot_product(state%yp, state%y)

   end subroutine anchor_at_current_point

   subroutine augmented_map(state, callbacks, z, f)
   !! Evaluate the homotopy map augmented with the linear equation `dot_product(yp, z)`.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(out) :: f(state%n + 1)
         !! Value of the augmented map.

      associate (n => state%n)
         call homotopy_map(callbacks, state%problem_type, n, state%a, z(1), z(2:n + 1), &
                           f(1:n), state%nfev, state%status)
         f(n + 1) = state%row_scale*dot_product(state%yp, z)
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
      type(problem_callbacks), intent(in) :: callbacks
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

   subroutine factorize_augmented(state, z, last_row)
   !! Evaluate the Jacobian of the homotopy map at `z`, append `last_row`, multiplied by
   !! the size of the Jacobian, to it, and factorize the result. The scaling makes the rank
   !! check independent of the scale of the homotopy map. The value of the map is left in
   !! `state%rho`.

      class(qf_state), intent(inout) :: state
         !! State object. `status` is set.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(in) :: last_row(state%n + 1)
         !! Last row of the augmented Jacobian.

      real(dp) :: s

      associate (n => state%n)

         call homotopy_jacobian(state%callbacks, state%problem_type, n, state%a, z(1), &
                                z(2:n + 1), state%jac, state%nfev, state%njev, &
                                state%status, rho=state%rho)
         if (state%status /= HOMPACK_NONE) return

         s = maxval(abs(state%jac))
         if (s <= zero) s = one
         state%row_scale = s

         state%augmented(1:n, :) = state%jac
         state%augmented(n + 1, :) = s*last_row
         call state%qr%factorize(state%augmented, state%status)

      end associate

   end subroutine factorize_augmented

   subroutine qf_state_tangent(self, callbacks, z, ypold, yp)
   !! Compute the unit tangent vector to the zero curve at `z`, from a new Jacobian. The
   !! factorization is left with that vector as its last row.

      class(qf_state), intent(inout) :: self
         !! State object. `status` is set.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the state holds those of the Jacobian.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(in), contiguous :: ypold(:)
         !! Tangent vector at the previous point, which orients the new one.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector.

      real(dp) :: e(self%n + 1)

      call factorize_augmented(self, z, ypold)
      if (self%status /= HOMPACK_NONE) return

      ! The solution of [d rho; ypold] yp = e is in the kernel of d rho, and makes an acute
      ! angle with ypold
      e = zero
      e(self%n + 1) = one
      call self%qr%solve(e, yp, self%status)
      if (self%status /= HOMPACK_NONE) return
      yp = yp/norm2(yp)

      ! Replace the last row, ypold, by yp
      call self%qr%update(e, self%row_scale*(yp - ypold))

   end subroutine qf_state_tangent

   subroutine qf_state_distance_to_curve(self, distance)
   !! Length of the Newton step from the point where the tangent was computed. The corrector
   !! stops when its steps are short, but they come from an approximate Jacobian, and can be
   !! short far from the curve. The new Jacobian of the tangent gives the true distance
   !! without evaluating the map again.

      class(qf_state), intent(inout) :: self
         !! State object. `status` is set.
      real(dp), intent(out) :: distance
         !! Estimated distance.

      real(dp) :: f(self%n + 1), dz(self%n + 1)

      f(1:self%n) = self%rho
      f(self%n + 1) = zero
      call quasi_newton_step(self, f, dz)
      distance = norm2(dz)

   end subroutine qf_state_distance_to_curve

   subroutine qf_state_correct_prediction(self, callbacks, rebuild, z, converged)
   !! Return the predicted point `z` to the zero curve with the quasi-Newton iteration.
   !! `self%status` is set if an evaluation fails; otherwise, `converged` tells whether
   !! the tolerances were reached.

      class(qf_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(in) :: rebuild
         !! Whether to start from a new Jacobian at the predicted point, as is done after a
         !! failure, instead of the current approximation.
      real(dp), intent(inout), contiguous :: z(:)
         !! Predicted point on input, corrected point on output.
      logical, intent(out) :: converged
         !! Whether the iteration converged.

      real(dp) :: dz(self%n + 1), f(self%n + 1)
      integer :: iter

      converged = .false.
      if (.not. self%is_in_domain(z)) return

      if (rebuild) then
         ! Newton step from the predicted point
         call factorize_augmented(self, z, self%yp)
         if (self%status /= HOMPACK_NONE) return

         self%z_prev = z
         self%f_prev(1:self%n) = self%rho
         self%f_prev(self%n + 1) = self%row_scale*dot_product(self%yp, z)
         f = self%f_prev

         call quasi_newton_step(self, f, dz)
         if (self%status == HOMPACK_NONE) z = z + dz
      else
         call anchor_at_current_point(self)
      end if

      if (self%status == HOMPACK_NONE) then
         do iter = 1, iteration_limit(self%relerr, self%abserr)

            if (.not. self%is_in_domain(z)) return
            call self%correct(callbacks, z, dz)
            if (self%status /= HOMPACK_NONE) exit

            z = z + dz
            if (norm2(dz) <= self%relerr*norm2(z) + self%abserr) then
               converged = .true.
               return
            end if

         end do
      end if

      ! A step that is not finite, because the approximate Jacobian became singular, is
      ! only a failure to converge
      if (self%status == HOMPACK_RANK_LOSS) self%status = HOMPACK_NONE

   end subroutine qf_state_correct_prediction

   pure subroutine qf_state_alloc(self, n, dima, stat)
   !! Initializes `qf_state`, i.e., (re)allocates all allocatable arrays and sets them to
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

      call self%curve_state%alloc(n, dima, stat=ierr(1))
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
