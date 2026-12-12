module test_ode_systems

   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use hompack_kinds, only: dp, one
   use hompack_core, only: HOMPACK_NONE, HOMPACK_CALLBACK_ERROR, HOMPACK_NONFINITE
   use hompack_ode, only: ode_system
   implicit none

   type, extends(ode_system) :: oscillator
   !! Harmonic oscillator, `y'' = -y`. It can be made to fail after a number of calls.
      integer :: calls = 0
      integer :: fail_at = 0
   contains
      procedure :: derivative => oscillator_derivative
   end type

   type, extends(ode_system) :: forced
   !! Non-autonomous equation `y' = cos(t)`.
   contains
      procedure :: derivative => forced_derivative
   end type

   type, extends(ode_system) :: wall
   !! `y' = 1`, which is not defined beyond `y = limit`.
      real(dp) :: limit = 1.5_dp
   contains
      procedure :: derivative => wall_derivative
   end type

   type, extends(ode_system) :: jump
   !! `y' = 0` before `t = 1`, and very large from then on.
   contains
      procedure :: derivative => jump_derivative
   end type

contains

   subroutine oscillator_derivative(self, t, y, yp, status)
      class(oscillator), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in), contiguous :: y(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status

      self%calls = self%calls + 1
      yp(1) = y(2)
      yp(2) = -y(1)
      status = HOMPACK_NONE
      if (self%calls == self%fail_at) status = HOMPACK_CALLBACK_ERROR
   end subroutine oscillator_derivative

   subroutine forced_derivative(self, t, y, yp, status)
      class(forced), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in), contiguous :: y(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status

      yp = cos(t)
      status = HOMPACK_NONE
   end subroutine forced_derivative

   subroutine jump_derivative(self, t, y, yp, status)
      class(jump), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in), contiguous :: y(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status

      yp = merge(0.0_dp, 1.0e20_dp, t < one)
      status = HOMPACK_NONE
   end subroutine jump_derivative

   subroutine wall_derivative(self, t, y, yp, status)
      class(wall), intent(inout) :: self
      real(dp), intent(in) :: t
      real(dp), intent(in), contiguous :: y(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status

      if (y(1) <= self%limit) then
         yp = one
         status = HOMPACK_NONE
      else
         yp = ieee_value(one, ieee_quiet_nan)
         status = HOMPACK_NONFINITE
      end if
   end subroutine wall_derivative

end module test_ode_systems

program test_ode
!! Test suite for the Adams integrator [[hompack_ode]].

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_core, only: HOMPACK_NONE, HOMPACK_CALLBACK_ERROR, HOMPACK_NONFINITE
   use hompack_ode, only: ode_system, adams_integrator
   use test_assertions
   use test_ode_systems
   implicit none

   call test_accuracy_follows_tolerance()
   call test_interpolation()
   call test_non_autonomous_and_backward()
   call test_tolerance_too_small()
   call test_restart()
   call test_derivative_failure()
   call test_non_finite_region()
   call test_discontinuity()

   write (*, "(a)") "All ODE integrator tests passed."

contains

   subroutine integrate(solver, system, y, tend, tol, max_order)
   !! Integrate up to `tend`, and interpolate the solution there.
      type(adams_integrator), intent(inout) :: solver
      class(ode_system), intent(inout) :: system
      real(dp), intent(inout) :: y(:)
      real(dp), intent(in) :: tend
      real(dp), intent(in) :: tol
      integer, intent(out), optional :: max_order

      real(dp) :: wt(size(y)), yout(size(y)), ypout(size(y)), tol_
      integer :: i, status
      logical :: crash

      tol_ = tol
      if (present(max_order)) max_order = 0
      do i = 1, 10000
         wt = abs(y) + one
         call solver%step(system, y, wt, tol_, crash, status)
         call assert_integer_equal(status, HOMPACK_NONE, "integrate: status")
         call assert_true(.not. crash, "integrate: no crash")
         if (present(max_order)) max_order = max(max_order, solver%order_old)
         if ((solver%t - tend)*solver%h >= zero) exit
      end do
      call assert_true(i <= 10000, "integrate: end reached")
      call solver%interpolate(tend, y, yout, ypout)
      y = yout
   end subroutine integrate

   subroutine test_accuracy_follows_tolerance()
      !! The global error decreases with the tolerance, and high orders are used.
      real(dp), parameter :: tend = 20.0_dp
      real(dp), parameter :: exact(2) = [cos(tend), -sin(tend)]
      real(dp), parameter :: tols(3) = [1.0e-4_dp, 1.0e-7_dp, 1.0e-10_dp]
      type(adams_integrator) :: solver
      type(oscillator) :: system
      real(dp) :: y(2), error(3)
      integer :: i, stat, max_order

      do i = 1, size(tols)
         y = [one, zero]
         call solver%initialize(2, zero, 0.1_dp, stat)
         call assert_integer_equal(stat, 0, "initialize")
         call integrate(solver, system, y, tend, tols(i), max_order)
         error(i) = maxval(abs(y - exact))
         call assert_true(error(i) < 100*tols(i), "oscillator: error within tolerance")
      end do
      call assert_true(error(2) < error(1)/10 .and. error(3) < error(2)/10, &
                       "oscillator: error decreases with tolerance")
      call assert_true(max_order > 4, "oscillator: the order is raised")
   end subroutine test_accuracy_follows_tolerance

   subroutine test_interpolation()
      !! Solution and derivative are accurate anywhere within the last step.
      real(dp), parameter :: tol = 1.0e-9_dp
      type(adams_integrator) :: solver
      type(oscillator) :: system
      real(dp) :: y(2), wt(2), yout(2), ypout(2), t, tprev, tol_
      integer :: i, j, stat, status
      logical :: crash

      y = [one, zero]
      tol_ = tol
      call solver%initialize(2, zero, 0.1_dp, stat)
      do i = 1, 40
         tprev = solver%t
         wt = abs(y) + one
         call solver%step(system, y, wt, tol_, crash, status)
         call assert_integer_equal(status, HOMPACK_NONE, "interpolation: status")
         call assert_real_close(solver%t - tprev, solver%hold, 1.0e-12_dp, zero, &
                                "interpolation: step size")
         do j = 0, 4
            t = tprev + j*(solver%t - tprev)/4
            call solver%interpolate(t, y, yout, ypout)
            call assert_vector_close(yout, [cos(t), -sin(t)], 1.0e-7_dp, zero, &
                                     "interpolation: solution")
            call assert_vector_close(ypout, [-sin(t), -cos(t)], 1.0e-6_dp, zero, &
                                     "interpolation: derivative")
         end do
      end do
   end subroutine test_interpolation

   subroutine test_non_autonomous_and_backward()
      !! The independent variable is passed to the system, and a negative step integrates
      !! backwards.
      type(adams_integrator) :: solver
      type(forced) :: system
      real(dp) :: y(1)
      integer :: i, stat
      real(dp) :: tend

      do i = 1, 2
         tend = merge(5.0_dp, -5.0_dp, i == 1)
         y = zero
         call solver%initialize(1, zero, sign(0.1_dp, tend), stat)
         call integrate(solver, system, y, tend, 1.0e-9_dp)
         call assert_vector_close(y, [sin(tend)], 1.0e-7_dp, zero, "y' = cos(t)")
      end do
   end subroutine test_non_autonomous_and_backward

   subroutine test_tolerance_too_small()
      !! A tolerance beyond the machine precision is increased, and no step is taken.
      type(adams_integrator) :: solver
      type(oscillator) :: system
      real(dp) :: y(2), wt(2), tol
      integer :: stat, status
      logical :: crash

      y = [one, zero]
      wt = abs(y) + one
      tol = eps64/10
      call solver%initialize(2, zero, 0.1_dp, stat)
      call solver%step(system, y, wt, tol, crash, status)
      call assert_true(crash, "tiny tolerance: crash")
      call assert_true(tol > eps64/10, "tiny tolerance: increased")
      call assert_true(solver%start .and. system%calls == 0, "tiny tolerance: no step")
      call assert_vector_close(y, [one, zero], zero, zero, "tiny tolerance: y unchanged")

      call solver%step(system, y, wt, tol, crash, status)
      call assert_true(.not. crash .and. solver%t > zero, "tiny tolerance: continues")

      ! Too small a step is increased likewise
      solver%h = eps64*solver%t
      call solver%step(system, y, wt, tol, crash, status)
      call assert_true(crash, "tiny step: crash")
      call assert_true(solver%h >= 4*eps64*solver%t, "tiny step: increased")
   end subroutine test_tolerance_too_small

   subroutine test_restart()
      !! A restart discards the history, and two integrators are independent.
      type(adams_integrator) :: solver, other
      type(oscillator) :: system
      type(forced) :: system2
      real(dp) :: y(2), z(1)
      integer :: stat

      y = [one, zero]
      call solver%initialize(2, zero, 0.1_dp, stat)
      call integrate(solver, system, y, 2.0_dp, 1.0e-9_dp)

      z = zero
      call other%initialize(1, zero, 0.1_dp, stat)
      call integrate(other, system2, z, one, 1.0e-9_dp)

      ! 'y' now holds the solution at t = 2
      call solver%restart(2.0_dp)
      call assert_true(solver%start, "restart: flag")
      call integrate(solver, system, y, 4.0_dp, 1.0e-9_dp)
      call assert_vector_close(y, [cos(4.0_dp), -sin(4.0_dp)], 1.0e-7_dp, zero, &
                               "restart: solution")
   end subroutine test_restart

   subroutine test_derivative_failure()
      !! A failure of the system aborts the step, leaving the solution unchanged.
      type(adams_integrator) :: solver
      type(oscillator) :: system
      real(dp) :: y(2), ybefore(2), wt(2), tol
      integer :: fail_at, i, stat, status
      logical :: crash

      ! Fail at the initial, predicted and corrected evaluations
      do fail_at = 1, 3
         system%calls = 0
         system%fail_at = fail_at
         y = [one, zero]
         tol = 1.0e-6_dp
         call solver%initialize(2, zero, 0.1_dp, stat)
         do i = 1, 10
            ybefore = y
            wt = abs(y) + one
            call solver%step(system, y, wt, tol, crash, status)
            if (status /= HOMPACK_NONE) exit
         end do
         call assert_integer_equal(status, HOMPACK_CALLBACK_ERROR, "failure: status")
         call assert_integer_equal(system%calls, fail_at, "failure: no further calls")
         call assert_vector_close(y, ybefore, zero, zero, "failure: y unchanged")
      end do
   end subroutine test_derivative_failure

   subroutine test_non_finite_region()
      !! The step is reduced to stay where the system is defined, and the failure is
      !! reported only when that is no longer possible.
      type(adams_integrator) :: solver
      type(wall) :: system
      real(dp) :: y(1), wt(1), tol
      integer :: i, stat, status
      logical :: crash

      y = zero
      tol = 1.0e-6_dp
      call solver%initialize(1, zero, 0.1_dp, stat)
      do i = 1, 200
         wt = abs(y) + one
         call solver%step(system, y, wt, tol, crash, status)
         if (status /= HOMPACK_NONE) exit
         call assert_true(y(1) <= system%limit, "wall: inside the domain")
      end do
      call assert_integer_equal(status, HOMPACK_NONFINITE, "wall: status")
      call assert_real_close(y(1), system%limit, 1.0e-12_dp, zero, "wall: reached")
      call assert_real_close(solver%t, system%limit, 1.0e-12_dp, zero, "wall: time")
   end subroutine test_non_finite_region

   subroutine test_discontinuity()
      !! Repeated step failures end with a crash, once the step size cannot be reduced.
      type(adams_integrator) :: solver
      type(jump) :: system
      real(dp) :: y(1), wt(1), tol
      integer :: i, stat, status
      logical :: crash

      y = one
      wt = one
      tol = 1.0e-6_dp
      call solver%initialize(1, zero, 0.1_dp, stat)
      do i = 1, 100
         call solver%step(system, y, wt, tol, crash, status)
         if (crash) exit
      end do
      call assert_true(crash, "jump: crash")
      call assert_true(tol > 1.0e-6_dp, "jump: tolerance increased")
      call assert_real_close(solver%t, one, 1.0e-12_dp, zero, "jump: stops before it")
      call assert_vector_close(y, [one], zero, zero, "jump: solution before it")
   end subroutine test_discontinuity

end program test_ode
