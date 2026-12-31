module test_callbacks
!! Callbacks that record progress or provoke failures, shared by the solver tests.

   use iso_c_binding, only: c_associated, c_f_pointer, c_int, c_ptr
   use hompack_kinds, only: dp, zero, one
   implicit none

   integer :: n_mon = 0, stop_mon_at = 0
      !! Number of calls to the recording monitor, and the call that requests a stop.
   logical :: bad_progress = .false.
      !! Set if the progress data received by the monitor is inconsistent between calls.
   logical :: monotonic_s = .true.
      !! Whether the arc length received by the monitor is required to never decrease.
   integer :: last_nfev_seen = 0
   real(dp) :: last_s_seen = 0.0_dp, last_lambda_seen = 0.0_dp, last_x_seen = 0.0_dp
   integer :: n_f = 0, n_jac = 0
      !! Number of calls to the failing function and Jacobian callbacks.
   integer :: fail_f_at = 0, fail_jac_at = 0
      !! Call number at which the function or Jacobian callback fails (`0`: never).
   real(dp) :: lambda_min_seen = zero, lambda_max_seen = zero
      !! Range of `lambda` in which [[steep_rho]] was evaluated.
   real(dp) :: largest_residual = zero
      !! Largest norm of the homotopy map at the points received by [[diodes_monitor]].

contains

   subroutine reset_monitor()
   !! Reset the state of the recording monitor.
      n_mon = 0
      stop_mon_at = 0
      bad_progress = .false.
      monotonic_s = .true.
      last_nfev_seen = 0
      last_s_seen = zero
      last_lambda_seen = zero
      last_x_seen = zero
   end subroutine reset_monitor

   subroutine recording_monitor(n, step, nfev, njev, s, lambda, x, ierr, data)
   !! Record the progress, check its consistency, and request a stop at call `stop_mon_at`.
      integer, intent(in) :: n
      integer, intent(in) :: step
      integer, intent(in) :: nfev
      integer, intent(in) :: njev
      real(dp), intent(in) :: s
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer(c_int), pointer :: counter

      n_mon = n_mon + 1
      if (step /= n_mon .or. nfev < last_nfev_seen .or. njev < 0 .or. lambda < zero .or. n /= 1) &
         bad_progress = .true.
      if (monotonic_s .and. s < last_s_seen) bad_progress = .true.
      last_nfev_seen = nfev
      last_s_seen = s
      last_lambda_seen = lambda
      last_x_seen = x(1)
      if (c_associated(data)) then
         call c_f_pointer(data, counter)
         counter = counter + 1
      end if
      ierr = 0
      if (n_mon == stop_mon_at) ierr = 1
   end subroutine recording_monitor

   subroutine nan_f(n, x, v, ierr, data)
   !! Return NaN everywhere.
      use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = ieee_value(one, ieee_quiet_nan)
      ierr = 0
   end subroutine nan_f

   subroutine cubic_nan_f(n, x, v, ierr, data)
   !! Evaluate `x**3 - 1`, which is undefined (NaN) for `x > 0.3`.
      use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      where (x > 0.3_dp)
         v = ieee_value(one, ieee_quiet_nan)
      elsewhere
         v = x**3 - one
      end where
      ierr = 0
   end subroutine cubic_nan_f

   subroutine scaled_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy `1e-20*(x - lambda)`, whose zero curve is `x = lambda`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = 1.0e-20_dp*(x - lambda)
      ierr = 0
   end subroutine scaled_rho

   subroutine scaled_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[scaled_rho]].
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      jac(:, 1) = -1.0e-20_dp
      do k = 1, n
         jac(k, k + 1) = 1.0e-20_dp
      end do
      ierr = 0
   end subroutine scaled_rhojac

   subroutine nan_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy `x - lambda`, which is undefined (NaN) for `lambda > 0.3`.
      use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      if (lambda > 0.3_dp) then
         v = ieee_value(one, ieee_quiet_nan)
      else
         v = x - lambda
      end if
      ierr = 0
   end subroutine nan_rho

   subroutine nan_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of `x - lambda`, which is finite everywhere.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      jac(:, 1) = -one
      do k = 1, n
         jac(k, k + 1) = one
      end do
      ierr = 0
   end subroutine nan_rhojac

   subroutine failing_f(n, x, v, ierr, data)
   !! Evaluate a linear function and fail at call number `fail_f_at`.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      n_f = n_f + 1
      v = x - one
      ierr = 0
      if (n_f == fail_f_at) ierr = 1
   end subroutine failing_f

   subroutine failing_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[failing_f]] and fail at call number `fail_jac_at`.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      n_jac = n_jac + 1
      jac = zero
      do k = 1, n
         jac(k, k) = one
      end do
      ierr = 0
      if (n_jac == fail_jac_at) ierr = 1
   end subroutine failing_fjac

   subroutine failing_fix_f(n, x, v, ierr, data)
   !! Evaluate a constant fixed-point map and fail at call number `fail_f_at`.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      n_f = n_f + 1
      v = 0.5_dp
      ierr = 0
      if (n_f == fail_f_at) ierr = 1
   end subroutine failing_fix_f

   subroutine failing_fix_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[failing_fix_f]] and fail at call number `fail_jac_at`.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      n_jac = n_jac + 1
      jac = zero
      ierr = 0
      if (n_jac == fail_jac_at) ierr = 1
   end subroutine failing_fix_fjac

   subroutine failing_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a linear homotopy and fail at call number `fail_f_at`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      n_f = n_f + 1
      v = x - (a(1) + lambda*a(2))
      ierr = 0
      if (n_f == fail_f_at) ierr = 1
   end subroutine failing_rho

   subroutine failing_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[failing_rho]] and fail at call number `fail_jac_at`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      n_jac = n_jac + 1
      jac = zero
      jac(:, 1) = -a(2)
      do k = 1, n
         jac(k, k + 1) = one
      end do
      ierr = 0
      if (n_jac == fail_jac_at) ierr = 1
   end subroutine failing_rhojac

   subroutine rank_loss_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a homotopy whose initial Jacobian loses rank.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = x
      ierr = 0
   end subroutine rank_loss_rho

   subroutine rank_loss_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Return a rank-deficient general-homotopy Jacobian.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      if (lambda == zero) then
         jac = one
      else
         jac = zero
      end if
      ierr = 0
   end subroutine rank_loss_rhojac

   subroutine newton_failure_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a nonzero residual that cannot be corrected.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = one
      ierr = 0
   end subroutine newton_failure_rho

   subroutine newton_failure_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Return a Jacobian that forces normal-flow correction failure.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      jac = zero
      jac(:, 1) = one
      ierr = 0
   end subroutine newton_failure_rhojac

   subroutine lost_curve_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a homotopy curve that folds into negative lambda.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = lambda - x + 2.0_dp*x*x
      ierr = 0
   end subroutine lost_curve_rho

   subroutine lost_curve_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Return the Jacobian for the lost-curve homotopy (scalar problem, `n = 1`).
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      jac(:, 1) = one
      jac(:, 2) = -one + 4.0_dp*x
      ierr = 0
   end subroutine lost_curve_rhojac

   subroutine constant_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Return `[0, I]`, which is not the Jacobian of [[newton_failure_rho]]: the augmented
   !! matrix is regular, but no correction reduces the residual.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      do k = 1, n
         jac(k, k + 1) = one
      end do
      ierr = 0
   end subroutine constant_rhojac

   subroutine sharp_turn_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a homotopy whose zero curve is straight, except for a turn of 90 degrees
   !! between `lambda = 0.01` and `lambda = 0.03`. The solution is `x = -0.96`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: slope, height

      call sharp_turn(lambda, height, slope)
      v = x - height
      ierr = 0
   end subroutine sharp_turn_rho

   subroutine sharp_turn_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Return the Jacobian of [[sharp_turn_rho]] (scalar problem, `n = 1`).
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: slope, height

      call sharp_turn(lambda, height, slope)
      jac(:, 1) = -slope
      jac(:, 2) = one
      ierr = 0
   end subroutine sharp_turn_rhojac

   pure subroutine sharp_turn(lambda, height, slope)
   !! Curve `x = height(lambda)`, with a slope that changes smoothly from 1 to -1.
      real(dp), intent(in) :: lambda
      real(dp), intent(out) :: height
      real(dp), intent(out) :: slope

      real(dp), parameter :: START = 0.01_dp, WIDTH = 0.02_dp, PI = acos(-one)
      real(dp) :: t

      t = (lambda - START)/WIDTH
      if (t <= zero) then
         height = lambda
         slope = one
      else if (t < one) then
         height = START + WIDTH/PI*sin(PI*t)
         slope = cos(PI*t)
      else
         height = START - WIDTH*(t - one)
         slope = -one
      end if
   end subroutine sharp_turn

   subroutine large_cubic_f(n, x, v, ierr, data)
   !! Evaluate `100*(x**3 + x - 3)`, whose root is 1.2134. The zero curve starts
   !! almost normal to the `lambda` axis.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = 100.0_dp*(x**3 + x - 3.0_dp)
      ierr = 0
   end subroutine large_cubic_f

   subroutine steep_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate `x - sin(3*lambda) - lambda`, and record the range of `lambda`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      lambda_min_seen = min(lambda_min_seen, lambda)
      lambda_max_seen = max(lambda_max_seen, lambda)
      v = x - sin(3*lambda) - lambda
      ierr = 0
   end subroutine steep_rho

   subroutine diodes_f(n, x, v, ierr, data)
   !! Currents, in mA, at the two nodes of a circuit with two diodes, which grow exponentially.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: diode(2)

      diode = 1.0e-9_dp*(exp(x(1:2)/0.02585_dp) - one)
      v(1) = x(1) - 3.0_dp + 20*(x(1) - x(2)) + diode(1)
      v(2) = 20*(x(2) - x(1)) + 2*diode(2)
      ierr = 0
   end subroutine diodes_f

   subroutine diodes_monitor(n, step, nfev, njev, s, lambda, x, ierr, data)
   !! Record the largest residual of the homotopy of [[diodes_f]] from the origin.
      integer, intent(in) :: n
      integer, intent(in) :: step
      integer, intent(in) :: nfev
      integer, intent(in) :: njev
      real(dp), intent(in) :: s
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: v(n)

      call diodes_f(n, x, v, ierr, data)
      largest_residual = max(largest_residual, norm2(lambda*v + (one - lambda)*x))
   end subroutine diodes_monitor

end module test_callbacks
