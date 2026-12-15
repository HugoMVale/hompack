program test_core
!! Test suite for the homotopy map routines of [[hompack_homotopy]] and [[hompack_numerics]].

   use:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use hompack_kinds, only: dp
   use hompack_problem
   use hompack_status_codes
   use hompack_homotopy
   use hompack_numerics
   use test_assertions
   use test_callbacks
   use test_problems
   implicit none

   integer, parameter :: n = 3
   real(dp), parameter :: x(n) = [0.3_dp, -1.2_dp, 2.0_dp]
   real(dp), parameter :: a(n) = [1.0_dp, 0.5_dp, -0.25_dp]
   real(dp), parameter :: lambda = 0.4_dp
   real(dp), parameter :: tol = 1.0e-14_dp

   call test_fixed_point_map()
   call test_zero_find_map()
   call test_curve_tracking_map()
   call test_map_errors()
   call test_root_finder()

   write (*, "(a)") "All core tests passed."

contains

   subroutine check_map(callbacks, problem_type, expected, message)
      !! Verify the map evaluated with and without the Jacobian.
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: problem_type
      real(dp), intent(in) :: expected(n)
      character(len=*), intent(in) :: message

      real(dp) :: rho(n), rho_jac(n), jac(n, n + 1)
      integer :: status, nfev, njev

      nfev = 0
      njev = 0

      call homotopy_map(callbacks, problem_type, n, a, lambda, x, rho, nfev, status)
      call assert_integer_equal(nfev, 1, message//" map evaluations")
      call assert_integer_equal(status, HOMPACK_NONE, message//" map status")
      call assert_vector_close(rho, expected, tol, tol, message//" map")

      nfev = 0
      call homotopy_jacobian(callbacks, problem_type, n, a, lambda, x, jac, nfev, njev, &
                             status, rho_jac)
      ! Finite differences are counted as evaluations of the function, not of the Jacobian
      if (associated(callbacks%fjac) .or. associated(callbacks%rhojac)) then
         call assert_integer_equal(njev, 1, message//" Jacobian callback evaluations")
         call assert_integer_equal(nfev, 1, message//" function evaluations")
      else
         call assert_integer_equal(njev, 0, message//" no Jacobian callback evaluations")
         call assert_integer_equal(nfev, merge(n + 2, n + 1, problem_type == &
                                               HOMPACK_PROBLEM_CURVE_TRACK), &
                                   message//" finite-difference evaluations")
      end if
      call assert_integer_equal(status, HOMPACK_NONE, message//" Jacobian status")
      call assert_vector_close(rho_jac, expected, tol, tol, message//" Jacobian map")
   end subroutine check_map

   subroutine test_fixed_point_map()
      !! rho = x - a + lambda*(a - f(x))
      type(xf_callbacks) :: callbacks
      real(dp) :: v(n)
      integer :: ierr

      callbacks%f => fixed_point_f
      call fixed_point_f(n, x, v, ierr, callbacks%data)

      call check_map(callbacks, HOMPACK_PROBLEM_FIX_POINT, x - a + lambda*(a - v), &
                     "fixed point")
   end subroutine test_fixed_point_map

   subroutine test_zero_find_map()
      !! rho = lambda*f(x) + (1 - lambda)*(x - a)
      type(xf_callbacks) :: callbacks
      real(dp) :: v(n)
      integer :: ierr

      callbacks%f => brown_f
      call brown_f(n, x, v, ierr, callbacks%data)

      call check_map(callbacks, HOMPACK_PROBLEM_ZERO_FIND, &
                     lambda*v + (1 - lambda)*(x - a), "zero finding")
   end subroutine test_zero_find_map

   subroutine test_curve_tracking_map()
      !! The map is the user's `rho`
      type(xf_callbacks) :: callbacks
      real(dp) :: v(n)
      integer :: ierr

      callbacks%rho => blend_rho
      call blend_rho(n, n, a, lambda, x, v, ierr, callbacks%data)

      call check_map(callbacks, HOMPACK_PROBLEM_CURVE_TRACK, v, "curve tracking")
   end subroutine test_curve_tracking_map

   subroutine test_map_errors()
      !! Callback failures and non-finite values are reported.
      type(xf_callbacks) :: callbacks
      real(dp) :: rho(n), bad(n)
      integer :: status, nfev

      nfev = 0

      callbacks%f => failing_f
      fail_f_at = 1
      call homotopy_map(callbacks, HOMPACK_PROBLEM_ZERO_FIND, n, a, lambda, x, rho, nfev, status)
      call assert_integer_equal(status, HOMPACK_CALLBACK_ERROR, "failing f")

      callbacks%rho => failing_rho
      n_f = 0
      call homotopy_map(callbacks, HOMPACK_PROBLEM_CURVE_TRACK, n, a, lambda, x, rho, &
                        nfev, status)
      call assert_integer_equal(status, HOMPACK_CALLBACK_ERROR, "failing rho")

      callbacks%f => linear_zero_f
      bad = x
      bad(2) = ieee_value(bad(2), ieee_quiet_nan)
      call homotopy_map(callbacks, HOMPACK_PROBLEM_ZERO_FIND, n, a, lambda, bad, rho, &
                        nfev, status)
      call assert_integer_equal(status, HOMPACK_NONFINITE, "non-finite map")
   end subroutine test_map_errors

   subroutine test_root_finder()
      !! Each outcome of the root finder.
      type(root_finder) :: finder
      integer :: evaluations

      ! Root of x**3 - 2 in (0, 2)
      call finder%start(0.0_dp, 2.0_dp, tol, tol)
      evaluations = 0
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(finder%t**3 - 2)
         evaluations = evaluations + 1
      end do
      call assert_true(finder%converged(), "root is found")
      call assert_real_close(finder%b, 2.0_dp**(1.0_dp/3), tol, tol, "root value")
      call assert_true(evaluations < 20, "faster than bisection")

      ! A finder can be started again
      call finder%start(0.0_dp, 2.0_dp, tol, tol)
      call assert_integer_equal(finder%outcome, ROOT_RUNNING, "restarted finder runs")
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(finder%t - 1)
      end do
      call assert_integer_equal(finder%outcome, ROOT_EXACT, "exact root")
      call assert_true(finder%converged(), "exact root converged")

      ! Sign change across a pole
      call finder%start(0.0_dp, 3.0_dp, tol, tol)
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(1/(finder%t - 1))
      end do
      call assert_integer_equal(finder%outcome, ROOT_POLE, "pole")
      call assert_true(.not. finder%converged(), "pole is not a root")

      ! No sign change
      call finder%start(0.0_dp, 3.0_dp, tol, tol)
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update((finder%t - 1)**2 + 1)
      end do
      call assert_integer_equal(finder%outcome, ROOT_NO_SIGN_CHANGE, "no sign change")
   end subroutine test_root_finder

end program test_core
