program test_core
!! Test suite for the homotopy map routines of [[hompack_homotopy]] and [[hompack_numerics]].

   use:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use, intrinsic :: iso_c_binding, only: c_null_ptr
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
   call test_finite_difference_jacobian()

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

      ! Evaluations of finite differences are counted as made: the second call fails
      block
         real(dp) :: jac(n, n + 1)
         integer :: njev
         type(xf_callbacks) :: fd_callbacks
         fd_callbacks%f => failing_f
         n_f = 0
         fail_f_at = 2
         nfev = 0
         njev = 0
         call homotopy_jacobian(fd_callbacks, HOMPACK_PROBLEM_ZERO_FIND, n, a, lambda, x, jac, &
                                nfev, njev, status)
         call assert_integer_equal(status, HOMPACK_CALLBACK_ERROR, "failing finite difference")
         call assert_integer_equal(nfev, 2, "evaluations up to the failed finite difference")
         fail_f_at = 0
      end block
   end subroutine test_map_errors

   subroutine test_finite_difference_jacobian()
      !! Verify the finite-difference Jacobian routines against analytic Jacobians.
      integer, parameter :: n = 5
      real(dp), parameter :: x(n) = [0.5_dp, -1.0_dp, 0.0_dp, 3.0_dp, 100.0_dp]
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      real(dp) :: f0(n), jac(n, n), jacr(n, n + 1)
      real(dp) :: jac_exact(n, n), jacr_exact(n, n + 1), jac1(1, 1)
      integer :: i, k, ierr

      ! Core routine for f(x), against the analytic Jacobian. The remaining test problems
      ! are cross-checked as well, which validates the layout of the full matrix.
      call brown_f(n, x, f0, ierr, c_null_ptr)
      call fdjac_f(brown_f, n, x, f0, jac, ierr, c_null_ptr)
      call assert_integer_equal(ierr, 0, "fdjac_f error flag")
      call brown_fjac(n, x, jac_exact, ierr, c_null_ptr)
      call assert_integer_equal(ierr, 0, "brown_fjac error flag")
      do k = 1, n
         call assert_vector_close(jac(:, k), jac_exact(:, k), 1.0e-5_dp, 1.0e-6_dp, "fdjac_f column")
      end do

      call linear_zero_f(n, x, f0, ierr, c_null_ptr)
      call fdjac_f(linear_zero_f, n, x, f0, jac, ierr, c_null_ptr)
      call linear_zero_fjac(n, x, jac_exact, ierr, c_null_ptr)
      do k = 1, n
         call assert_vector_close(jac(:, k), jac_exact(:, k), 1.0e-6_dp, 1.0e-6_dp, &
                                  "fdjac_f column of linear problem")
      end do

      call fixed_point_f(n, x, f0, ierr, c_null_ptr)
      call fdjac_f(fixed_point_f, n, x, f0, jac, ierr, c_null_ptr)
      call fixed_point_fjac(n, x, jac_exact, ierr, c_null_ptr)
      do k = 1, n
         call assert_vector_close(jac(:, k), jac_exact(:, k), 1.0e-6_dp, 1.0e-6_dp, &
                                  "fdjac_f column of fixed-point problem")
      end do

      ! Core routine for rho(a,lambda,x), including the reversed step at lambda = 1
      do i = 1, 2
         call curve_rho(n, size(parameter), parameter, merge(0.3_dp, 1.0_dp, i == 1), x, f0, &
                        ierr, c_null_ptr)
         call fdjac_rho(curve_rho, n, size(parameter), parameter, merge(0.3_dp, 1.0_dp, i == 1), &
                        x, f0, jacr, ierr, c_null_ptr)
         call assert_integer_equal(ierr, 0, "fdjac_rho error flag")
         call curve_rhojac(n, size(parameter), parameter, merge(0.3_dp, 1.0_dp, i == 1), x, &
                           jacr_exact, ierr, c_null_ptr)
         call assert_integer_equal(ierr, 0, "curve_rhojac error flag")
         call assert_vector_close(jacr(:, 1), jacr_exact(:, 1), 1.0e-6_dp, 1.0e-6_dp, &
                                  "fdjac_rho d/dlambda")
         do k = 2, n + 1
            call assert_vector_close(jacr(:, k), jacr_exact(:, k), 1.0e-6_dp, 1.0e-6_dp, &
                                     "fdjac_rho d/dx")
         end do
      end do

      ! Error flags of the user routine are propagated
      n_f = 0
      fail_f_at = 1
      call fdjac_f(failing_f, 1, x(1:1), f0(1:1), jac1, ierr, c_null_ptr)
      call assert_true(ierr /= 0, "fdjac_f propagates the error flag")
      fail_f_at = 0
   end subroutine test_finite_difference_jacobian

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

      ! Roots at the ends of the interval
      call finder%start(0.0_dp, 1.0_dp, tol, tol)
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(finder%t)
      end do
      call assert_integer_equal(finder%outcome, ROOT_EXACT, "root at first end")
      call assert_real_close(finder%b, 0.0_dp, tol, tol, "root value at first end")

      call finder%start(0.0_dp, 1.0_dp, tol, tol)
      do while (finder%outcome == ROOT_RUNNING)
         call finder%update(finder%t - 1)
      end do
      call assert_integer_equal(finder%outcome, ROOT_EXACT, "root at second end")
      call assert_real_close(finder%b, 1.0_dp, tol, tol, "root value at second end")
   end subroutine test_root_finder

end program test_core
