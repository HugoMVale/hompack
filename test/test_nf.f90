program test_nf
!! Test suite for normal-flow object-interface [[hompack_nf]] functionality.

   use:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_negative_inf
   use iso_c_binding, only: c_int, c_loc, c_null_ptr
   use hompack_kinds, only: dp, eps64
   use hompack_homotopy, only: fdjac_f, fdjac_rho
   use hompack
   use test_assertions
   use test_callbacks
   use test_status_assertions
   use test_problems
   implicit none

   call test_zero_find()
   call test_fixed_point()
   call test_curve_tracking()
   call test_finite_difference_jacobian()
   call test_solver_defaults_reuse_and_reinitialization()
   call test_initialize_validation()
   call test_solve_validation()
   call test_non_finite_validation()
   call test_iteration_limit_restart()
   call test_tolerance_increase_restart()
   call test_restart_rejection()
   call test_terminal_failures()
   call test_callback_errors()
   call test_status_reporting()
   call test_monitor()
   call test_nonfinite_callbacks()

   write (*, "(a)") "All nf object-interface tests passed."

contains

   subroutine set_standard_f_callbacks(callbacks)
      !! Bind the standard linear zero-finding callbacks.
      type(xf_callbacks), intent(out) :: callbacks

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
   end subroutine set_standard_f_callbacks

   subroutine test_zero_find()
      !! Verify zero finding with Brown's multidimensional function.
      integer :: i
      real(dp) :: residual(5)
      integer :: ierr
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      config%track_rtol = 0.5e-4_dp
      config%track_atol = 0.5e-4_dp
      config%answer_rtol = 1.0e-10_dp
      config%answer_atol = 1.0e-10_dp
      config%sspar%lideal = 0.4_dp

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5, config=config)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Brown initialize")

      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Brown solve")
      call assert_true(allocated(result%x), "Brown result x is allocated")
      call assert_integer_equal(size(result%x), 5, "Brown result dimension")
      call assert_real_close(result%lambda, 1.0_dp, 1.0e-10_dp, zero, &
                             "Brown result lambda")
      call assert_vector_close(result%x, [(1.0_dp, i=1, 5)], 1.0e-8_dp, 1.0e-8_dp, &
                               "Brown solution")
      call brown_f(size(result%x), result%x, residual, ierr, callbacks%data)
      call assert_integer_equal(ierr, 0, "Brown callback error flag")
      call assert_vector_norm_close(residual, zero, 2.0e-8_dp, zero, &
                                    "Brown residual")
      call assert_true(result%nfev > 0, "Brown evaluation count is positive")
      call assert_true(result%arc_length > zero, "Brown arc length is positive")
      call assert_real_close(solver%config%sspar%lideal, 0.4_dp, zero, zero, &
                             "Custom step parameter preserved")
   end subroutine test_zero_find

   subroutine test_fixed_point()
      !! Verify the scalar fixed-point problem through the object interface.
      real(dp) :: image(1)
      integer :: ierr
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => fixed_point_f
      callbacks%fjac => fixed_point_fjac

      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Fixed-point initialize")

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Fixed-point solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-9_dp, 1.0e-9_dp, &
                               "Fixed-point solution")
      call fixed_point_f(size(result%x), result%x, image, ierr, callbacks%data)
      call assert_integer_equal(ierr, 0, "Fixed-point callback error flag")
      call assert_vector_close(image, result%x, 1.0e-9_dp, 1.0e-9_dp, &
                               "Fixed-point residual")
      call assert_real_close(result%lambda, 1.0_dp, 1.0e-10_dp, zero, &
                             "Fixed-point result lambda")
   end subroutine test_fixed_point

   subroutine test_curve_tracking()
      !! Verify general curve tracking and callback-data forwarding.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      real(dp) :: residual(1)
      type(callback_probe), target :: probe
      integer :: ierr
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      call reset_callback_probe(probe)
      probe%scale = 1.5_dp
      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      callbacks%data = c_loc(probe)

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Curve-tracking initialize")

      result = solver%solve([parameter(1)], a=parameter)
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", &
                            "Curve-tracking solve")
      call assert_vector_close(result%x, [parameter(1) + probe%scale*parameter(2)], &
                               1.0e-9_dp, 1.0e-9_dp, "Curve-tracking endpoint")
      call curve_rho(size(result%x), size(parameter), parameter, 1.0_dp, result%x, residual, &
                     ierr, callbacks%data)
      call assert_integer_equal(ierr, 0, "Curve callback error flag")
      call assert_vector_norm_close(residual, zero, 1.0e-9_dp, zero, &
                                    "Curve-tracking residual")
      call assert_real_close(result%lambda, 1.0_dp, 1.0e-10_dp, zero, &
                             "Curve-tracking result lambda")
      call assert_true(probe%f_calls > 0, "Curve callback received user data")
      call assert_true(probe%jac_calls > 0, "Curve Jacobian received user data")
   end subroutine test_curve_tracking

   subroutine test_finite_difference_jacobian()
      !! Verify the finite-difference Jacobian routines and solves without Jacobian callbacks.
      integer, parameter :: n = 5
      real(dp), parameter :: x(n) = [0.5_dp, -1.0_dp, 0.0_dp, 3.0_dp, 100.0_dp]
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      real(dp) :: f0(n), jac(n, n), jacr(n, n + 1), image(1), residual(5)
      real(dp) :: jac_exact(n, n), jacr_exact(n, n + 1), jac1(1, 1)
      integer :: i, k, ierr
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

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

      ! Zero finding without fjac
      callbacks%f => brown_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Brown FD initialize")
      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Brown FD solve")
      call assert_vector_close(result%x, [(1.0_dp, i=1, 5)], 1.0e-7_dp, 1.0e-7_dp, "Brown FD solution")
      call brown_f(size(result%x), result%x, residual, ierr, c_null_ptr)
      call assert_vector_norm_close(residual, zero, 1.0e-7_dp, zero, "Brown FD residual")

      ! Fixed point without fjac
      callbacks = xf_callbacks()
      callbacks%f => fixed_point_f
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Fixed-point FD initialize")
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Fixed-point FD solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-8_dp, 1.0e-8_dp, &
                               "Fixed-point FD solution")
      call fixed_point_f(size(result%x), result%x, image, ierr, c_null_ptr)
      call assert_vector_close(image, result%x, 1.0e-8_dp, 1.0e-8_dp, "Fixed-point FD residual")

      ! Curve tracking without rhojac
      callbacks = xf_callbacks()
      callbacks%rho => curve_rho
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Curve FD initialize")
      result = solver%solve([parameter(1)], a=parameter)
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Curve FD solve")
      call assert_vector_close(result%x, [parameter(1) + parameter(2)], 1.0e-7_dp, 1.0e-7_dp, &
                               "Curve FD endpoint")
   end subroutine test_finite_difference_jacobian

   subroutine test_solver_defaults_reuse_and_reinitialization()
      !! Verify defaults, repeated solves, and object reinitialization.
      type(xf_callbacks) :: callbacks
      type(xf_callbacks) :: curve_callbacks
      type(hompack_result) :: first
      type(hompack_result) :: second
      type(nf_solver) :: solver
      type(hompack_status) :: status

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Default configuration initialize")
      call assert_real_close(solver%config%track_rtol, 0.5_dp*sqrt(solver%config%answer_rtol), &
                             zero, zero, "Default track_rtol is set at initialization")
      call assert_real_close(solver%config%sspar%hmax, one, zero, zero, &
                             "Default hmax is set at initialization")

      first = solver%solve([zero, zero])
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      second = solver%solve([zero, zero])
      call assert_status(first%status, HOMPACK_SUCCESS, "nf_solver.solve", "First reused solve")
      call assert_status(second%status, HOMPACK_SUCCESS, "nf_solver.solve", "Second reused solve")
      call assert_vector_close(second%x, first%x, 1.0e-10_dp, 1.0e-10_dp, &
                               "Repeated solve endpoint")
      call assert_true(solver%config%track_rtol > zero, "Default track_rtol is set")
      call assert_true(solver%config%track_atol >= zero, "Default track_atol is valid")
      call assert_true(solver%config%sspar%lideal > zero, "Default lideal is set")
      call assert_true(solver%config%sspar%rideal > zero, "Default rideal is set")
      call assert_true(solver%config%sspar%dideal > zero, "Default dideal is set")
      call assert_true(solver%config%sspar%hmin > zero, "Default hmin is set")
      call assert_true(solver%config%sspar%hmax > zero, "Default hmax is set")
      call assert_true(solver%config%sspar%bmin > zero, "Default bmin is set")
      call assert_true(solver%config%sspar%bmax > zero, "Default bmax is set")
      call assert_true(solver%config%sspar%p > zero, "Default p is set")

      curve_callbacks%rho => curve_rho
      curve_callbacks%rhojac => curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, curve_callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", "Solver reinitialize")
      call assert_integer_equal(solver%state%n, 1, "Reinitialized problem dimension")
      call assert_integer_equal(size(solver%state%a), 2, "Reinitialized parameter dimension")
      call assert_true(solver%initialized, "Solver remains initialized after reinitialization")
   end subroutine test_solver_defaults_reuse_and_reinitialization

   subroutine test_initialize_validation()
      !! Verify every public initialization validation branch.
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(nf_solver) :: solver
      type(hompack_status) :: status

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_NONE, callbacks, 1)
      call assert_input_error(status, "nf_solver.initialize", "`problem_type`", &
                              "Invalid problem type")

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 0)
      call assert_input_error(status, "nf_solver.initialize", "`n`", "Invalid problem dimension")

      callbacks%f => null()
      callbacks%fjac => linear_zero_fjac
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_input_error(status, "nf_solver.initialize", "Callback `f`", "Missing f")

      callbacks%f => linear_zero_f
      callbacks%fjac => null()
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Missing fjac is allowed")

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, dima=1)
      call assert_input_error(status, "nf_solver.initialize", "`dima` must not", &
                              "dima for a zero-finding problem")
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1, dima=1)
      call assert_input_error(status, "nf_solver.initialize", "`dima` must not", &
                              "dima for a fixed-point problem")

      callbacks%f => null()
      callbacks%fjac => null()
      callbacks%rho => null()
      callbacks%rhojac => curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_input_error(status, "nf_solver.initialize", "Callback `rho`", &
                              "Missing rho")

      callbacks%rho => curve_rho
      callbacks%rhojac => null()
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Missing rhojac is allowed")

      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1)
      call assert_input_error(status, "nf_solver.initialize", "`dima`", "Missing dima")

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=0)
      call assert_input_error(status, "nf_solver.initialize", "`dima`", "Invalid dima")

      call set_standard_f_callbacks(callbacks)
      config%max_steps = 0
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.max_steps`", &
                              "Invalid max steps")

      config = nf_config()
      config%answer_rtol = zero
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.answer_rtol`", &
                              "Invalid relative tolerance")

      config = nf_config()
      config%answer_atol = -1.0_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.answer_atol`", &
                              "Invalid absolute tolerance")

      config = nf_config()
      config%cursw = -1.0_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.cursw`", &
                              "Invalid curvature switch")

      config = nf_config()
      config%cursw = zero
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Zero curvature switch")

      config = nf_config()
      config%sspar%hmin = 1.0_dp
      config%sspar%hmax = 1.0e-3_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.sspar.hmin`", &
                              "Minimum step size above maximum")

      config = nf_config()
      config%sspar%bmin = 2.0_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.sspar.bmin`", &
                              "Step-size reduction factor above one")

      config = nf_config()
      config%sspar%bmax = 0.5_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.sspar.bmax`", &
                              "Step-size expansion factor below one")
   end subroutine test_initialize_validation

   subroutine test_solve_validation()
      !! Verify solve validation and rejection before callback execution.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(xf_callbacks) :: curve_callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      result = solver%solve([zero])
      call assert_input_error(result%status, "nf_solver.solve", "not been initialized", &
                              "Solve before initialize")
      call assert_true(.not. allocated(result%x), "Uninitialized solve has no result x")

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Solve-validation initialize")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, "nf_solver.solve", "Length of `x0`", &
                              "Wrong x0 length")
      call assert_true(.not. allocated(result%x), "Wrong-length x0 has no result x")
      result = solver%solve([zero], a=[zero])
      call assert_input_error(result%status, "nf_solver.solve", "must not be provided", &
                              "Parameter vector for zero finding")

      call reset_callback_probe(probe)
      curve_callbacks%rho => curve_rho
      curve_callbacks%rhojac => curve_rhojac
      curve_callbacks%data = c_loc(probe)
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, curve_callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Curve-validation initialize")

      result = solver%solve([parameter(1)])
      call assert_input_error(result%status, "nf_solver.solve", "must be provided", &
                              "Missing curve parameter")
      call assert_integer_equal(probe%f_calls, 0, "Missing parameter does not call rho")

      result = solver%solve([parameter(1)], a=[parameter(1)])
      call assert_input_error(result%status, "nf_solver.solve", "Length of parameter", &
                              "Wrong curve-parameter length")
      call assert_integer_equal(probe%f_calls, 0, &
                                "Wrong parameter length does not call rho")
      call assert_true(.not. allocated(result%x), "Invalid curve input has no result x")
   end subroutine test_solve_validation

   subroutine test_non_finite_validation()
      !! Verify that NaN and infinite inputs are rejected before any callback is called.
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status
      real(dp) :: bad(3)
      integer :: i, field

      bad = [ieee_value(zero, ieee_quiet_nan), ieee_value(zero, ieee_positive_inf), &
             ieee_value(zero, ieee_negative_inf)]

      call reset_callback_probe(probe)
      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      callbacks%data = c_loc(probe)

      do i = 1, size(bad)
         do field = 1, 6
            config = nf_config()
            select case (field)
            case (1)
               config%track_rtol = bad(i)
            case (2)
               config%track_atol = bad(i)
            case (3)
               config%answer_rtol = bad(i)
            case (4)
               config%answer_atol = bad(i)
            case (5)
               config%cursw = bad(i)
            case (6)
               config%sspar%p = bad(i)
            end select
            status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2, &
                                       config=config)
            call assert_input_error(status, "nf_solver.initialize", "must be finite", &
                                    "Non-finite config")
         end do

         status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2)
         call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                               "Non-finite input initialize")

         result = solver%solve([zero, bad(i)], a=[zero, zero])
         call assert_input_error(result%status, "nf_solver.solve", "elements of `x0`", &
                                 "Non-finite x0")

         result = solver%solve([zero, zero], a=[zero, bad(i)])
         call assert_input_error(result%status, "nf_solver.solve", "parameter vector `a`", &
                                 "Non-finite a")
      end do

      call assert_integer_equal(probe%f_calls, 0, "Non-finite input does not call rho")
   end subroutine test_non_finite_validation

   subroutine test_iteration_limit_restart()
      !! Verify continuation after an iteration-limit return.
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(hompack_result) :: partial
      type(hompack_result) :: final
      type(nf_solver) :: solver
      type(hompack_status) :: status

      call set_standard_f_callbacks(callbacks)
      config%max_steps = 1
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Iteration-limit initialize")

      partial = solver%solve([zero])
      call assert_status(partial%status, HOMPACK_ITER_LIMIT, "nf_solver.solve", &
                            "Iteration-limit solve")
      call assert_integer_equal(solver%last_code, HOMPACK_ITER_LIMIT, &
                                "Persisted iteration-limit status")
      call assert_true(partial%nfev > 0, "Partial solve evaluation count")
      call assert_true(partial%arc_length > zero, "Partial solve arc length")

      solver%config%max_steps = 100
      final = solver%restart()
      call assert_status(final%status, HOMPACK_SUCCESS, "nf_solver.restart", &
                            "Iteration-limit restart")
      call assert_vector_close(final%x, [1.0_dp], 1.0e-8_dp, 1.0e-8_dp, &
                               "Restarted endpoint")
      call assert_true(final%nfev >= partial%nfev, "Restarted evaluation count is cumulative")
      call assert_true(final%arc_length >= partial%arc_length, &
                       "Restarted arc length is cumulative")
      call assert_integer_equal(solver%last_code, HOMPACK_SUCCESS, &
                                "Persisted restart success")
   end subroutine test_iteration_limit_restart

   subroutine test_tolerance_increase_restart()
      !! Verify continuation after automatic tolerance adjustment.
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(hompack_result) :: partial
      type(hompack_result) :: final
      type(nf_solver) :: solver
      type(hompack_status) :: status

      call set_standard_f_callbacks(callbacks)
      config%max_steps = 1000
      config%track_rtol = 0.5_dp*eps64
      config%track_atol = 0.5_dp*eps64
      config%answer_rtol = 0.5_dp*eps64
      config%answer_atol = 0.5_dp*eps64
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Tolerance-increase initialize")

      partial = solver%solve([zero])
      call assert_status(partial%status, HOMPACK_TOL_INCREASED, "nf_solver.solve", &
                            "Tolerance-increase solve")
      call assert_true(partial%rtol_min > 0.5_dp*eps64, "Relative tolerance bound is reported")
      call assert_true(partial%atol_min >= 0.5_dp*eps64, "Absolute tolerance bound is reported")
      call assert_real_close(solver%config%track_rtol, 0.5_dp*eps64, zero, zero, &
                             "track_rtol is not modified")
      call assert_real_close(solver%config%answer_rtol, 0.5_dp*eps64, zero, zero, &
                             "answer_rtol is not modified")
      call assert_integer_equal(solver%last_code, HOMPACK_TOL_INCREASED, &
                                "Persisted tolerance-increase status")

      solver%config%track_rtol = 0.5e-4_dp
      solver%config%track_atol = 0.5e-4_dp
      solver%config%answer_rtol = 1.0e-10_dp
      solver%config%answer_atol = 1.0e-10_dp
      final = solver%restart()
      call assert_status(final%status, HOMPACK_SUCCESS, "nf_solver.restart", &
                            "Tolerance-increase restart")
      call assert_vector_close(final%x, [1.0_dp], 1.0e-10_dp, 1.0e-10_dp, &
                               "Tolerance-restarted endpoint")

      ! A new solve starts without the bounds of the previous one
      final = solver%solve([zero])
      call assert_status(final%status, HOMPACK_SUCCESS, "nf_solver.solve", &
                            "Solve after tolerance increase")
      call assert_real_close(final%rtol_min, zero, zero, zero, "Bound is cleared")
   end subroutine test_tolerance_increase_restart

   subroutine test_restart_rejection()
      !! Verify restart rejection for invalid solver lifecycle states.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: first, result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "not been initialized", &
                              "Restart before initialize")

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Restart-validation initialize")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart before solve")

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", &
                            "Restart-validation solve")
      first = result
      result = solver%solve([0.5_dp])
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Third solve")
      call assert_vector_close(result%x, first%x, zero, zero, "Repeated endpoint")
      call assert_integer_equal(result%nfev, first%nfev, "Repeated evaluation count")
      call assert_integer_equal(result%steps, first%steps, "Repeated step count")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after success")

      ! Reinitialization must discard the state of an unfinished solve
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, &
                                 config=nf_config(max_steps=1))
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_ITER_LIMIT, "nf_solver.solve", &
                            "Unfinished solve before reinitialization")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after reinitialization")
   end subroutine test_restart_rejection

   subroutine test_terminal_failures()
      !! Verify rank loss, Newton failure, and lost-curve terminal paths.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      callbacks%rho => rank_loss_rho
      callbacks%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Rank-loss initialize")
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_RANK_LOSS, "nf_solver.solve", "Rank loss")
      call assert_true(result%nfev > 0, "Rank-loss result records evaluations")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after rank loss")

      callbacks%rho => newton_failure_rho
      callbacks%rhojac => newton_failure_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Newton-failure initialize")
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_NEWTON_FAILED, "nf_solver.solve", &
                            "Newton failure")
      call assert_true(result%nfev > 0, "Newton-failure result records evaluations")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after Newton failure")

      callbacks%rho => lost_curve_rho
      callbacks%rhojac => lost_curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                            "Lost-curve initialize")
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_LOST_CURVE, "nf_solver.solve", "Lost curve")
      call assert_true(result%lambda < zero, "Lost-curve result has negative lambda")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after lost curve")
   end subroutine test_terminal_failures

   subroutine test_callback_errors()
      !! Verify that a nonzero error flag from any callback aborts the solve.
      integer :: i, j, ptype
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status
      character(len=80) :: label

      do i = 1, 7
         do j = 1, 2
            callbacks = xf_callbacks()
            n_f = 0
            n_jac = 0
            fail_f_at = 0
            fail_jac_at = 0
            select case (i)
            case (1)
               label = "f"
               fail_f_at = 2*j - 1
               callbacks%f => failing_f
               callbacks%fjac => failing_fjac
            case (2)
               label = "fjac"
               fail_jac_at = 2*j - 1
               callbacks%f => failing_f
               callbacks%fjac => failing_fjac
            case (3)
               label = "rho"
               fail_f_at = 2*j - 1
               callbacks%rho => failing_rho
               callbacks%rhojac => failing_rhojac
            case (4)
               label = "rhojac"
               fail_jac_at = j
               callbacks%rho => failing_rho
               callbacks%rhojac => failing_rhojac
            case (5)
               label = "fjac of fixed-point problem"
               fail_jac_at = 2*j - 1
               callbacks%f => failing_fix_f
               callbacks%fjac => failing_fix_fjac
            case (6)
               label = "f in finite-difference Jacobian"
               fail_f_at = 2*j
               callbacks%f => failing_f
            case (7)
               label = "rho in finite-difference Jacobian"
               fail_f_at = 2*j
               callbacks%rho => failing_rho
            end select
            ptype = HOMPACK_PROBLEM_ZERO_FIND
            if (i == 3 .or. i == 4 .or. i == 7) ptype = HOMPACK_PROBLEM_CURVE_TRACK
            if (i == 5) ptype = HOMPACK_PROBLEM_FIX_POINT
            write (label, "(a,a,i0)") trim(label), " failing at call ", fail_f_at + fail_jac_at

            if (ptype == HOMPACK_PROBLEM_CURVE_TRACK) then
               status = solver%initialize(ptype, callbacks, 1, dima=2)
            else
               status = solver%initialize(ptype, callbacks, 1)
            end if
            call assert_status(status, HOMPACK_SUCCESS, "nf_solver.initialize", &
                                  trim(label)//" initialize")

            if (ptype /= HOMPACK_PROBLEM_CURVE_TRACK) then
               result = solver%solve([zero])
            else
               result = solver%solve([zero], a=[zero, one])
            end if
            call assert_status(result%status, HOMPACK_CALLBACK_ERROR, "nf_solver.solve", &
                                  trim(label))
            call assert_true(result%nfev > 0, trim(label)//" records evaluations")
            if (i == 1 .or. i == 3 .or. i >= 6) then
               call assert_integer_equal(n_f, fail_f_at, trim(label)//": no call after the failure")
            else
               call assert_integer_equal(n_jac, fail_jac_at, trim(label)//": no call after the failure")
            end if
            result = solver%restart()
            call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                                    trim(label)//" restart")

            ! The same problem succeeds when the callbacks do not fail
            fail_f_at = 0
            fail_jac_at = 0
            if (ptype == HOMPACK_PROBLEM_CURVE_TRACK) then
               status = solver%initialize(ptype, callbacks, 1, dima=2)
            else
               status = solver%initialize(ptype, callbacks, 1)
            end if
            if (ptype /= HOMPACK_PROBLEM_CURVE_TRACK) then
               result = solver%solve([zero])
            else
               result = solver%solve([zero], a=[zero, one])
            end if
            call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", &
                                  trim(label)//" control solve")
         end do
      end do
   end subroutine test_callback_errors

   subroutine test_status_reporting()
      !! Verify message formatting and ok flags for every nf status class.
      integer :: code
      integer, parameter :: codes(*) = [HOMPACK_NONE, HOMPACK_SUCCESS, &
                                        HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
                                        HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, &
                                        HOMPACK_NEWTON_FAILED, HOMPACK_INPUT_ERROR, &
                                        HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, &
                                        HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, &
                                        HOMPACK_NONFINITE, HOMPACK_INACCURATE, 999]
      character(len=7), parameter :: levels(*) = [character(len=7) :: &
                                                  "INFO", "INFO", &
                                                  "WARNING", "WARNING", &
                                                  "ERROR", "ERROR", &
                                                  "ERROR", "ERROR", &
                                                  "ERROR", "ERROR", &
                                                  "ERROR", "WARNING", &
                                                  "ERROR", "WARNING", &
                                                  "ERROR"]
      type(hompack_status) :: status
      character(len=80) :: label

      ! One row per code, plus the row of unknown status. A code added to the library must
      ! also be added to 'codes' and 'levels'
      call assert_integer_equal(size(HOMPACK_STATUS_TABLE), size(codes), "Status table size")

      status%source = "test.status"
      status%text = "test detail"
      do code = 1, size(codes)
         status%code = codes(code)
         write (label, "(a,i0)") "Status code ", codes(code)
         if (codes(code) /= 999) then
            call assert_integer_equal(count(HOMPACK_STATUS_TABLE%code == codes(code)), 1, &
                                      trim(label)//" has exactly one table row")
         end if
         call assert_true(index(status%message(), "["//trim(levels(code))//",") == 1, &
                          trim(label)//" has the expected level")
         call assert_true(index(status%message(), "test.status") > 0, &
                          trim(label)//" includes source")
         call assert_true(index(status%message(), "test detail") > 0, &
                          trim(label)//" includes details")
         call assert_true(status%ok() .eqv. (codes(code) == HOMPACK_SUCCESS), &
                          trim(label)//" ok() agrees with success code")
      end do
   end subroutine test_status_reporting

   subroutine test_monitor()
      !! Verify the progress monitor callback.
      integer(c_int), target :: counter
      type(xf_callbacks) :: callbacks
      type(nf_config) :: config
      type(hompack_result) :: result, partial
      type(nf_solver) :: solver
      type(hompack_status) :: status

      ! Without a monitor, nothing is reported
      call reset_monitor()
      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "No monitor")
      call assert_integer_equal(n_mon, 0, "Monitor is optional")

      ! The monitor sees every step, with consistent progress data and user data
      call reset_monitor()
      counter = 0
      callbacks%monitor => recording_monitor
      callbacks%data = c_loc(counter)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.solve", "Monitored solve")
      call assert_true(n_mon > 0, "Monitor is called")
      call assert_integer_equal(int(counter), n_mon, "Monitor receives the user data")
      call assert_true(.not. bad_progress, "Monitor progress is consistent")
      call assert_true(last_nfev_seen <= result%nfev, "Monitor evaluation count")
      ! The last tracked step crosses lambda = 1, and the solution is then found by root-finding
      call assert_true(last_lambda_seen >= one, "Last monitored step reaches lambda = 1")

      ! A nonzero return stops the solve at the current point
      call reset_monitor()
      stop_mon_at = 2
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_STOPPED, "nf_solver.solve", "Stopped solve")
      call assert_integer_equal(n_mon, 2, "No monitor call after the stop")
      call assert_real_close(result%x(1), last_x_seen, zero, zero, "Stopped solve returns current x")
      call assert_real_close(result%lambda, last_lambda_seen, zero, zero, &
                             "Stopped solve returns current lambda")
      call assert_true(.not. result%status%ok(), "Stopped solve is not ok")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", "Stopped restart")

      ! Step numbering is cumulative across restarts
      call reset_monitor()
      config%max_steps = 1
      callbacks%data = c_null_ptr
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      partial = solver%solve([zero])
      call assert_status(partial%status, HOMPACK_ITER_LIMIT, "nf_solver.solve", "Limited solve")
      call assert_integer_equal(n_mon, 1, "One step before the iteration limit")
      solver%config%max_steps = 100
      result = solver%restart()
      call assert_status(result%status, HOMPACK_SUCCESS, "nf_solver.restart", "Monitored restart")
      call assert_true(n_mon > 1, "Monitor continues after restart")
      call assert_true(.not. bad_progress, "Step numbers continue across restart")
   end subroutine test_monitor

   subroutine test_nonfinite_callbacks()
      !! Verify the handling of non-finite values returned by the callbacks.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(nf_solver) :: solver
      type(hompack_status) :: status

      ! At the initial point, a non-finite value cannot be avoided and is reported at once
      callbacks%f => nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "nf_solver.solve", &
                            "NaN at the initial point")
      call assert_integer_equal(result%nfev, 3, "NaN at the initial point is detected at once")
      call assert_integer_equal(result%njev, 0, "No Jacobian callback is evaluated")
      call assert_integer_equal(result%steps, 0, "No step is taken from a NaN initial point")

      ! Along the curve, the step is reduced, and the last point is where f is still defined
      callbacks%f => cubic_nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "nf_solver.solve", &
                            "NaN along the curve")
      call assert_true(result%x(1) <= 0.3_dp .and. result%steps > 0, &
                       "NaN along the curve stops at the last defined point")
   end subroutine test_nonfinite_callbacks

end program test_nf
