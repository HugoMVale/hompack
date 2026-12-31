program test_qf
!! Test suite for augmented-Jacobian object-interface [[hompack_qf]] functionality.
!!
!! What belongs to all solvers (life cycle, argument validation, problem types, monitor) is
!! tested by the common conformance suite; this program covers only what is specific to `qf`.

   use:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   use iso_c_binding, only: c_int, c_loc, c_null_ptr
   use hompack_kinds, only: dp, eps64
   use hompack
   use test_assertions
   use test_callbacks
   use test_conformance
   use test_status_assertions
   use test_problems
   implicit none

   call test_conformance_suite()
   call test_zero_find()
   call test_fixed_point()
   call test_curve_tracking()
   call test_reference_solutions()
   call test_finite_difference_jacobian()
   call test_jacobian_rebuild()
   call test_solver_defaults_reuse_and_reinitialization()
   call test_initialize_validation()
   call test_iteration_limit_restart()
   call test_tolerance_increase_restart()
   call test_small_step_size()
   call test_points_on_curve()
   call test_restart_rejection()
   call test_terminal_failures()
   call test_callback_errors()
   call test_monitor()
   call test_nonfinite_callbacks()

   write (*, "(a)") "All qf object-interface tests passed."

contains

   subroutine test_conformance_suite()
      !! The behavior shared with the other solvers.
      type(qf_solver) :: solver

      call run_conformance(solver, initialize_qf)
   end subroutine test_conformance_suite

   subroutine initialize_qf(solver, problem_type, callbacks, n, dima, status)
      class(hompack_solver_base), intent(inout) :: solver
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: n
      integer, intent(in), optional :: dima
      type(hompack_status), intent(out) :: status

      select type (solver)
      type is (qf_solver)
         status = solver%initialize(problem_type, callbacks, n, dima=dima)
      end select
   end subroutine initialize_qf

   subroutine test_zero_find()
      !! Verify zero finding with Brown's multidimensional function.
      integer :: i
      real(dp) :: residual(5)
      integer :: ierr
      type(xf_callbacks) :: callbacks
      type(qf_config) :: config
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      config%sspar%hmax = 0.9_dp

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5, config=config)
      call assert_status(status, HOMPACK_SUCCESS, "qf_solver.initialize", "Brown initialize")

      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Brown solve")
      call assert_integer_equal(size(result%x), 5, "Brown result dimension")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, "Brown result lambda")
      call assert_vector_close(result%x, [(one, i=1, 5)], 1.0e-8_dp, 1.0e-8_dp, &
                               "Brown solution")
      call brown_f(size(result%x), result%x, residual, ierr, callbacks%data)
      call assert_vector_norm_close(residual, zero, 2.0e-8_dp, zero, "Brown residual")
      call assert_true(result%arc_length > zero, "Brown arc length is positive")
      call assert_real_close(solver%config%sspar%hmax, 0.9_dp, zero, zero, &
                             "Custom step parameter preserved")
   end subroutine test_zero_find

   subroutine test_fixed_point()
      !! Verify the scalar fixed-point problem through the object interface.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => fixed_point_f
      callbacks%fjac => fixed_point_fjac

      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "qf_solver.initialize", &
                         "Fixed-point initialize")

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Fixed-point solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-9_dp, 1.0e-9_dp, &
                               "Fixed-point solution")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, "Fixed-point result lambda")
   end subroutine test_fixed_point

   subroutine test_curve_tracking()
      !! Verify general curve tracking and callback-data forwarding.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      call reset_callback_probe(probe)
      probe%scale = 1.5_dp
      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      callbacks%data = c_loc(probe)

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "qf_solver.initialize", &
                         "Curve-tracking initialize")

      result = solver%solve([parameter(1)], a=parameter)
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", &
                         "Curve-tracking solve")
      call assert_vector_close(result%x, [parameter(1) + probe%scale*parameter(2)], &
                               1.0e-9_dp, 1.0e-9_dp, "Curve-tracking endpoint")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, &
                             "Curve-tracking result lambda")
      call assert_true(probe%f_calls > 0, "Curve callback received user data")
      call assert_integer_equal(int(probe%jac_calls), result%njev, &
                                "Every Jacobian evaluation is counted")
      call assert_integer_equal(int(probe%f_calls), result%nfev, &
                                "Every function evaluation is counted")
   end subroutine test_curve_tracking

   subroutine test_reference_solutions()
      !! Compare with `FIXPQF` of HOMPACK90, with `track_rtol=track_atol=0.5e-4`,
      !! `answer_rtol=answer_atol=1e-10` and the starting point at the origin.
      integer :: i
      type(xf_callbacks) :: callbacks
      type(qf_config) :: config

      config%track_rtol = 0.5e-4_dp
      config%track_atol = 0.5e-4_dp

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      call check_reference(HOMPACK_PROBLEM_ZERO_FIND, callbacks, config, 8, &
                           1.8206454_dp, [(one, i=1, 2)], "Brown n=2")
      call check_reference(HOMPACK_PROBLEM_ZERO_FIND, callbacks, config, 6, &
                           2.6926873_dp, [(one, i=1, 5)], "Brown n=5")

      callbacks%f => watson_f
      callbacks%fjac => watson_fjac
      call check_reference(HOMPACK_PROBLEM_FIX_POINT, callbacks, config, 36, 5.0773908_dp, &
                           [0.3747275611_dp, 2.5266755933_dp, 0.4325483120_dp], "Watson n=3")
   end subroutine test_reference_solutions

   subroutine check_reference(problem_type, callbacks, config, njev, arc_length, x, message)
      !! Solve from the origin, and compare with the reference values.
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      type(qf_config), intent(in) :: config
      integer, intent(in) :: njev
      real(dp), intent(in) :: arc_length
      real(dp), intent(in) :: x(:)
      character(len=*), intent(in) :: message

      integer :: i
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      status = solver%initialize(problem_type, callbacks, size(x), config=config)
      result = solver%solve([(zero, i=1, size(x))])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", message)
      call assert_integer_equal(result%njev, njev, message//" Jacobian evaluations")
      call assert_true(result%nfev >= result%njev, message//" function evaluations")
      call assert_real_close(result%arc_length, arc_length, 1.0e-6_dp, zero, &
                             message//" arc length")
      call assert_vector_close(result%x, x, 1.0e-8_dp, 1.0e-8_dp, message//" solution")
   end subroutine check_reference

   subroutine test_finite_difference_jacobian()
      !! Verify solves without Jacobian callbacks, for every problem type.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      integer :: i
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => brown_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5)
      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Brown FD solve")
      call assert_vector_close(result%x, [(one, i=1, 5)], 1.0e-7_dp, 1.0e-7_dp, &
                               "Brown FD solution")
      call assert_integer_equal(result%njev, 0, "Finite differences are not Jacobian evaluations")
      call assert_true(result%nfev > 5*result%steps, "Finite differences are function evaluations")

      callbacks%f => fixed_point_f
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", &
                         "Fixed-point FD solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-8_dp, 1.0e-8_dp, &
                               "Fixed-point FD solution")

      callbacks = xf_callbacks()
      callbacks%rho => curve_rho
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      result = solver%solve([parameter(1)], a=parameter)
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Curve FD solve")
      call assert_vector_close(result%x, [parameter(1) + parameter(2)], 1.0e-7_dp, &
                               1.0e-7_dp, "Curve FD endpoint")
   end subroutine test_finite_difference_jacobian

   subroutine test_jacobian_rebuild()
      !! On a difficult curve, steps fail and are retried from a new Jacobian.
      integer, parameter :: n = 4
      real(dp) :: image(n)
      integer :: i, ierr
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => watson_f
      callbacks%fjac => watson_fjac
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n)
      result = solver%solve([(zero, i=1, n)])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Watson solve")
      call watson_f(n, result%x, image, ierr, c_null_ptr)
      call assert_vector_close(image, result%x, 1.0e-8_dp, 1.0e-8_dp, "Watson residual")
      ! Without failures, there is one evaluation per step, and one for the first tangent
      call assert_true(result%nfev > result%steps + 1, "Watson needs new Jacobians")
   end subroutine test_jacobian_rebuild

   subroutine test_solver_defaults_reuse_and_reinitialization()
      !! Verify defaults, repeated solves, and object reinitialization.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: first
      type(hompack_result) :: second
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      call assert_status(status, HOMPACK_SUCCESS, "qf_solver.initialize", &
                         "Default configuration initialize")
      call assert_real_close(solver%config%track_rtol, 0.5_dp*sqrt(solver%config%answer_rtol), &
                             zero, zero, "Default track_rtol is set at initialization")
      call assert_true(solver%config%sspar%hmin > zero, "Default hmin is set")
      call assert_real_close(solver%config%sspar%hmax, one, zero, zero, "Default hmax")
      call assert_real_close(solver%config%sspar%bmin, 0.1_dp, zero, zero, "Default bmin")
      call assert_real_close(solver%config%sspar%bmax, 7.0_dp, zero, zero, "Default bmax")

      first = solver%solve([zero, zero])
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      second = solver%solve([zero, zero])
      call assert_status(first%status, HOMPACK_SUCCESS, "qf_solver.solve", "First solve")
      call assert_status(second%status, HOMPACK_SUCCESS, "qf_solver.solve", "Second solve")
      call assert_vector_close(second%x, first%x, zero, zero, "Repeated solve endpoint")
      call assert_integer_equal(second%nfev, first%nfev, "Repeated solve evaluations")

      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "qf_solver.initialize", "Reinitialize")
      call assert_integer_equal(solver%state%n, 1, "Reinitialized problem dimension")
      call assert_integer_equal(size(solver%state%a), 2, "Reinitialized parameter dimension")
   end subroutine test_solver_defaults_reuse_and_reinitialization

   subroutine test_initialize_validation()
      !! Verify the validation of the configuration.
      type(xf_callbacks) :: callbacks
      type(qf_config) :: config
      real(dp) :: bad(2)
      integer :: i, field

      callbacks%f => linear_zero_f

      config%max_steps = 0
      call check_config_rejected(callbacks, config, "`config.max_steps`", "Invalid max steps")

      config%answer_rtol = zero
      call check_config_rejected(callbacks, config, "`config.answer_rtol`", "Invalid relative tolerance")

      bad = [ieee_value(zero, ieee_quiet_nan), ieee_value(zero, ieee_positive_inf)]
      do i = 1, size(bad)
         do field = 1, 4
            select case (field)
            case (1)
               config%sspar%hmin = bad(i)
            case (2)
               config%sspar%hmax = bad(i)
            case (3)
               config%sspar%bmin = bad(i)
            case (4)
               config%sspar%bmax = bad(i)
            end select
            call check_config_rejected(callbacks, config, "must be finite", "Non-finite step parameter")
         end do
      end do

      config%sspar%hmin = one
      config%sspar%hmax = 1.0e-3_dp
      call check_config_rejected(callbacks, config, "`config.sspar.hmin`", "Minimum step size above maximum")

      config%sspar%bmin = 2.0_dp
      call check_config_rejected(callbacks, config, "`config.sspar.bmin`", "Reduction factor above one")

      config%sspar%bmax = 0.5_dp
      call check_config_rejected(callbacks, config, "`config.sspar.bmax`", "Expansion factor below one")
   end subroutine test_initialize_validation

   subroutine check_config_rejected(callbacks, config, detail, message)
      !! Verify that `config` is rejected, and restore the default configuration.
      type(xf_callbacks), intent(in) :: callbacks
      type(qf_config), intent(inout) :: config
      character(len=*), intent(in) :: detail, message

      type(qf_solver) :: solver
      type(hompack_status) :: status

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "qf_solver.initialize", detail, message)
      config = qf_config()
   end subroutine check_config_rejected

   subroutine test_iteration_limit_restart()
      !! A solve interrupted by the step limit and restarted is the same as a single solve.
      integer, parameter :: n = 3
      integer :: i, restarts
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: reference
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => watson_f
      callbacks%fjac => watson_fjac
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n)
      reference = solver%solve([(zero, i=1, n)])

      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n, &
                                 config=qf_config(max_steps=4))
      result = solver%solve([(zero, i=1, n)])
      call assert_status(result%status, HOMPACK_ITER_LIMIT, "qf_solver.solve", "Limited solve")

      do restarts = 1, 100
         result = solver%restart()
         if (result%status%code /= HOMPACK_ITER_LIMIT) exit
      end do
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.restart", "Restart")
      call assert_true(restarts > 1, "Several restarts were needed")
      call assert_integer_equal(result%nfev, reference%nfev, "Restarted evaluations")
      call assert_integer_equal(result%steps, reference%steps, "Restarted steps")
      call assert_vector_close(result%x, reference%x, zero, zero, "Restarted endpoint")
   end subroutine test_iteration_limit_restart

   subroutine test_tolerance_increase_restart()
      !! Verify continuation after automatic tolerance adjustment.
      type(xf_callbacks) :: callbacks
      type(qf_config) :: config
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
      config%track_rtol = 0.5_dp*eps64
      config%track_atol = 0.5_dp*eps64
      config%answer_rtol = 0.5_dp*eps64
      config%answer_atol = 0.5_dp*eps64
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_TOL_INCREASED, "qf_solver.solve", &
                         "Tolerance-increase solve")
      call assert_true(result%rtol_min > 0.5_dp*eps64, "Relative tolerance bound is reported")
      call assert_true(result%atol_min >= 0.5_dp*eps64, "Absolute tolerance bound is reported")
      call assert_real_close(solver%config%track_rtol, 0.5_dp*eps64, zero, zero, &
                             "track_rtol is not modified")
      call assert_real_close(solver%config%answer_rtol, 0.5_dp*eps64, zero, zero, &
                             "answer_rtol is not modified")

      solver%config%track_rtol = 0.5e-4_dp
      solver%config%track_atol = 0.5e-4_dp
      solver%config%answer_rtol = 1.0e-10_dp
      solver%config%answer_atol = 1.0e-10_dp
      result = solver%restart()
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.restart", &
                         "Tolerance-increase restart")
      call assert_vector_close(result%x, [one], 1.0e-10_dp, 1.0e-10_dp, &
                               "Tolerance-restarted endpoint")

      ! A new solve starts without the bounds of the previous one
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", &
                         "Solve after tolerance increase")
      call assert_real_close(result%rtol_min, zero, zero, zero, "Bound is cleared")
   end subroutine test_tolerance_increase_restart

   subroutine test_small_step_size()
      !! A step size that is too small is not a reason to increase the tolerances.
      type(xf_callbacks) :: callbacks
      type(qf_config) :: config
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
      config%sspar%hmin = 0.1_dp*eps64
      config%sspar%hmax = 0.1_dp*eps64
      config%max_steps = 5
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_ITER_LIMIT, "qf_solver.solve", &
                         "Small step size")
      call assert_integer_equal(result%steps, 5, "Small step size steps")
      call assert_real_close(result%rtol_min, zero, zero, zero, "rtol_min is not raised")
      call assert_real_close(result%atol_min, zero, zero, zero, "atol_min is not raised")
   end subroutine test_small_step_size

   subroutine test_points_on_curve()
      !! A short quasi-Newton correction, from a poor approximation of the Jacobian, does not
      !! mean that the point is on the curve, or on the same part of it.
      integer, parameter :: n = 8
      integer :: i
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => diodes_f
      callbacks%monitor => diodes_monitor
      largest_residual = zero
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Diodes")
      call assert_true(largest_residual < 5.0e-2_dp, "Points of the curve")

      ! If the corrector may move far from the prediction, it returns to a previous part of
      ! the curve, which is then followed backwards
      callbacks = xf_callbacks()
      callbacks%f => watson_f
      callbacks%fjac => watson_fjac
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n)
      result = solver%solve([(zero, i=1, n)])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Watson n=8")
   end subroutine test_points_on_curve

   subroutine test_restart_rejection()
      !! Verify restart rejection for invalid solver lifecycle states.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: first, result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      result = solver%restart()
      call assert_input_error(result%status, "qf_solver.restart", "not been initialized", &
                              "Restart before initialize")

      callbacks%f => linear_zero_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%restart()
      call assert_input_error(result%status, "qf_solver.restart", "only allowed", &
                              "Restart before solve")

      first = solver%solve([zero])
      result = solver%solve([0.5_dp])
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Third solve")
      call assert_vector_close(result%x, first%x, zero, zero, "Repeated endpoint")
      call assert_integer_equal(result%nfev, first%nfev, "Repeated evaluation count")
      call assert_integer_equal(result%steps, first%steps, "Repeated step count")
      result = solver%restart()
      call assert_input_error(result%status, "qf_solver.restart", "only allowed", &
                              "Restart after success")
   end subroutine test_restart_rejection

   subroutine test_terminal_failures()
      !! Verify rank loss, failure to converge, and lost-curve terminal paths.
      type(xf_callbacks) :: callbacks

      callbacks%rho => rank_loss_rho
      callbacks%rhojac => rank_loss_rhojac
      call check_failure(callbacks, HOMPACK_RANK_LOSS, "Rank loss")

      callbacks%rho => newton_failure_rho
      callbacks%rhojac => constant_rhojac
      call check_failure(callbacks, HOMPACK_NEWTON_FAILED, "Failure to converge")

      callbacks%rho => lost_curve_rho
      callbacks%rhojac => lost_curve_rhojac
      call check_failure(callbacks, HOMPACK_LOST_CURVE, "Lost curve")
   end subroutine test_terminal_failures

   subroutine check_failure(callbacks, code, message)
      !! Verify that a scalar curve-tracking problem ends with `code` and cannot continue.
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: code
      character(len=*), intent(in) :: message

      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, code, "qf_solver.solve", message)
      call assert_true(result%nfev > 0, message//" records evaluations")
      result = solver%restart()
      call assert_input_error(result%status, "qf_solver.restart", "only allowed", &
                              message//" restart")
   end subroutine check_failure

   subroutine test_callback_errors()
      !! Verify that a nonzero error flag from any call of any callback aborts the solve.
      type(xf_callbacks) :: callbacks

      callbacks%f => failing_f
      callbacks%fjac => failing_fjac
      call check_each_call(HOMPACK_PROBLEM_ZERO_FIND, callbacks, .false., "f")
      call check_each_call(HOMPACK_PROBLEM_ZERO_FIND, callbacks, .true., "fjac")

      callbacks%fjac => null()
      call check_each_call(HOMPACK_PROBLEM_ZERO_FIND, callbacks, .false., &
                           "f in finite-difference Jacobian")

      callbacks%rho => failing_rho
      callbacks%rhojac => failing_rhojac
      call check_each_call(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, .false., "rho")
      call check_each_call(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, .true., "rhojac")
   end subroutine test_callback_errors

   subroutine check_each_call(problem_type, callbacks, jacobian, message)
      !! Make every call of the function, or of the Jacobian, fail in turn.
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      logical, intent(in) :: jacobian
      character(len=*), intent(in) :: message

      integer :: call_at, calls
      type(hompack_result) :: result

      ! Count the calls of a successful solve
      result = solve_failing_at(problem_type, callbacks, jacobian, 0)
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", &
                         message//" control solve")
      calls = merge(n_jac, n_f, jacobian)
      call assert_true(calls > 1, message//" is called")

      do call_at = 1, calls
         result = solve_failing_at(problem_type, callbacks, jacobian, call_at)
         call assert_status(result%status, HOMPACK_CALLBACK_ERROR, "qf_solver.solve", message)
         call assert_integer_equal(merge(n_jac, n_f, jacobian), call_at, &
                                   message//": no call after the failure")
      end do
      fail_f_at = 0
      fail_jac_at = 0
   end subroutine check_each_call

   function solve_failing_at(problem_type, callbacks, jacobian, call_at) result(result)
      !! Solve a scalar problem with the failure set at call `call_at`.
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      logical, intent(in) :: jacobian
      integer, intent(in) :: call_at
      type(hompack_result) :: result

      type(qf_solver) :: solver
      type(hompack_status) :: status

      n_f = 0
      n_jac = 0
      fail_f_at = merge(0, call_at, jacobian)
      fail_jac_at = merge(call_at, 0, jacobian)
      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         status = solver%initialize(problem_type, callbacks, 1, dima=2)
         result = solver%solve([zero], a=[zero, one])
      else
         status = solver%initialize(problem_type, callbacks, 1)
         result = solver%solve([zero])
      end if
   end function solve_failing_at

   subroutine test_monitor()
      !! Verify the progress monitor callback.
      integer(c_int), target :: counter
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      call reset_monitor()
      counter = 0
      callbacks%f => linear_zero_f
      callbacks%monitor => recording_monitor
      callbacks%data = c_loc(counter)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "qf_solver.solve", "Monitored solve")
      call assert_integer_equal(n_mon, result%steps, "Monitor is called at every step")
      call assert_integer_equal(int(counter), n_mon, "Monitor receives the user data")
      call assert_true(.not. bad_progress, "Monitor progress is consistent")

      call reset_monitor()
      stop_mon_at = 2
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_STOPPED, "qf_solver.solve", "Stopped solve")
      call assert_integer_equal(n_mon, 2, "No monitor call after the stop")
      call assert_real_close(result%x(1), last_x_seen, zero, zero, &
                             "Stopped solve returns current x")
   end subroutine test_monitor

   subroutine test_nonfinite_callbacks()
      !! Verify the handling of non-finite values returned by the callbacks.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(qf_solver) :: solver
      type(hompack_status) :: status

      ! At the initial point, a non-finite value cannot be avoided and is reported at once
      callbacks%f => nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "qf_solver.solve", &
                         "NaN at the initial point")
      call assert_integer_equal(result%nfev, 3, "NaN at the initial point is detected at once")
      call assert_integer_equal(result%njev, 0, "No Jacobian callback is evaluated")
      call assert_integer_equal(result%steps, 0, "No step is taken from a NaN initial point")

      ! Along the curve, the step is reduced, and the last point is where f is still defined
      callbacks%f => cubic_nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "qf_solver.solve", &
                         "NaN along the curve")
      call assert_true(result%x(1) <= 0.3_dp .and. result%steps > 0, &
                       "NaN along the curve stops at the last defined point")
   end subroutine test_nonfinite_callbacks

end program test_qf
