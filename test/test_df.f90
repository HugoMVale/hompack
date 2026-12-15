module test_df_callbacks
!! Callbacks that provoke failures of the `df` solver. They live in a module because
!! passing procedures contained in a program would need an executable stack.

   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, one
   use test_problems, only: linear_zero_f
   implicit none
   private

   public :: failing_at_restart_f, jumping_rhoa, failing_rhoa, nan_rhoa

contains

   subroutine failing_at_restart_f(n, x, v, ierr, data)
      !! Fail when `f` is called beyond the first half of the curve, where the Jacobian
      !! callback makes it unnecessary for anything but the restart.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call linear_zero_f(n, x, v, ierr, data)
      if (x(1) > 0.99_dp) ierr = 1
   end subroutine failing_at_restart_f

   subroutine jumping_rhoa(n, dima, a, lambda, x, ierr, data)
      !! Return a parameter vector far from the current one.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(inout) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      a = a + 2*(one + abs(a))
      ierr = 0
   end subroutine jumping_rhoa

   subroutine failing_rhoa(n, dima, a, lambda, x, ierr, data)
      !! Return a nonzero error flag.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(inout) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      ierr = 1
   end subroutine failing_rhoa

   subroutine nan_rhoa(n, dima, a, lambda, x, ierr, data)
      !! Return a non-finite parameter vector.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(inout) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      a = ieee_value(one, ieee_quiet_nan)
      ierr = 0
   end subroutine nan_rhoa

end module test_df_callbacks

program test_df
!! Test suite for the `df` solver, [[hompack_df]].

   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   use iso_c_binding, only: c_int, c_loc, c_null_ptr
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack
   use test_assertions
   use test_callbacks
   use test_df_callbacks
   use test_problems
   use test_status_assertions
   implicit none

   call test_zero_find()
   call test_fixed_point()
   call test_curve_tracking()
   call test_parameter_update()
   call test_finite_difference_jacobian()
   call test_initialize_validation()
   call test_solve_validation()
   call test_iteration_limit_restart()
   call test_tolerance_increase_restart()
   call test_reuse_and_restart_rejection()
   call test_terminal_failures()
   call test_callback_errors()
   call test_monitor()
   call test_nonfinite_callbacks()

   write (*, "(a)") "All df object-interface tests passed."

contains

   subroutine test_zero_find()
      !! Verify zero finding with Brown's function.
      integer :: i
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status
      real(dp) :: residual(5)
      integer :: ierr

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5)
      call assert_status(status, HOMPACK_SUCCESS, "df_solver.initialize", "Brown initialize")
      call assert_real_close(solver%config%track_tol, 0.5_dp*sqrt(solver%config%answer_tol), &
                             zero, zero, "Default track_tol is set at initialization")

      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Brown solve")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, "Brown lambda")
      call assert_vector_close(result%x, [(one, i=1, 5)], 1.0e-9_dp, 1.0e-9_dp, &
                               "Brown solution")
      call brown_f(5, result%x, residual, ierr, c_null_ptr)
      call assert_vector_norm_close(residual, zero, 1.0e-9_dp, zero, "Brown residual")
      ! The same counts as the original Fortran 77 code
      call assert_integer_equal(result%njev, 81, "Brown Jacobian evaluation count")
      call assert_integer_equal(result%nfev, 82, "Brown function evaluation count")
      call assert_real_close(result%arc_length, 2.71143667_dp, 1.0e-8_dp, zero, &
                             "Brown arc length")
      call assert_true(result%steps > 0 .and. result%steps < result%njev, "Brown step count")
   end subroutine test_zero_find

   subroutine test_fixed_point()
      !! Verify the scalar fixed-point problem.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => fixed_point_f
      callbacks%fjac => fixed_point_fjac
      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      call assert_status(status, HOMPACK_SUCCESS, "df_solver.initialize", &
                         "Fixed-point initialize")
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", &
                         "Fixed-point solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-9_dp, 1.0e-9_dp, &
                               "Fixed-point solution")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, "Fixed-point lambda")
   end subroutine test_fixed_point

   subroutine test_curve_tracking()
      !! Verify general curve tracking and callback-data forwarding.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      call reset_callback_probe(probe)
      probe%scale = 1.5_dp
      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      callbacks%data = c_loc(probe)

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_status(status, HOMPACK_SUCCESS, "df_solver.initialize", "Curve initialize")
      result = solver%solve([parameter(1)], a=parameter)
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Curve solve")
      call assert_vector_close(result%x, [parameter(1) + probe%scale*parameter(2)], &
                               1.0e-9_dp, 1.0e-9_dp, "Curve endpoint")
      call assert_real_close(result%lambda, one, 1.0e-10_dp, zero, "Curve lambda")
      call assert_true(probe%jac_calls > 0, "Curve Jacobian received user data")
   end subroutine test_curve_tracking

   subroutine test_parameter_update()
      !! Verify the restarts of a long curve, with and without the `rhoa` callback.
      real(dp), parameter :: x0(2) = [0.2_dp, -0.3_dp]
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(df_config) :: config
      type(hompack_result) :: fixed_a, updated_a
      type(df_solver) :: solver
      type(hompack_status) :: status
      real(dp) :: error_fixed, error_updated

      call reset_callback_probe(probe)
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      callbacks%data = c_loc(probe)
      config%answer_tol = 1.0e-10_dp

      ! Without 'rhoa', the error made along the curve remains in the solution
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2, &
                                 config=config)
      call assert_status(status, HOMPACK_SUCCESS, "df_solver.initialize", "Fixed a initialize")
      fixed_a = solver%solve(x0, a=x0)
      call assert_status(fixed_a%status, HOMPACK_SUCCESS, "df_solver.solve", "Fixed a solve")
      call assert_true(fixed_a%arc_length > 3*7*sqrt(3.0_dp), &
                       "The curve is long enough to be restarted several times")
      call assert_vector_close(solver%state%a, x0, zero, zero, "a is unchanged without rhoa")
      call assert_real_close(solver%config%track_tol, 0.005_dp*sqrt(config%answer_tol), 1.0e-14_dp, &
                             zero, "Default track_tol without rhoa")
      error_fixed = norm2(blend_residual(fixed_a%x))

      ! With 'rhoa', each restart removes the error made until then
      callbacks%rhoa => blend_rhoa
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2, &
                                 config=config)
      updated_a = solver%solve(x0, a=x0)
      call assert_status(updated_a%status, HOMPACK_SUCCESS, "df_solver.solve", "New a solve")
      call assert_real_close(solver%config%track_tol, 0.5_dp*sqrt(config%answer_tol), 1.0e-14_dp, &
                             zero, "Default track_tol with rhoa")
      call assert_true(updated_a%njev < fixed_a%njev, "rhoa saves evaluations")
      call assert_true(probe%f_calls >= 4, "rhoa is called at each restart")
      call assert_true(any(solver%state%a /= x0), "rhoa updates a")
      error_updated = norm2(blend_residual(updated_a%x))

      call assert_true(error_updated < 1.0e-8_dp, "Accuracy with rhoa")
      call assert_true(error_fixed > 100*error_updated, "Accuracy without rhoa")
   end subroutine test_parameter_update

   function blend_residual(x) result(v)
      !! Residual of the function solved by [[blend_rho]] at `lambda = 1`.
      real(dp), intent(in) :: x(:)
      real(dp) :: v(size(x))

      v = x - 0.5_dp*sin(x) - blend_target
   end function blend_residual

   subroutine test_finite_difference_jacobian()
      !! Verify solves without Jacobian callbacks.
      integer :: i
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => brown_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5)
      result = solver%solve([(zero, i=1, 5)])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Brown FD solve")
      call assert_vector_close(result%x, [(one, i=1, 5)], 1.0e-7_dp, 1.0e-7_dp, &
                               "Brown FD solution")

      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhoa => blend_rhoa
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2)
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Curve FD solve")
      call assert_vector_norm_close(blend_residual(result%x), zero, 1.0e-7_dp, zero, &
                                    "Curve FD residual")
   end subroutine test_finite_difference_jacobian

   subroutine test_initialize_validation()
      !! Verify that invalid input of `initialize` is rejected.
      type(xf_callbacks) :: callbacks
      type(df_config) :: config
      type(df_solver) :: solver
      type(hompack_status) :: status
      real(dp) :: bad(2)
      integer :: i, field

      callbacks%f => linear_zero_f

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 0)
      call assert_input_error(status, "df_solver.initialize", "`n`", "Zero dimension")
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_input_error(status, "df_solver.initialize", "rho", "Missing rho")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, dima=1)
      call assert_input_error(status, "df_solver.initialize", "`dima` must not", &
                              "dima for a zero-finding problem")

      ! A failed allocation can leave the workspace incomplete
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      deallocate (solver%state%workspace%tau)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      call assert_status(status, HOMPACK_SUCCESS, "df_solver.initialize", &
                         "Reinitialization of an incomplete workspace")

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, &
                                 config=df_config(max_steps=0))
      call assert_input_error(status, "df_solver.initialize", "max_steps", "No steps")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, &
                                 config=df_config(answer_tol=zero))
      call assert_input_error(status, "df_solver.initialize", "answer_tol", "Zero answer_tol")

      bad = [ieee_value(zero, ieee_quiet_nan), ieee_value(zero, ieee_positive_inf)]
      do i = 1, size(bad)
         do field = 1, 2
            config = df_config()
            select case (field)
            case (1)
               config%track_tol = bad(i)
            case (2)
               config%answer_tol = bad(i)
            end select
            status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
            call assert_input_error(status, "df_solver.initialize", "must be finite", &
                                    "Non-finite config")
         end do
      end do
   end subroutine test_initialize_validation

   subroutine test_solve_validation()
      !! Verify that invalid input of `solve` is rejected.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      result = solver%solve([zero])
      call assert_input_error(result%status, "df_solver.solve", "not been initialized", &
                              "Solve before initialize")

      callbacks%f => linear_zero_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%solve([zero])
      call assert_input_error(result%status, "df_solver.solve", "x0", "Wrong x0 length")
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_input_error(result%status, "df_solver.solve", "`a`", "Unexpected a")
   end subroutine test_solve_validation

   subroutine test_iteration_limit_restart()
      !! Verify that a solve continued after iteration limits equals an uninterrupted one.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: whole, parts
      type(df_solver) :: solver
      type(hompack_status) :: status
      integer :: i, restarts

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5)
      whole = solver%solve([(zero, i=1, 5)])

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5, &
                                 config=df_config(max_steps=1))
      parts = solver%solve([(zero, i=1, 5)])
      call assert_status(parts%status, HOMPACK_ITER_LIMIT, "df_solver.solve", "First part")
      do restarts = 1, 100
         parts = solver%restart()
         if (parts%status%code /= HOMPACK_ITER_LIMIT) exit
      end do
      call assert_status(parts%status, HOMPACK_SUCCESS, "df_solver.restart", "Last part")
      call assert_true(restarts > 30, "The solve needs many restarts")
      call assert_vector_close(parts%x, whole%x, zero, zero, "Same solution")
      call assert_real_close(parts%arc_length, whole%arc_length, zero, zero, "Same length")
      call assert_integer_equal(parts%nfev, whole%nfev, "Same evaluation count")
      call assert_integer_equal(parts%steps, whole%steps, "Same step count")
   end subroutine test_iteration_limit_restart

   subroutine test_tolerance_increase_restart()
      !! Verify continuation after an increase of the tolerances.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status
      integer :: restarts

      call set_standard_f_callbacks(callbacks)

      ! Only 'track_tol' is too small: the requested accuracy of the answer is kept
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, &
                                 config=df_config(track_tol=0.5_dp*eps64, answer_tol=1.0e-6_dp))
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_TOL_INCREASED, "df_solver.solve", &
                         "track_tol too small")
      call assert_true(result%rtol_min > 0.5_dp*eps64, "Tolerance bound is reported")
      call assert_true(solver%state%answer_tol_min == zero, "answer_tol is not bounded")
      call assert_real_close(solver%config%track_tol, 0.5_dp*eps64, zero, zero, &
                             "track_tol is not modified")
      ! The tolerance is only raised to the least that is attainable at the current point,
      ! so several restarts may be needed
      do restarts = 1, 100
         result = solver%restart()
         if (result%status%code /= HOMPACK_TOL_INCREASED) exit
      end do
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.restart", &
                         "Solve with increased track_tol")
      call assert_true(solver%state%answer_tol_min == zero, "answer_tol is not bounded at the end")

      ! Both are too small: 'answer_tol' is increased when the final stage is reached
      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, &
                                 config=df_config(track_tol=0.5_dp*eps64, answer_tol=0.5_dp*eps64))
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_TOL_INCREASED, "df_solver.solve", &
                         "Tolerances too small")
      do restarts = 1, 10
         result = solver%restart()
         if (result%status%code /= HOMPACK_TOL_INCREASED) exit
      end do
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.restart", &
                         "Solve with increased tolerances")
      call assert_true(solver%state%answer_tol_min > 0.5_dp*eps64, "answer_tol is bounded")
      call assert_real_close(solver%config%answer_tol, 0.5_dp*eps64, zero, zero, &
                             "answer_tol is not modified")
      call assert_vector_close(result%x, [one], 1.0e-12_dp, 1.0e-12_dp, "Endpoint")
   end subroutine test_tolerance_increase_restart

   subroutine test_reuse_and_restart_rejection()
      !! Verify the life cycle of the solver object.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: first, second, result
      type(df_solver) :: solver
      type(hompack_status) :: status

      result = solver%restart()
      call assert_input_error(result%status, "df_solver.restart", "not been initialized", &
                              "Restart before initialize")

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%restart()
      call assert_input_error(result%status, "df_solver.restart", "only allowed", &
                              "Restart before solve")
      first = solver%solve([zero, zero])
      result = solver%solve([0.5_dp, 0.5_dp])
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Third solve")
      call assert_vector_close(result%x, first%x, zero, zero, "Repeated endpoint")
      call assert_integer_equal(result%nfev, first%nfev, "Repeated evaluation count")
      call assert_integer_equal(result%steps, first%steps, "Repeated step count")
      result = solver%restart()
      call assert_input_error(result%status, "df_solver.restart", "only allowed", &
                              "Restart after success")

      ! Reinitialization discards all the state of the previous solve
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      second = solver%solve([zero, zero])
      call assert_status(second%status, HOMPACK_SUCCESS, "df_solver.solve", "Reused solve")
      call assert_vector_close(second%x, first%x, zero, zero, "Reused endpoint")
      call assert_integer_equal(second%nfev, first%nfev, "Reused evaluation count")
   end subroutine test_reuse_and_restart_rejection

   subroutine test_terminal_failures()
      !! Verify rank loss and the two ways of losing the curve.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      callbacks%rho => rank_loss_rho
      callbacks%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_RANK_LOSS, "df_solver.solve", "Rank loss")
      result = solver%restart()
      call assert_input_error(result%status, "df_solver.restart", "only allowed", &
                              "Restart after rank loss")

      ! 'lambda' becomes negative
      callbacks%rho => lost_curve_rho
      callbacks%rhojac => lost_curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_LOST_CURVE, "df_solver.solve", &
                         "Negative lambda")
      call assert_true(result%lambda < zero, "Lost-curve result has negative lambda")

      ! 'rhoa' returns a parameter vector far from the previous one
      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      callbacks%rhoa => jumping_rhoa
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_LOST_CURVE, "df_solver.solve", "Jump of a")
   end subroutine test_terminal_failures

   subroutine test_callback_errors()
      !! Verify that a nonzero error flag from any callback aborts the solve.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status
      integer :: i, call_number
      character(len=80) :: label

      do i = 1, 4
         ! The first call, and a later one
         do call_number = 1, 3, 2
            callbacks = xf_callbacks()
            n_f = 0
            n_jac = 0
            fail_f_at = 0
            fail_jac_at = 0
            select case (i)
            case (1)
               fail_f_at = call_number
               callbacks%f => failing_f
               callbacks%fjac => failing_fjac
            case (2)
               fail_jac_at = call_number
               callbacks%f => failing_f
               callbacks%fjac => failing_fjac
            case (3)
               ! 'rho' is only called to approximate the Jacobian
               fail_f_at = call_number
               callbacks%rho => failing_rho
            case (4)
               fail_jac_at = call_number
               callbacks%rho => failing_rho
               callbacks%rhojac => failing_rhojac
            end select
            if (i <= 2) then
               status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
               result = solver%solve([zero])
            else
               status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
               result = solver%solve([zero], a=[zero, one])
            end if
            write (label, "(a,i0,a,i0)") "Failing callback ", i, " at call ", call_number
            call assert_status(result%status, HOMPACK_CALLBACK_ERROR, "df_solver.solve", &
                               label)
         end do
      end do

      ! 'f', as called to compute a new 'a' at a restart
      call set_standard_f_callbacks(callbacks)
      callbacks%f => failing_at_restart_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_CALLBACK_ERROR, "df_solver.solve", &
                         "Failing f at a restart")

      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      callbacks%rhoa => failing_rhoa
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_CALLBACK_ERROR, "df_solver.solve", &
                         "Failing rhoa")
   end subroutine test_callback_errors

   subroutine test_monitor()
      !! Verify the progress monitor callback.
      integer(c_int), target :: counter
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      call reset_monitor()
      ! The arc length goes back when the solver backs up from lambda > 1
      monotonic_s = .false.
      counter = 0
      call set_standard_f_callbacks(callbacks)
      callbacks%monitor => recording_monitor
      callbacks%data = c_loc(counter)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, "df_solver.solve", "Monitored solve")
      call assert_integer_equal(n_mon, result%steps, "Monitor is called at each step")
      call assert_integer_equal(int(counter), n_mon, "Monitor receives the user data")
      call assert_true(.not. bad_progress, "Monitor progress is consistent")
      call assert_true(last_lambda_seen >= one, "Last monitored step reaches lambda = 1")

      call reset_monitor()
      stop_mon_at = 2
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_STOPPED, "df_solver.solve", "Stopped solve")
      call assert_integer_equal(n_mon, 2, "No monitor call after the stop")
      call assert_real_close(result%x(1), last_x_seen, zero, zero, "Stopped x")
      call assert_real_close(result%lambda, last_lambda_seen, zero, zero, "Stopped lambda")
      call assert_real_close(result%arc_length, last_s_seen, zero, zero, "Stopped length")
   end subroutine test_monitor

   subroutine test_nonfinite_callbacks()
      !! Verify the handling of non-finite values returned by the callbacks.
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(df_solver) :: solver
      type(hompack_status) :: status

      callbacks%f => nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "df_solver.solve", &
                         "NaN at the initial point")
      call assert_integer_equal(result%nfev, 3, "NaN at the initial point is detected at once")
      call assert_integer_equal(result%njev, 0, "No Jacobian callback is evaluated")

      callbacks%f => cubic_nan_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "df_solver.solve", &
                         "NaN along the curve")
      call assert_true(result%x(1) <= 0.3_dp .and. result%steps > 0, &
                       "NaN along the curve stops at the last defined point")

      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      callbacks%rhoa => nan_rhoa
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_NONFINITE, "df_solver.solve", "NaN from rhoa")
   end subroutine test_nonfinite_callbacks

   subroutine set_standard_f_callbacks(callbacks)
      !! Bind the standard linear zero-finding callbacks.
      type(xf_callbacks), intent(out) :: callbacks

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
   end subroutine set_standard_f_callbacks

end program test_df
