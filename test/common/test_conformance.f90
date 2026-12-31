module test_conformance
!! Conformance suite for the behavior shared by all solvers, which derives from
!! [[hompack_solver_base]]: the life cycle (`initialize`, `solve`, `restart`), the validation
!! of the arguments, the solution of each problem type, and the monitor. Each solver test
!! runs it once, with the default configuration of the solver.

   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
                                             ieee_negative_inf
   use iso_c_binding, only: c_int, c_loc, c_null_ptr
   use hompack_kinds, only: dp, zero, one
   use hompack
   use test_assertions
   use test_callbacks
   use test_problems
   use test_status_assertions
   implicit none
   private

   public :: run_conformance, initialize_i

   abstract interface
      subroutine initialize_i(solver, problem_type, callbacks, n, dima, status)
      !! Initialize `solver`, which is of the concrete type under test, with its default
      !! configuration.
         import :: hompack_solver_base, xf_callbacks, hompack_status
         class(hompack_solver_base), intent(inout) :: solver
         integer, intent(in) :: problem_type
         type(xf_callbacks), intent(in) :: callbacks
         integer, intent(in) :: n
         integer, intent(in), optional :: dima
         type(hompack_status), intent(out) :: status
      end subroutine initialize_i
   end interface

contains

   subroutine run_conformance(solver, initialize)
      !! Run the suite on a solver object of the type under test.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      call check_lifecycle(solver, initialize)
      call check_initialize_validation(solver, initialize)
      call check_solve_validation(solver, initialize)
      call check_problem_types(solver, initialize)
      call check_monitor(solver, initialize)
      call check_nonfinite_initial_point(solver, initialize)
      call check_curve_tracking_robustness(solver, initialize)
   end subroutine run_conformance

   subroutine check_curve_tracking_robustness(solver, initialize)
      !! A rescaled homotopy has the same solution, steps that are too long are repeated with
      !! a smaller size instead of ending the solve, and an undefined `rho` is not ignored
      !! when its Jacobian is supplied.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(hompack_status) :: status
      character(len=:), allocatable :: name
      integer :: k

      name = trim(solver%type_name())

      do k = 1, 2
         callbacks = xf_callbacks()
         callbacks%rho => scaled_rho
         if (k == 2) callbacks%rhojac => scaled_rhojac
         call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                         status=status)
         result = solver%solve([zero], a=[zero])
         call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", &
                            "Scaled homotopy")
         call assert_vector_close(result%x, [one], 1.0e-6_dp, 1.0e-6_dp, "Scaled solution")
      end do

      ! The map of a curve is not evaluated far from the interval in which it must exist
      callbacks = xf_callbacks()
      callbacks%rho => steep_rho
      lambda_min_seen = zero
      lambda_max_seen = zero
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                      status=status)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", "Steep curve")
      call assert_vector_close(result%x, [sin(3.0_dp) + one], 1.0e-6_dp, zero, &
                               "Steep curve solution")
      call assert_true(lambda_min_seen >= -one, "Smallest lambda")
      call assert_true(lambda_max_seen <= 2.001_dp, "Largest lambda")

      ! A step that lands at lambda < 0 is too long, if the curve does not go there
      callbacks = xf_callbacks()
      callbacks%f => large_cubic_f
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
      result = solver%solve([one])
      call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", "Large function")
      call assert_vector_close(result%x, [1.2134116627622296_dp], 1.0e-6_dp, zero, &
                               "Large function solution")

      ! The predicted point can be where the curve is normal to the last tangent
      callbacks = xf_callbacks()
      callbacks%rho => sharp_turn_rho
      callbacks%rhojac => sharp_turn_rhojac
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                      status=status)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", "Sharp turn")
      call assert_vector_close(result%x, [-0.96_dp], 1.0e-6_dp, zero, "Sharp turn solution")

      callbacks = xf_callbacks()
      callbacks%rho => nan_rho
      callbacks%rhojac => nan_rhojac
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                      status=status)
      result = solver%solve([zero], a=[zero])
      call assert_true(result%status%code /= HOMPACK_SUCCESS, "Undefined rho is detected")
   end subroutine check_curve_tracking_robustness

   subroutine check_lifecycle(solver, initialize)
      !! `solve` and `restart` need an initialized solver, and `restart` an unfinished solve.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(hompack_status) :: status
      character(len=:), allocatable :: name

      name = trim(solver%type_name())
      callbacks%f => linear_zero_f

      result = solver%solve([zero])
      call assert_input_error(result%status, name//".solve", "not been initialized", &
                              "Solve before initialize")
      call assert_true(.not. allocated(result%x), "Uninitialized solve has no result x")
      result = solver%restart()
      call assert_input_error(result%status, name//".restart", "not been initialized", &
                              "Restart before initialize")

      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
      call assert_status(status, HOMPACK_SUCCESS, name//".initialize", "Initialize")
      result = solver%restart()
      call assert_input_error(result%status, name//".restart", "only allowed", &
                              "Restart before solve")

      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", "Solve")
      result = solver%restart()
      call assert_input_error(result%status, name//".restart", "only allowed", &
                              "Restart after success")

      ! A failed initialization leaves the solver unusable
      call initialize(solver, HOMPACK_PROBLEM_NONE, callbacks, 1, status=status)
      call assert_input_error(status, name//".initialize", "`problem_type`", "Bad initialize")
      result = solver%solve([zero])
      call assert_input_error(result%status, name//".solve", "not been initialized", &
                              "Solve after failed initialize")
   end subroutine check_lifecycle

   subroutine check_initialize_validation(solver, initialize)
      !! Every rejection of the arguments of `initialize` that is not about the configuration.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      type(xf_callbacks) :: callbacks
      type(hompack_status) :: status
      character(len=:), allocatable :: name

      name = trim(solver%type_name())//".initialize"

      callbacks%f => linear_zero_f
      call initialize(solver, HOMPACK_PROBLEM_NONE, callbacks, 1, status=status)
      call assert_input_error(status, name, "`problem_type`", "Invalid problem type")
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 0, status=status)
      call assert_input_error(status, name, "`n`", "Invalid problem dimension")

      callbacks%f => null()
      callbacks%fjac => linear_zero_fjac
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
      call assert_input_error(status, name, "Callback `f`", "Missing f")

      callbacks%f => linear_zero_f
      callbacks%fjac => null()
      call initialize(solver, HOMPACK_PROBLEM_FIX_POINT, callbacks, 1, status=status)
      call assert_status(status, HOMPACK_SUCCESS, name, "Missing fjac is allowed")
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, dima=1, status=status)
      call assert_input_error(status, name, "`dima` must not", "dima for zero finding")
      call initialize(solver, HOMPACK_PROBLEM_FIX_POINT, callbacks, 1, dima=1, status=status)
      call assert_input_error(status, name, "`dima` must not", "dima for a fixed point")

      callbacks%f => null()
      callbacks%rhojac => curve_rhojac
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                      status=status)
      call assert_input_error(status, name, "Callback `rho`", "Missing rho")

      callbacks%rho => curve_rho
      callbacks%rhojac => null()
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1, &
                      status=status)
      call assert_status(status, HOMPACK_SUCCESS, name, "Missing rhojac is allowed")
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, status=status)
      call assert_input_error(status, name, "`dima`", "Missing dima")
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=0, &
                      status=status)
      call assert_input_error(status, name, "`dima`", "Invalid dima")
   end subroutine check_initialize_validation

   subroutine check_solve_validation(solver, initialize)
      !! Arguments of `solve` are rejected before any callback is called.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(hompack_status) :: status
      real(dp) :: bad(3)
      integer :: i
      character(len=:), allocatable :: name

      name = trim(solver%type_name())//".solve"
      bad = [ieee_value(zero, ieee_quiet_nan), ieee_value(zero, ieee_positive_inf), &
             ieee_value(zero, ieee_negative_inf)]

      ! Zero finding and fixed points
      call reset_callback_probe(probe)
      callbacks%f => linear_zero_f
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, status=status)
      result = solver%solve([zero])
      call assert_input_error(result%status, name, "Length of `x0`", "Wrong x0 length")
      call assert_true(.not. allocated(result%x), "Wrong-length x0 has no result x")
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_input_error(result%status, name, "must not be provided", &
                              "Parameter vector for zero finding")
      do i = 1, size(bad)
         result = solver%solve([zero, bad(i)])
         call assert_input_error(result%status, name, "elements of `x0`", "Non-finite x0")
      end do

      ! Curve tracking
      callbacks%f => null()
      callbacks%rho => curve_rho
      callbacks%data = c_loc(probe)
      call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, dima=2, &
                      status=status)
      call assert_status(status, HOMPACK_SUCCESS, trim(solver%type_name())//".initialize", &
                         "Curve initialize")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, name, "must be provided", "Missing a")
      result = solver%solve([zero, zero], a=[zero])
      call assert_input_error(result%status, name, "Length of parameter", "Wrong a length")
      do i = 1, size(bad)
         result = solver%solve([zero, bad(i)], a=[zero, zero])
         call assert_input_error(result%status, name, "elements of `x0`", "Non-finite x0")
         result = solver%solve([zero, zero], a=[zero, bad(i)])
         call assert_input_error(result%status, name, "parameter vector `a`", &
                                 "Non-finite a")
      end do
      call assert_integer_equal(probe%f_calls, 0, "Invalid input does not call rho")
   end subroutine check_solve_validation

   subroutine check_problem_types(solver, initialize)
      !! Each problem type is solved, and solving again gives the same result.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      integer :: p, k
      type(callback_probe), target :: probe
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: first, result
      type(hompack_status) :: status
      real(dp) :: expected
      character(len=:), allocatable :: name
      character(len=24) :: label

      name = trim(solver%type_name())

      do p = 1, 6
         callbacks = xf_callbacks()
         call reset_callback_probe(probe)
         callbacks%data = c_loc(probe)
         ! Problems with and without Jacobian callbacks, for each problem type
         select case (p)
         case (1, 2)
            label = "zero finding"
            callbacks%f => linear_zero_f
            if (p == 2) callbacks%fjac => linear_zero_fjac
            call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
            expected = one
         case (3, 4)
            label = "fixed point"
            callbacks%f => fixed_point_f
            if (p == 4) callbacks%fjac => fixed_point_fjac
            call initialize(solver, HOMPACK_PROBLEM_FIX_POINT, callbacks, 1, status=status)
            expected = fixed_point_solution
         case default
            label = "curve tracking"
            callbacks%rho => curve_rho
            if (p == 6) callbacks%rhojac => curve_rhojac
            call initialize(solver, HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2, &
                            status=status)
            expected = parameter(1) + parameter(2)
         end select
         call assert_status(status, HOMPACK_SUCCESS, name//".initialize", trim(label))

         first = solve_it(solver, p >= 5, parameter)
         call assert_status(first%status, HOMPACK_SUCCESS, name//".solve", trim(label))
         call assert_vector_close(first%x, [expected], 1.0e-7_dp, 1.0e-7_dp, &
                                  trim(label)//" solution")
         call assert_real_close(first%lambda, one, 1.0e-6_dp, zero, trim(label)//" lambda")
         call assert_true(first%arc_length > zero .and. first%steps > 0, &
                          trim(label)//" progress")
         call assert_true(first%nfev + first%njev > 0, trim(label)//" evaluations")
         if (mod(p, 2) == 1) call assert_integer_equal(first%njev, 0, &
                                  trim(label)//" no Jacobian callback")

         ! Each solve starts anew
         do k = 1, 2
            result = solve_it(solver, p >= 5, parameter)
            call assert_vector_close(result%x, first%x, zero, zero, trim(label)//" repeat")
            call assert_integer_equal(result%nfev, first%nfev, trim(label)//" repeat nfev")
            call assert_integer_equal(result%njev, first%njev, trim(label)//" repeat njev")
            call assert_integer_equal(result%steps, first%steps, trim(label)//" repeat steps")
         end do
      end do
   end subroutine check_problem_types

   function solve_it(solver, curve, parameter) result(result)
      class(hompack_solver_base), intent(inout) :: solver
      logical, intent(in) :: curve
      real(dp), intent(in) :: parameter(2)
      type(hompack_result) :: result

      if (curve) then
         result = solver%solve([parameter(1)], a=parameter)
      else
         result = solver%solve([zero])
      end if
   end function solve_it

   subroutine check_monitor(solver, initialize)
      !! The monitor sees every step, and can stop the solve.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      integer(c_int), target :: counter
      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(hompack_status) :: status
      character(len=:), allocatable :: name

      name = trim(solver%type_name())

      call reset_monitor()
      monotonic_s = .false.  ! df backs up in arc length when it passes lambda = 1
      counter = 0
      callbacks%f => linear_zero_f
      callbacks%monitor => recording_monitor
      callbacks%data = c_loc(counter)
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_SUCCESS, name//".solve", "Monitored solve")
      call assert_integer_equal(n_mon, result%steps, "Monitor sees every step")
      call assert_integer_equal(int(counter), n_mon, "Monitor receives the user data")
      call assert_true(.not. bad_progress, "Monitor progress is consistent")
      call assert_true(last_nfev_seen <= result%nfev, "Monitor evaluation count")

      ! A nonzero return stops the solve at the current point
      call reset_monitor()
      stop_mon_at = 2
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, status=status)
      result = solver%solve([zero])
      call assert_status(result%status, HOMPACK_STOPPED, name//".solve", "Stopped solve")
      call assert_integer_equal(n_mon, 2, "No monitor call after the stop")
      call assert_real_close(result%x(1), last_x_seen, zero, zero, "Stopped x")
      call assert_real_close(result%lambda, last_lambda_seen, zero, zero, "Stopped lambda")
      result = solver%restart()
      call assert_input_error(result%status, name//".restart", "only allowed", &
                              "Restart after stop")
   end subroutine check_monitor

   subroutine check_nonfinite_initial_point(solver, initialize)
      !! A non-finite value returned by a callback at the initial point is reported at once.
      class(hompack_solver_base), intent(inout) :: solver
      procedure(initialize_i) :: initialize

      type(xf_callbacks) :: callbacks
      type(hompack_result) :: result
      type(hompack_status) :: status

      callbacks%f => nan_f
      call initialize(solver, HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, status=status)
      result = solver%solve([zero, zero])
      call assert_status(result%status, HOMPACK_NONFINITE, trim(solver%type_name())//".solve", &
                         "NaN at the initial point")
      call assert_integer_equal(result%steps, 0, "No step is taken from a NaN initial point")
      call assert_integer_equal(result%njev, 0, "No Jacobian callback is evaluated")
      call assert_integer_equal(result%nfev, 3, "NaN is detected after a single evaluation")
   end subroutine check_nonfinite_initial_point

end module test_conformance
