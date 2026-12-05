module test_nf_fault_callbacks

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, zero, one
   implicit none

contains

   subroutine rank_loss_rho(a, lambda, x, v, data)
   !! Evaluate a homotopy whose initial Jacobian loses rank.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      v = x
   end subroutine rank_loss_rho

   subroutine rank_loss_rhojac(a, lambda, x, v, k, data)
   !! Return a rank-deficient general-homotopy Jacobian column.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      if (lambda == zero) then
         v = one
      else
         v = zero
      end if
   end subroutine rank_loss_rhojac

   subroutine newton_failure_rho(a, lambda, x, v, data)
   !! Evaluate a nonzero residual that cannot be corrected.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      v = one
   end subroutine newton_failure_rho

   subroutine newton_failure_rhojac(a, lambda, x, v, k, data)
   !! Return a Jacobian that forces normal-flow correction failure.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      v = zero
      if (k == 1) v = one
   end subroutine newton_failure_rhojac

   subroutine lost_curve_rho(a, lambda, x, v, data)
   !! Evaluate a homotopy curve that folds into negative lambda.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      v = lambda - x + 2.0_dp*x*x
   end subroutine lost_curve_rho

   subroutine lost_curve_rhojac(a, lambda, x, v, k, data)
   !! Return a Jacobian column for the lost-curve homotopy.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      if (k == 1) then
         v = one
      else
         v = -one + 4.0_dp*x
      end if
   end subroutine lost_curve_rhojac

end module test_nf_fault_callbacks

module test_nf_sparse_callbacks
!! Callbacks that set only nonzero elements and record whether `v` was zero on entry.

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, zero, one
   implicit none

   integer :: dirty_entries = 0
   real(dp), parameter :: root(3) = [one, 2*one, 3*one]

contains

   subroutine check_zero(v)
      real(dp), intent(in) :: v(:)

      if (any(v /= zero)) dirty_entries = dirty_entries + 1
   end subroutine check_zero

   subroutine sparse_zero_f(x, v, data)
   !! `F(x) = x - root`.
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      call check_zero(v)
      v = x - root
   end subroutine sparse_zero_f

   subroutine sparse_zero_fjac(x, v, k, data)
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      call check_zero(v)
      v(k) = one
   end subroutine sparse_zero_fjac

   subroutine sparse_fixed_f(x, v, data)
   !! `F(x) = (x + root)/2`, with fixed point `root`.
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      call check_zero(v)
      v = (x + root)/2
   end subroutine sparse_fixed_f

   subroutine sparse_fixed_fjac(x, v, k, data)
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      call check_zero(v)
      v(k) = one/2
   end subroutine sparse_fixed_fjac

   subroutine sparse_rho(a, lambda, x, v, data)
   !! `rho = x - lambda*root`.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      type(c_ptr), value :: data

      call check_zero(v)
      v = x - lambda*root
   end subroutine sparse_rho

   subroutine sparse_rhojac(a, lambda, x, v, k, data)
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      call check_zero(v)
      if (k == 1) then
         v = -root
      else
         v(k - 1) = one
      end if
   end subroutine sparse_rhojac

end module test_nf_sparse_callbacks

program test_nf
!! Test suite for normal-flow object-interface [[hompack_nf]] functionality.

   use iso_c_binding, only: c_loc
   use hompack_kinds, only: dp, eps64
   use hompack_nf
   use test_assertions
   use test_nf_fault_callbacks
   use test_nf_sparse_callbacks
   use test_problems
   implicit none

   call test_zero_find()
   call test_fixed_point()
   call test_curve_tracking()
   call test_solver_defaults_reuse_and_reinitialization()
   call test_initialize_validation()
   call test_solve_validation()
   call test_iteration_limit_restart()
   call test_tolerance_increase_restart()
   call test_restart_rejection()
   call test_terminal_failures()
   call test_status_reporting()
   call test_sparse_callbacks()

   write (*, "(a)") "All nf object-interface tests passed."

contains

   subroutine assert_nf_status(status, expected_code, expected_source, message)
      !! Validate the code, source, ok flag, and diagnostic of an nf status.
      type(nf_status), intent(in) :: status
      integer, intent(in) :: expected_code
      character(len=*), intent(in) :: expected_source
      character(len=*), intent(in) :: message

      call assert_integer_equal(status%code, expected_code, trim(message)//" status code")
      call assert_true(trim(status%source) == expected_source, &
                       trim(message)//" status source")
      call assert_true(status%ok() .eqv. (expected_code == HOMPACK_NF_SUCCESS), &
                       trim(message)//" status ok()")
      call assert_true(len_trim(status%message()) > 0, trim(message)//" status message")
      call assert_true(index(status%message(), trim(expected_source)) > 0, &
                       trim(message)//" message source")
   end subroutine assert_nf_status

   subroutine assert_input_error(status, expected_source, detail, message)
      !! Validate an nf input error and its detailed diagnostic.
      type(nf_status), intent(in) :: status
      character(len=*), intent(in) :: expected_source
      character(len=*), intent(in) :: detail
      character(len=*), intent(in) :: message

      call assert_nf_status(status, HOMPACK_NF_INPUT_ERROR, expected_source, message)
      call assert_true(index(status%message(), "Invalid input parameters.") > 0, &
                       trim(message)//" generic diagnostic")
      if (len_trim(detail) > 0) then
         call assert_true(index(status%text, trim(detail)) > 0, &
                          trim(message)//" detailed diagnostic")
      end if
   end subroutine assert_input_error

   subroutine set_standard_f_callbacks(callbacks)
      !! Bind the standard linear zero-finding callbacks.
      type(hompack_f_callbacks), intent(out) :: callbacks

      callbacks%f => linear_zero_f
      callbacks%fjac => linear_zero_fjac
   end subroutine set_standard_f_callbacks

   subroutine test_zero_find()
      !! Verify zero finding with Brown's multidimensional function.
      integer :: i
      real(dp) :: residual(5)
      type(hompack_f_callbacks) :: callbacks
      type(nf_config) :: config
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      config%arcre = 0.5e-4_dp
      config%arcae = 0.5e-4_dp
      config%ansre = 1.0e-10_dp
      config%ansae = 1.0e-10_dp
      config%sspar(1) = 0.4_dp

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 5, config=config)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", "Brown initialize")

      result = solver%solve([(zero, i=1, 5)])
      call assert_nf_status(result%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", "Brown solve")
      call assert_true(allocated(result%x), "Brown result x is allocated")
      call assert_integer_equal(size(result%x), 5, "Brown result dimension")
      call assert_real_close(result%lambda, 1.0_dp, 1.0e-10_dp, zero, &
                             "Brown result lambda")
      call assert_vector_close(result%x, [(1.0_dp, i=1, 5)], 1.0e-8_dp, 1.0e-8_dp, &
                               "Brown solution")
      call brown_f(result%x, residual, callbacks%data)
      call assert_vector_norm_close(residual, zero, 2.0e-8_dp, zero, &
                                    "Brown residual")
      call assert_true(result%nfe > 0, "Brown evaluation count is positive")
      call assert_true(result%arc_length > zero, "Brown arc length is positive")
      call assert_real_close(solver%config%sspar(1), 0.4_dp, zero, zero, &
                             "Custom step parameter preserved")
   end subroutine test_zero_find

   subroutine test_fixed_point()
      !! Verify the scalar fixed-point problem through the object interface.
      real(dp) :: image(1)
      type(hompack_f_callbacks) :: callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      callbacks%f => fixed_point_f
      callbacks%fjac => fixed_point_fjac

      status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, 1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", "Fixed-point initialize")

      result = solver%solve([zero])
      call assert_nf_status(result%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", "Fixed-point solve")
      call assert_vector_close(result%x, [fixed_point_solution], 1.0e-9_dp, 1.0e-9_dp, &
                               "Fixed-point solution")
      call fixed_point_f(result%x, image, callbacks%data)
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
      type(hompack_f_callbacks) :: callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      call reset_callback_probe(probe)
      probe%scale = 1.5_dp
      callbacks%rho => curve_rho
      callbacks%rhojac => curve_rhojac
      callbacks%data = c_loc(probe)

      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=2)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Curve-tracking initialize")

      result = solver%solve([parameter(1)], a=parameter)
      call assert_nf_status(result%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", &
                            "Curve-tracking solve")
      call assert_vector_close(result%x, [parameter(1) + probe%scale*parameter(2)], &
                               1.0e-9_dp, 1.0e-9_dp, "Curve-tracking endpoint")
      call curve_rho(parameter, 1.0_dp, result%x, residual, callbacks%data)
      call assert_vector_norm_close(residual, zero, 1.0e-9_dp, zero, &
                                    "Curve-tracking residual")
      call assert_real_close(result%lambda, 1.0_dp, 1.0e-10_dp, zero, &
                             "Curve-tracking result lambda")
      call assert_true(probe%f_calls > 0, "Curve callback received user data")
      call assert_true(probe%jac_calls > 0, "Curve Jacobian received user data")
   end subroutine test_curve_tracking

   subroutine test_solver_defaults_reuse_and_reinitialization()
      !! Verify defaults, repeated solves, and object reinitialization.
      type(hompack_f_callbacks) :: callbacks
      type(hompack_f_callbacks) :: curve_callbacks
      type(nf_result) :: first
      type(nf_result) :: second
      type(nf_solver) :: solver
      type(nf_status) :: status

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Default configuration initialize")

      first = solver%solve([zero, zero])
      second = solver%solve([zero, zero])
      call assert_nf_status(first%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", "First reused solve")
      call assert_nf_status(second%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", "Second reused solve")
      call assert_vector_close(second%x, first%x, 1.0e-10_dp, 1.0e-10_dp, &
                               "Repeated solve endpoint")
      call assert_true(solver%config%arcre > zero, "Default arcre is set")
      call assert_true(solver%config%arcae >= zero, "Default arcae is valid")
      call assert_true(all(solver%config%sspar > zero), "Default sspar values are set")

      curve_callbacks%rho => curve_rho
      curve_callbacks%rhojac => curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, curve_callbacks, 1, dima=2)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", "Solver reinitialize")
      call assert_integer_equal(solver%state%n, 1, "Reinitialized problem dimension")
      call assert_integer_equal(size(solver%state%a), 2, "Reinitialized parameter dimension")
      call assert_true(solver%initialized, "Solver remains initialized after reinitialization")
   end subroutine test_solver_defaults_reuse_and_reinitialization

   subroutine test_initialize_validation()
      !! Verify every public initialization validation branch.
      type(hompack_f_callbacks) :: callbacks
      type(nf_config) :: config
      type(nf_solver) :: solver
      type(nf_status) :: status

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
      call assert_input_error(status, "nf_solver.initialize", "Callback `fjac`", &
                              "Missing fjac")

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
      call assert_input_error(status, "nf_solver.initialize", "Callback `rhojac`", &
                              "Missing rhojac")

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
      config%ansre = zero
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.ansre`", &
                              "Invalid relative tolerance")

      config = nf_config()
      config%ansae = -1.0_dp
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_input_error(status, "nf_solver.initialize", "`config.ansae`", &
                              "Invalid absolute tolerance")
   end subroutine test_initialize_validation

   subroutine test_solve_validation()
      !! Verify solve validation and rejection before callback execution.
      real(dp), parameter :: parameter(2) = [2.0_dp, 3.0_dp]
      type(callback_probe), target :: probe
      type(hompack_f_callbacks) :: callbacks
      type(hompack_f_callbacks) :: curve_callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      result = solver%solve([zero])
      call assert_input_error(result%status, "nf_solver.solve", "not been initialized", &
                              "Solve before initialize")
      call assert_true(.not. allocated(result%x), "Uninitialized solve has no result x")

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Solve-validation initialize")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, "nf_solver.solve", "Length of `x0`", &
                              "Wrong x0 length")
      call assert_true(.not. allocated(result%x), "Wrong-length x0 has no result x")

      call reset_callback_probe(probe)
      curve_callbacks%rho => curve_rho
      curve_callbacks%rhojac => curve_rhojac
      curve_callbacks%data = c_loc(probe)
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, curve_callbacks, 1, dima=2)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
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

   subroutine test_iteration_limit_restart()
      !! Verify continuation after an iteration-limit return.
      type(hompack_f_callbacks) :: callbacks
      type(nf_config) :: config
      type(nf_result) :: partial
      type(nf_result) :: final
      type(nf_solver) :: solver
      type(nf_status) :: status

      call set_standard_f_callbacks(callbacks)
      config%max_steps = 1
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Iteration-limit initialize")

      partial = solver%solve([zero])
      call assert_nf_status(partial%status, HOMPACK_NF_ITER_LIMIT, "nf_solver.solve", &
                            "Iteration-limit solve")
      call assert_integer_equal(solver%state%last_iflag, HOMPACK_NF_ITER_LIMIT, &
                                "Persisted iteration-limit status")
      call assert_true(partial%nfe > 0, "Partial solve evaluation count")
      call assert_true(partial%arc_length > zero, "Partial solve arc length")

      solver%config%max_steps = 100
      final = solver%restart()
      call assert_nf_status(final%status, HOMPACK_NF_SUCCESS, "nf_solver.restart", &
                            "Iteration-limit restart")
      call assert_vector_close(final%x, [1.0_dp], 1.0e-8_dp, 1.0e-8_dp, &
                               "Restarted endpoint")
      call assert_true(final%nfe >= partial%nfe, "Restarted evaluation count is cumulative")
      call assert_true(final%arc_length >= partial%arc_length, &
                       "Restarted arc length is cumulative")
      call assert_integer_equal(solver%state%last_iflag, HOMPACK_NF_SUCCESS, &
                                "Persisted restart success")
   end subroutine test_iteration_limit_restart

   subroutine test_tolerance_increase_restart()
      !! Verify continuation after automatic tolerance adjustment.
      type(hompack_f_callbacks) :: callbacks
      type(nf_config) :: config
      type(nf_result) :: partial
      type(nf_result) :: final
      type(nf_solver) :: solver
      type(nf_status) :: status

      call set_standard_f_callbacks(callbacks)
      config%max_steps = 1000
      config%arcre = 0.5_dp*eps64
      config%arcae = 0.5_dp*eps64
      config%ansre = 0.5_dp*eps64
      config%ansae = 0.5_dp*eps64
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1, config=config)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Tolerance-increase initialize")

      partial = solver%solve([zero])
      call assert_nf_status(partial%status, HOMPACK_NF_TOL_INCREASED, "nf_solver.solve", &
                            "Tolerance-increase solve")
      call assert_true(solver%config%arcre > 0.5_dp*eps64, "Arc tolerance increased")
      call assert_true(solver%config%ansre > 0.5_dp*eps64, "Answer tolerance increased")
      call assert_integer_equal(solver%state%last_iflag, HOMPACK_NF_TOL_INCREASED, &
                                "Persisted tolerance-increase status")

      solver%config%arcre = 0.5e-4_dp
      solver%config%arcae = 0.5e-4_dp
      solver%config%ansre = 1.0e-10_dp
      solver%config%ansae = 1.0e-10_dp
      final = solver%restart()
      call assert_nf_status(final%status, HOMPACK_NF_SUCCESS, "nf_solver.restart", &
                            "Tolerance-increase restart")
      call assert_vector_close(final%x, [1.0_dp], 1.0e-10_dp, 1.0e-10_dp, &
                               "Tolerance-restarted endpoint")
   end subroutine test_tolerance_increase_restart

   subroutine test_restart_rejection()
      !! Verify restart rejection for invalid solver lifecycle states.
      type(hompack_f_callbacks) :: callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "not been initialized", &
                              "Restart before initialize")

      call set_standard_f_callbacks(callbacks)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Restart-validation initialize")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart before solve")

      result = solver%solve([zero])
      call assert_nf_status(result%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", &
                            "Restart-validation solve")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after success")
   end subroutine test_restart_rejection

   subroutine test_terminal_failures()
      !! Verify rank loss, Newton failure, and lost-curve terminal paths.
      type(hompack_f_callbacks) :: callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      callbacks%rho => rank_loss_rho
      callbacks%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Rank-loss initialize")
      result = solver%solve([zero], a=[zero])
      call assert_nf_status(result%status, HOMPACK_NF_RANK_LOSS, "nf_solver.solve", "Rank loss")
      call assert_true(result%nfe > 0, "Rank-loss result records evaluations")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after rank loss")

      callbacks%rho => newton_failure_rho
      callbacks%rhojac => newton_failure_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Newton-failure initialize")
      result = solver%solve([zero], a=[zero])
      call assert_nf_status(result%status, HOMPACK_NF_NEWTON_FAILED, "nf_solver.solve", &
                            "Newton failure")
      call assert_true(result%nfe > 0, "Newton-failure result records evaluations")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after Newton failure")

      callbacks%rho => lost_curve_rho
      callbacks%rhojac => lost_curve_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 1, dima=1)
      call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                            "Lost-curve initialize")
      result = solver%solve([zero], a=[zero])
      call assert_nf_status(result%status, HOMPACK_NF_LOST_CURVE, "nf_solver.solve", "Lost curve")
      call assert_true(result%lambda < zero, "Lost-curve result has negative lambda")
      result = solver%restart()
      call assert_input_error(result%status, "nf_solver.restart", "only allowed", &
                              "Restart after lost curve")
   end subroutine test_terminal_failures

   subroutine test_status_reporting()
      !! Verify message formatting and ok flags for every nf status class.
      integer :: code
      integer, parameter :: codes(*) = [HOMPACK_NF_NONE, HOMPACK_NF_SUCCESS, &
                                        HOMPACK_NF_TOL_INCREASED, HOMPACK_NF_ITER_LIMIT, &
                                        HOMPACK_NF_RANK_LOSS, HOMPACK_NF_LOST_CURVE, &
                                        HOMPACK_NF_NEWTON_FAILED, HOMPACK_NF_INPUT_ERROR, &
                                        HOMPACK_NF_MEMORY_ERROR, 999]
      type(nf_status) :: status
      character(len=80) :: label

      status%source = "test.status"
      status%text = "test detail"
      do code = 1, size(codes)
         status%code = codes(code)
         write (label, "(a,i0)") "Status code ", codes(code)
         call assert_true(len_trim(status%message()) > 0, trim(label)//" has a message")
         call assert_true(index(status%message(), "test.status") > 0, &
                          trim(label)//" includes source")
         call assert_true(index(status%message(), "test detail") > 0, &
                          trim(label)//" includes details")
         call assert_true(status%ok() .eqv. (codes(code) == HOMPACK_NF_SUCCESS), &
                          trim(label)//" ok() agrees with success code")
      end do
   end subroutine test_status_reporting


   subroutine test_sparse_callbacks()
      !! Verify that every callback receives a zeroed `v`, for all problem types.
      integer, parameter :: problems(3) = [HOMPACK_PROBLEM_ZERO_FIND, &
                                           HOMPACK_PROBLEM_FIX_POINT, &
                                           HOMPACK_PROBLEM_CURVE_TRACK]
      integer :: i
      type(hompack_f_callbacks) :: callbacks
      type(nf_result) :: result
      type(nf_solver) :: solver
      type(nf_status) :: status

      do i = 1, size(problems)
         dirty_entries = 0
         select case (problems(i))
         case (HOMPACK_PROBLEM_ZERO_FIND)
            callbacks%f => sparse_zero_f
            callbacks%fjac => sparse_zero_fjac
         case (HOMPACK_PROBLEM_FIX_POINT)
            callbacks%f => sparse_fixed_f
            callbacks%fjac => sparse_fixed_fjac
         case (HOMPACK_PROBLEM_CURVE_TRACK)
            callbacks%rho => sparse_rho
            callbacks%rhojac => sparse_rhojac
         end select

         status = solver%initialize(problems(i), callbacks, 3, dima=3)
         call assert_nf_status(status, HOMPACK_NF_SUCCESS, "nf_solver.initialize", &
                               "Sparse initialize")
         if (problems(i) == HOMPACK_PROBLEM_CURVE_TRACK) then
            result = solver%solve([zero, zero, zero], a=[zero, zero, zero])
         else
            result = solver%solve([zero, zero, zero])
         end if

         call assert_integer_equal(dirty_entries, 0, "Callback buffers zeroed on entry")
         call assert_nf_status(result%status, HOMPACK_NF_SUCCESS, "nf_solver.solve", &
                               "Sparse solve")
         call assert_vector_close(result%x, root, 1.0e-8_dp, 1.0e-8_dp, "Sparse solution")
      end do
   end subroutine test_sparse_callbacks

end program test_nf
