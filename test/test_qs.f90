program test_qs
!! Test suite for the sparse solver of [[hompack_qs]]. The steps are those of
!! `qf`, but the corrector is another.

   use, intrinsic :: iso_fortran_env, only: int64
   use hompack_kinds, only: dp, zero
   use hompack
   use test_assertions
   use test_callbacks
   use test_conformance
   use test_problems
   use test_sparse_callbacks
   use test_sparse_problems
   use test_status_assertions
   implicit none

   integer, parameter :: LINEAR_SOLVERS(2) = [HOMPACK_LINEAR_DIRECT, HOMPACK_LINEAR_ITERATIVE]
   integer :: i

   do i = 1, size(LINEAR_SOLVERS)
      linear_solver = LINEAR_SOLVERS(i)
      call test_conformance_suite()
      call test_coupled()
      call test_fold(FOLD_A_MILD, FOLD_MAX_MILD, FOLD_NORM_MILD, FOLD_MILD_QS%njev, "mild")
      call test_fold(FOLD_A_FOLDED, FOLD_MAX_FOLDED, FOLD_NORM_FOLDED, FOLD_FOLDED_QS%njev, &
                     "folded")
      call test_relative_tolerance()
      call test_failures()
      call test_invalid_pattern()
   end do
   call test_iterative_cost()

   write (*, "(a)") "All qs object-interface tests passed."

contains

   subroutine test_conformance_suite()
      !! The behavior shared with the other solvers.
      type(qs_solver) :: solver

      call run_conformance(solver, initialize_qs)
   end subroutine test_conformance_suite

   subroutine initialize_qs(solver, problem_type, callbacks, n, dima, status)
      class(hompack_solver_base), intent(inout) :: solver
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: n
      integer, intent(in), optional :: dima
      type(hompack_status), intent(out) :: status

      integer, allocatable :: row_ptr(:), col_ind(:)

      call full_pattern(n, row_ptr, col_ind)
      select type (solver)
      type is (qs_solver)
         status = solver%initialize(problem_type, to_sparse_callbacks(callbacks), n, row_ptr, &
                                    col_ind, dima=dima, &
                                    linear_solver=linear_solver)
      class default
         error stop "initialize_qs: unexpected solver type"
      end select
   end subroutine initialize_qs

   subroutine test_coupled()
      !! The pattern does not store the whole diagonal.
      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(qf_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: result
      integer :: k

      config%track_rtol = COUPLED_TRACK_TOL
      config%track_atol = COUPLED_TRACK_TOL
      config%answer_rtol = COUPLED_ANSWER_TOL
      config%answer_atol = COUPLED_ANSWER_TOL
      callbacks%f => coupled_f
      do k = 1, 2
         ! The second time, with finite differences
         if (k == 1) callbacks%fjacs => coupled_fjacs
         if (k == 2) callbacks%fjacs => null()
         status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, &
                                    COUPLED_ROW_PTR, COUPLED_COL_IND, config=config, &
                                    linear_solver=linear_solver)
         result = solver%solve(COUPLED_X0)
         call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "coupled status")
         call assert_vector_close(result%x, COUPLED_SOLUTION, 1e-10_dp, zero, "coupled solution")
         if (k == 1) call assert_true(result%njev <= COUPLED_QS%njev + 1, "coupled njev")
      end do
   end subroutine test_coupled

   subroutine test_fold(a, x_max, x_norm, njev, message)
      !! Solve the fold problem, whose curve has turning points.
      real(dp), intent(in) :: a(2)
      real(dp), intent(in) :: x_max
      real(dp), intent(in) :: x_norm
      integer, intent(in) :: njev
         !! Number of Jacobian evaluations of the original code.
      character(len=*), intent(in) :: message

      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(qf_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: result
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: x0(FOLD_N)

      callbacks%rho => fold_rho
      callbacks%rhojacs => fold_rhojacs
      config%track_rtol = FOLD_TRACK_TOL
      config%track_atol = FOLD_TRACK_TOL
      config%answer_rtol = FOLD_ANSWER_TOL
      config%answer_atol = FOLD_ANSWER_TOL

      x0 = zero
      call fold_pattern(FOLD_N, row_ptr, col_ind)
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, FOLD_N, row_ptr, &
                                 col_ind, dima=2, config=config, &
                                 linear_solver=linear_solver)
      result = solver%solve(x0, a)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, message//" fold status")
      call assert_real_close(maxval(result%x), x_max, zero, 1e-8_dp, message//" fold maximum")
      call assert_real_close(norm2(result%x), x_norm, zero, 1e-8_dp, message//" fold norm")
      ! The margin allows for another step-size rule, and for other compilers
      call assert_true(abs(result%njev - njev) <= 1 + njev/20, &
                       message//" fold Jacobian evaluations")
   end subroutine test_fold

   subroutine test_iterative_cost()
      !! The predictor overshoots `lambda = 1`, where the Jacobian is strongly indefinite. The
      !! solver must reduce the step size instead of insisting on these linear systems, which
      !! would take about 76000 iterations instead of 2200.
      integer, parameter :: n = 60**2
      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: direct, iterative
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp), allocatable :: x0(:)

      callbacks%f => bratu_f
      callbacks%fjacs => bratu_fjacs
      allocate (x0(n), source=zero)
      call fold_pattern(n, row_ptr, col_ind)
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n, row_ptr, col_ind)
      direct = solver%solve(x0)
      call assert_integer_equal(direct%status%code, HOMPACK_SUCCESS, "Bratu direct status")

      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n, row_ptr, col_ind, &
                                 linear_solver=HOMPACK_LINEAR_ITERATIVE)
      iterative = solver%solve(x0)
      call assert_integer_equal(iterative%status%code, HOMPACK_SUCCESS, "Bratu iterative status")
      ! The solution is sensitive to the error of `lambda`, which the tolerances allow
      call assert_vector_close(iterative%x, direct%x, 1e-8_dp, zero, "Bratu solution")
      call assert_true(solver%state%linearization%total_iterations > 0_int64, &
                       "Bratu iterations are counted")
      call assert_true(solver%state%linearization%total_iterations < 5000_int64, &
                       "Bratu linear iterations")
      call assert_true(iterative%steps <= 2*direct%steps, "Bratu steps")
   end subroutine test_iterative_cost

   subroutine test_relative_tolerance()
      !! The original code stalled if the absolute tolerance was zero.
      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(qf_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: result

      config%answer_rtol = COUPLED_ANSWER_TOL
      config%answer_atol = zero
      callbacks%f => coupled_f
      callbacks%fjacs => coupled_fjacs
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, &
                                 COUPLED_ROW_PTR, COUPLED_COL_IND, config=config, &
                                 linear_solver=linear_solver)
      result = solver%solve(COUPLED_X0)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "zero atol status")
      call assert_vector_close(result%x, COUPLED_SOLUTION, 1e-10_dp, zero, "zero atol solution")
      call assert_true(result%steps < 100, "zero atol steps")
   end subroutine test_relative_tolerance

   subroutine test_failures()
      !! Failures of the linear algebra are reported as such, after reducing the step size.
      type(xf_callbacks) :: dense
      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      dense%rho => rank_loss_rho
      dense%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(dense), 1, &
                                 [1, 2], [1], dima=1, &
                                 linear_solver=linear_solver)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_RANK_LOSS, "qs_solver.solve", "Rank loss")

      ! Only the direct solver is sure to detect equations that become dependent
      if (linear_solver == HOMPACK_LINEAR_DIRECT) then
         callbacks%rho => dependent_rho
         callbacks%rhojacs => dependent_rhojacs
         status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 3, 5], &
                                    [1, 2, 1, 2], dima=1, linear_solver=linear_solver)
         result = solver%solve([zero, zero], a=[zero])
         call assert_status(result%status, HOMPACK_RANK_LOSS, "qs_solver.solve", &
                            "Dependent equations")
      end if

      callbacks%rho => blend_rho
      callbacks%rhojacs => unsolvable_rhojacs
      unsolvable_calls = 0
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 2, 3], [1, 2], &
                                 dima=2, &
                                 linear_solver=HOMPACK_LINEAR_ITERATIVE)
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_status(result%status, HOMPACK_LINEAR_FAILED, "qs_solver.solve", &
                         "Linear solver failure")
      call assert_true(unsolvable_calls > 3, "Linear solver failure reduces the step size")
   end subroutine test_failures

   subroutine test_invalid_pattern()
      !! An invalid pattern leaves the solver unusable.
      type(xs_callbacks) :: callbacks
      type(qs_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      callbacks%f => linear_zero_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 3], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "qs_solver.initialize", "out of range in row 2", &
                              "Invalid column")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2], [1], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "qs_solver.initialize", "`row_ptr`", "Invalid size")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 2], &
                                 linear_solver=0)
      call assert_input_error(status, "qs_solver.initialize", "`linear_solver`", &
                              "Invalid linear solver")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, "qs_solver.solve", "not been initialized", &
                              "Solve after invalid pattern")
   end subroutine test_invalid_pattern

end program test_qs
