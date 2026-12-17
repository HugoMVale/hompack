program test_ns
!! Test suite for the sparse normal-flow solver of [[hompack_ns]]. The algorithm is that of
!! `nf`, so these tests are about the sparse Jacobian.

   use iso_c_binding, only: c_ptr
   use, intrinsic :: iso_fortran_env, only: int64
   use hompack_kinds, only: dp, zero, one
   use hompack
   use hompack_sparse_linearization, only: sparse_linearization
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
      call test_full_pattern()
      call test_coupled()
      call test_fold(FOLD_A_MILD, FOLD_MAX_MILD, FOLD_NORM_MILD, FOLD_MILD_NS, "mild")
      call test_fold(FOLD_A_FOLDED, FOLD_MAX_FOLDED, FOLD_NORM_FOLDED, FOLD_FOLDED_NS, "folded")
      call test_finite_differences()
      call test_scaled_problem()
      call test_invalid_pattern()
      call test_chain()
      call test_failures()
      call test_interleaved_solvers()
   end do
   call test_iterative_cost()

   write (*, "(a)") "All ns object-interface tests passed."

contains

   subroutine test_conformance_suite()
      !! The behavior shared with the other solvers.
      type(ns_solver) :: solver

      call run_conformance(solver, initialize_ns)
   end subroutine test_conformance_suite

   subroutine initialize_ns(solver, problem_type, callbacks, n, dima, status)
      class(hompack_solver_base), intent(inout) :: solver
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: n
      integer, intent(in), optional :: dima
      type(hompack_status), intent(out) :: status

      integer, allocatable :: row_ptr(:), col_ind(:)

      call full_pattern(n, row_ptr, col_ind)
      select type (solver)
      type is (ns_solver)
         status = solver%initialize(problem_type, to_sparse_callbacks(callbacks), n, row_ptr, &
                                    col_ind, dima=dima, &
                                    linear_solver=linear_solver)
      class default
         error stop "initialize_ns: unexpected solver type"
      end select
   end subroutine initialize_ns

   subroutine check_same(sparse, dense, message, rtol)
      !! Verify that two solvers followed the same path.
      type(hompack_result), intent(in) :: sparse
      type(hompack_result), intent(in) :: dense
      character(len=*), intent(in) :: message
      real(dp), intent(in) :: rtol
         !! Tolerance on the arc length.

      call assert_integer_equal(dense%status%code, HOMPACK_SUCCESS, message//" dense status")
      call assert_integer_equal(sparse%status%code, HOMPACK_SUCCESS, message//" status")
      call assert_integer_equal(sparse%steps, dense%steps, message//" steps")
      call assert_integer_equal(sparse%nfev, dense%nfev, message//" nfev")
      call assert_integer_equal(sparse%njev, dense%njev, message//" njev")
      call assert_real_close(sparse%arc_length, dense%arc_length, zero, rtol, &
                             message//" arc length")
      call assert_vector_close(sparse%x, dense%x, 1e-9_dp, 1e-9_dp, message//" solution")
   end subroutine check_same

   subroutine test_full_pattern()
      !! With a full pattern, the results are those of `nf`.
      integer, parameter :: n = 5
      type(xf_callbacks) :: callbacks
      type(nf_solver) :: nf
      type(ns_solver) :: ns
      type(hompack_status) :: status
      type(hompack_result) :: dense
      real(dp) :: x0(n)
      integer, allocatable :: row_ptr(:), col_ind(:)

      x0 = zero
      call full_pattern(n, row_ptr, col_ind)
      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      status = nf%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n)
      dense = nf%solve(x0)
      status = ns%initialize(HOMPACK_PROBLEM_ZERO_FIND, to_sparse_callbacks(callbacks), n, &
                             row_ptr, col_ind, &
                             linear_solver=linear_solver)
      call check_same(ns%solve(x0), dense, "brown", 1e-9_dp)

      callbacks = xf_callbacks()
      callbacks%f => watson_f
      callbacks%fjac => watson_fjac
      status = nf%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n)
      dense = nf%solve(x0)
      status = ns%initialize(HOMPACK_PROBLEM_FIX_POINT, to_sparse_callbacks(callbacks), n, &
                             row_ptr, col_ind, &
                             linear_solver=linear_solver)
      ! The path is sensitive: changing 'x0' by 1e-14 changes the arc length as much
      call check_same(ns%solve(x0), dense, "watson", 1e-3_dp)

      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      status = nf%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, dima=n)
      dense = nf%solve(x0, x0)
      status = ns%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(callbacks), n, &
                             row_ptr, col_ind, dima=n, &
                             linear_solver=linear_solver)
      call check_same(ns%solve(x0, x0), dense, "blend", 1e-9_dp)
   end subroutine test_full_pattern

   subroutine check_run(result, reference, message)
      !! Compare the arc length and the number of Jacobians with those of the original code.
      type(hompack_result), intent(in) :: result
      type(reference_run), intent(in) :: reference
      character(len=*), intent(in) :: message

      ! The margin on the count allows for other compilers
      call assert_true(abs(result%njev - reference%njev) <= 1 + reference%njev/50, &
                       message//" Jacobian evaluations")
      call assert_real_close(result%arc_length, reference%arc_length, zero, 1e-8_dp, &
                             message//" arc length")
   end subroutine check_run

   pure type(nf_config) function coupled_config() result(config)
      config%track_rtol = COUPLED_TRACK_TOL
      config%track_atol = COUPLED_TRACK_TOL
      config%answer_rtol = COUPLED_ANSWER_TOL
      config%answer_atol = COUPLED_ANSWER_TOL
   end function coupled_config

   subroutine test_coupled()
      !! The pattern does not store the whole diagonal.
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      callbacks%f => coupled_f
      callbacks%fjacs => coupled_fjacs
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, &
                                 COUPLED_ROW_PTR, COUPLED_COL_IND, config=coupled_config(), &
                                 linear_solver=linear_solver)
      result = solver%solve(COUPLED_X0)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "coupled status")
      call assert_vector_close(result%x, COUPLED_SOLUTION, 1e-10_dp, zero, "coupled solution")
      call check_run(result, COUPLED_NS, "coupled")
   end subroutine test_coupled

   subroutine test_fold(a, x_max, x_norm, reference, message)
      !! Solve the fold problem, whose curve has turning points.
      real(dp), intent(in) :: a(2)
      real(dp), intent(in) :: x_max
      real(dp), intent(in) :: x_norm
      type(reference_run), intent(in) :: reference
      character(len=*), intent(in) :: message

      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(nf_config) :: config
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
      call check_run(result, reference, message//" fold")
   end subroutine test_fold

   subroutine test_finite_differences()
      !! The cost of a Jacobian is the number of colors, not the problem dimension.
      integer, parameter :: n = 100
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: exact, result
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: x0(n)

      x0 = zero
      call fold_pattern(n, row_ptr, col_ind)
      callbacks%rho => fold_rho
      callbacks%rhojacs => fold_rhojacs
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, row_ptr, col_ind, &
                                 dima=2, &
                                 linear_solver=linear_solver)
      exact = solver%solve(x0, FOLD_A_MILD)
      callbacks%rhojacs => null()
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, row_ptr, col_ind, &
                                 dima=2, &
                                 linear_solver=linear_solver)
      result = solver%solve(x0, FOLD_A_MILD)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "fd fold status")
      call assert_vector_close(result%x, exact%x, 1e-6_dp, 1e-6_dp, "fd fold solution")
      call assert_integer_equal(result%njev, 0, "fd fold njev")
      call assert_true(result%nfev <= 12*(exact%njev + 2), "fd fold nfev")

      callbacks = xs_callbacks()
      callbacks%f => coupled_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, &
                                 COUPLED_ROW_PTR, COUPLED_COL_IND, config=coupled_config(), &
                                 linear_solver=linear_solver)
      result = solver%solve(COUPLED_X0)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "fd coupled status")
      call assert_vector_close(result%x, COUPLED_SOLUTION, 1e-10_dp, zero, &
                               "fd coupled solution")
   end subroutine test_finite_differences

   subroutine test_scaled_problem()
      !! The scale of the homotopy map does not affect the results.
      integer, parameter :: n = 100
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: expected
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: x0(n)

      x0 = zero
      call fold_pattern(n, row_ptr, col_ind)
      callbacks%rho => fold_rho
      callbacks%rhojacs => fold_rhojacs
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, row_ptr, col_ind, &
                                 dima=2, &
                                 linear_solver=linear_solver)
      expected = solver%solve(x0, FOLD_A_MILD)
      callbacks%rho => scaled_fold_rho
      callbacks%rhojacs => scaled_fold_rhojacs
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, row_ptr, col_ind, &
                                 dima=2, &
                                 linear_solver=linear_solver)
      call check_same(solver%solve(x0, FOLD_A_MILD), expected, "scaled fold", 1e-9_dp)
   end subroutine test_scaled_problem

   subroutine test_invalid_pattern()
      !! An invalid pattern leaves the solver unusable.
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      callbacks%f => linear_zero_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 3], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "ns_solver.initialize", "out of range in row 2", &
                              "Invalid column")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2], [1], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "ns_solver.initialize", "`row_ptr`", "Invalid size")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 2], &
                                 linear_solver=0)
      call assert_input_error(status, "ns_solver.initialize", "`linear_solver`", &
                              "Invalid linear solver")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, "ns_solver.solve", "not been initialized", &
                              "Solve after invalid pattern")
   end subroutine test_invalid_pattern

   subroutine test_failures()
      !! Failures of the linear algebra are distinguished from those of the corrector.
      type(xf_callbacks) :: dense
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      dense%rho => rank_loss_rho
      dense%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(dense), 1, &
                                 [1, 2], [1], dima=1, &
                                 linear_solver=linear_solver)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_RANK_LOSS, "ns_solver.solve", "Rank loss")

      ! The initial tangent is orthogonal to the lambda axis, which is not a rank loss
      dense%rho => newton_failure_rho
      dense%rhojac => newton_failure_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(dense), 1, &
                                 [1, 2], [1], dima=1, &
                                 linear_solver=linear_solver)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_NEWTON_FAILED, "ns_solver.solve", &
                         "Newton failure")

      ! Only the direct solver is sure to detect equations that become dependent
      if (linear_solver == HOMPACK_LINEAR_DIRECT) then
         callbacks%rho => dependent_rho
         callbacks%rhojacs => dependent_rhojacs
         status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 3, 5], &
                                    [1, 2, 1, 2], dima=1, linear_solver=linear_solver)
         result = solver%solve([zero, zero], a=[zero])
         call assert_status(result%status, HOMPACK_RANK_LOSS, "ns_solver.solve", &
                            "Dependent equations")
      end if

      ! The step size is reduced before giving up
      callbacks%rho => blend_rho
      callbacks%rhojacs => unsolvable_rhojacs
      unsolvable_calls = 0
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 2, 3], [1, 2], &
                                 dima=2, &
                                 linear_solver=HOMPACK_LINEAR_ITERATIVE)
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_status(result%status, HOMPACK_LINEAR_FAILED, "ns_solver.solve", &
                         "Linear solver failure")
      call assert_true(unsolvable_calls > 3, "Linear solver failure reduces the step size")
   end subroutine test_failures

   subroutine chain_rho(n, dima, a, lambda, x, v, ierr, data)
      !! Periodic chain, with a full row and column. The solution at lambda=1 is x = 1.
      integer, intent(in) :: n, dima
      real(dp), intent(in) :: a(dima), lambda, x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = matmul(chain_matrix(n, a(1)), x - lambda)
      ierr = 0
   end subroutine chain_rho

   pure function chain_matrix(n, diagonal) result(matrix)
      integer, intent(in) :: n
      real(dp), intent(in) :: diagonal
      real(dp) :: matrix(n, n)

      integer :: i

      matrix = zero
      do i = 1, n
         matrix(i, mod(i, n) + 1) = one
         matrix(i, i) = matrix(i, i) + diagonal
         matrix(i, n) = matrix(i, n) + 0.3_dp
         matrix(n, i) = matrix(n, i) + 0.2_dp
      end do
   end function chain_matrix

   subroutine test_chain()
      !! A Jacobian whose factors can grow exponentially is not mistaken for a singular one.
      integer, parameter :: sizes(2) = [60, 150]
      real(dp), parameter :: a(1) = [0.1_dp]
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result
      integer, allocatable :: row_ptr(:), col_ind(:)
      integer :: i, j, k, n

      callbacks%rho => chain_rho
      do k = 1, size(sizes)
         n = sizes(k)
         row_ptr = [1]
         col_ind = [integer ::]
         do i = 1, n
            col_ind = [col_ind, pack([(j, j=1, n)], [(i == n .or. j == n .or. j == i .or. &
                                                      j == i + 1, j=1, n)])]
            row_ptr = [row_ptr, size(col_ind) + 1]
         end do
         status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, row_ptr, col_ind, &
                                    dima=1, linear_solver=linear_solver)
         result = solver%solve([(zero, i=1, n)], a)
         if (linear_solver == HOMPACK_LINEAR_DIRECT) then
            call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "chain status")
            call assert_vector_close(result%x, [(one, i=1, n)], 1e-8_dp, zero, "chain solution")
         else
            ! The preconditioner is useless, but this is not a rank loss
            call assert_true(result%status%code /= HOMPACK_RANK_LOSS, "chain iterative status")
         end if
      end do
   end subroutine test_chain

   subroutine test_iterative_cost()
      !! The predictor overshoots `lambda = 1`, where the Jacobian is strongly indefinite. The
      !! solver must reduce the step size instead of insisting on these linear systems, which
      !! would take about 210000 iterations instead of 4100.
      integer, parameter :: n = 80**2
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: direct, iterative
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp), allocatable :: x0(:)
      integer(int64) :: iterations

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
      iterations = 0
      select type (linearization => solver%state%linearization)
      type is (sparse_linearization)
         iterations = linearization%total_iterations
      end select
      call assert_true(iterations > 0_int64, "Bratu iterations are counted")
      call assert_true(iterations < 10000_int64, "Bratu linear iterations")
      call assert_true(iterative%steps <= 2*direct%steps, "Bratu steps")
   end subroutine test_iterative_cost

   subroutine test_interleaved_solvers()
      !! Two solvers do not share any data: alternating their steps does not change the result.
      type(xs_callbacks) :: callbacks
      type(ns_solver) :: solver(2)
      type(nf_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: expected(2), result(2)
      integer, parameter :: n(2) = [25, 100]
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: x0(100)
      integer :: i, k

      x0 = zero
      callbacks%rho => fold_rho
      callbacks%rhojacs => fold_rhojacs
      do k = 1, 2
         config%max_steps = merge(1000, 1, k == 1)
         do i = 1, 2
            call fold_pattern(n(i), row_ptr, col_ind)
            status = solver(i)%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n(i), &
                                          row_ptr, col_ind, dima=2, config=config, &
                                          linear_solver=linear_solver)
            result(i) = solver(i)%solve(x0(:n(i)), FOLD_A_MILD)
         end do
         if (k == 1) expected = result
      end do
      do while (any(result%status%code == HOMPACK_ITER_LIMIT))
         do i = 1, 2
            if (result(i)%status%code == HOMPACK_ITER_LIMIT) result(i) = solver(i)%restart()
         end do
      end do
      do i = 1, 2
         call check_same(result(i), expected(i), "interleaved", zero)
         call assert_vector_close(result(i)%x, expected(i)%x, zero, zero, "interleaved x")
      end do
   end subroutine test_interleaved_solvers

end program test_ns
