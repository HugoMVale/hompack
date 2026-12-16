program test_ds
!! Test suite for the sparse solver of [[hompack_ds]]. The algorithm is that of
!! `df`, so these tests are about the sparse Jacobian.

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
   integer :: linear_solver
      !! Linear solver used by the tests, all of which run with both.
   integer :: i

   do i = 1, size(LINEAR_SOLVERS)
      linear_solver = LINEAR_SOLVERS(i)
      call test_conformance_suite()
      call test_full_pattern()
      call test_coupled()
      call test_fold(FOLD_A_MILD, "mild")
      call test_fold(FOLD_A_FOLDED, "folded")
      call test_failures()
      call test_invalid_pattern()
   end do

   write (*, "(a)") "All ds object-interface tests passed."

contains

   subroutine test_conformance_suite()
      !! The behavior shared with the other solvers.
      type(ds_solver) :: solver

      call run_conformance(solver, initialize_ds)
   end subroutine test_conformance_suite

   subroutine initialize_ds(solver, problem_type, callbacks, n, dima, status)
      class(hompack_solver_base), intent(inout) :: solver
      integer, intent(in) :: problem_type
      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: n
      integer, intent(in), optional :: dima
      type(hompack_status), intent(out) :: status

      integer, allocatable :: row_ptr(:), col_ind(:)

      call full_pattern(n, row_ptr, col_ind)
      select type (solver)
      type is (ds_solver)
         status = solver%initialize(problem_type, to_sparse_callbacks(callbacks), n, row_ptr, &
                                    col_ind, dima=dima, &
                                    linear_solver=linear_solver)
      class default
         error stop "initialize_ds: unexpected solver type"
      end select
   end subroutine initialize_ds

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
      !! With a full pattern, the results are those of `df`.
      integer, parameter :: n = 5
      type(xf_callbacks) :: callbacks
      type(df_solver) :: df
      type(ds_solver) :: ds
      type(hompack_status) :: status
      type(hompack_result) :: dense, sparse
      real(dp) :: x0(n)
      integer, allocatable :: row_ptr(:), col_ind(:)

      x0 = zero
      call full_pattern(n, row_ptr, col_ind)
      callbacks%f => brown_f
      callbacks%fjac => brown_fjac
      status = df%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n)
      dense = df%solve(x0)
      status = ds%initialize(HOMPACK_PROBLEM_ZERO_FIND, to_sparse_callbacks(callbacks), n, &
                             row_ptr, col_ind, &
                             linear_solver=linear_solver)
      call check_same(ds%solve(x0), dense, "brown", 1e-9_dp)

      callbacks = xf_callbacks()
      callbacks%rho => blend_rho
      callbacks%rhojac => blend_rhojac
      callbacks%rhoa => blend_rhoa
      status = df%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, dima=n)
      dense = df%solve(x0, x0)
      status = ds%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(callbacks), n, &
                             row_ptr, col_ind, dima=n, &
                             linear_solver=linear_solver)
      sparse = ds%solve(x0, x0)
      ! The number of steps is sensitive: it also changes if an error of 1e-15 is added to the
      ! tangents of `df`
      call assert_integer_equal(sparse%status%code, HOMPACK_SUCCESS, "blend status")
      call assert_real_close(sparse%arc_length, dense%arc_length, zero, 1e-6_dp, &
                             "blend arc length")
      call assert_vector_close(sparse%x, dense%x, zero, 1e-9_dp, "blend solution")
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

   subroutine test_coupled()
      !! The pattern does not store the whole diagonal.
      type(xs_callbacks) :: callbacks
      type(ds_solver) :: solver
      type(df_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: result
      integer :: k

      config%track_tol = COUPLED_TRACK_TOL
      config%answer_tol = COUPLED_ANSWER_TOL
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
         ! There is no corrector, so finite differences limit the accuracy
         call assert_vector_close(result%x, COUPLED_SOLUTION, merge(1e-10_dp, 1e-6_dp, k == 1), &
                                  zero, "coupled solution")
         if (k == 1) call check_run(result, COUPLED_DS, "coupled")
      end do
   end subroutine test_coupled

   subroutine test_fold(a, message)
      !! With the pattern of the fold problem, the results are those of `df`.
      real(dp), intent(in) :: a(2)
      character(len=*), intent(in) :: message

      type(xf_callbacks) :: dense_callbacks
      type(xs_callbacks) :: callbacks
      type(df_solver) :: df
      type(ds_solver) :: ds
      type(df_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: dense, sparse
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: x0(FOLD_N)

      config%track_tol = FOLD_TRACK_TOL
      config%answer_tol = FOLD_ANSWER_TOL
      x0 = zero
      dense_callbacks%rho => fold_rho
      dense_callbacks%rhojac => fold_rhojac
      status = df%initialize(HOMPACK_PROBLEM_CURVE_TRACK, dense_callbacks, FOLD_N, dima=2, &
                             config=config)
      dense = df%solve(x0, a)

      call fold_pattern(FOLD_N, row_ptr, col_ind)
      callbacks%rho => fold_rho
      callbacks%rhojacs => fold_rhojacs
      status = ds%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, FOLD_N, row_ptr, col_ind, &
                             dima=2, config=config, &
                             linear_solver=linear_solver)
      sparse = ds%solve(x0, a)
      call assert_integer_equal(sparse%status%code, HOMPACK_SUCCESS, message//" fold status")
      ! Rounding errors can change a few steps, and the results within the tolerance
      call assert_true(abs(sparse%njev - dense%njev) <= dense%njev/10, message//" fold njev")
      call assert_real_close(sparse%arc_length, dense%arc_length, zero, 1e-5_dp, &
                             message//" fold arc length")
      call assert_vector_close(sparse%x, dense%x, zero, 1e-5_dp, message//" fold solution")
   end subroutine test_fold

   subroutine test_failures()
      !! Failures of the linear algebra are reported as such, after reducing the step size.
      type(xf_callbacks) :: dense
      type(xs_callbacks) :: callbacks
      type(ds_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      dense%rho => rank_loss_rho
      dense%rhojac => rank_loss_rhojac
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, to_sparse_callbacks(dense), 1, &
                                 [1, 2], [1], dima=1, &
                                 linear_solver=linear_solver)
      result = solver%solve([zero], a=[zero])
      call assert_status(result%status, HOMPACK_RANK_LOSS, "ds_solver.solve", "Rank loss")

      ! Only the direct solver is sure to detect equations that become dependent
      if (linear_solver == HOMPACK_LINEAR_DIRECT) then
         callbacks%rho => dependent_rho
         callbacks%rhojacs => dependent_rhojacs
         status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 3, 5], &
                                    [1, 2, 1, 2], dima=1, linear_solver=linear_solver)
         result = solver%solve([zero, zero], a=[zero])
         call assert_status(result%status, HOMPACK_RANK_LOSS, "ds_solver.solve", &
                            "Dependent equations")
      end if

      callbacks%rho => blend_rho
      callbacks%rhojacs => unsolvable_rhojacs
      unsolvable_calls = 0
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, 2, [1, 2, 3], [1, 2], &
                                 dima=2, &
                                 linear_solver=HOMPACK_LINEAR_ITERATIVE)
      result = solver%solve([zero, zero], a=[zero, zero])
      call assert_status(result%status, HOMPACK_LINEAR_FAILED, "ds_solver.solve", &
                         "Linear solver failure")
      call assert_true(unsolvable_calls > 3, "Linear solver failure reduces the step size")
   end subroutine test_failures

   subroutine test_invalid_pattern()
      !! An invalid pattern leaves the solver unusable.
      type(xs_callbacks) :: callbacks
      type(ds_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result

      callbacks%f => linear_zero_f
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 3], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "ds_solver.initialize", "out of range in row 2", &
                              "Invalid column")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2], [1], &
                                 linear_solver=linear_solver)
      call assert_input_error(status, "ds_solver.initialize", "`row_ptr`", "Invalid size")
      status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, 2, [1, 2, 3], [1, 2], &
                                 linear_solver=0)
      call assert_input_error(status, "ds_solver.initialize", "`linear_solver`", &
                              "Invalid linear solver")
      result = solver%solve([zero, zero])
      call assert_input_error(result%status, "ds_solver.solve", "not been initialized", &
                              "Solve after invalid pattern")
   end subroutine test_invalid_pattern

end program test_ds
