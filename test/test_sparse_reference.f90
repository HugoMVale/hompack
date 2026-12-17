program test_sparse_reference
!! Check the problems of [[test_sparse_problems]]: the Jacobians against finite differences,
!! and the reference results of the original sparse solvers against the dense solvers.

   use iso_c_binding, only: c_null_ptr
   use hompack_kinds, only: dp, zero
   use hompack_homotopy, only: fdjac_f, fdjac_rho
   use hompack
   use test_assertions
   use test_sparse_problems
   implicit none

   call test_coupled_jacobian()
   call test_fold_jacobian()
   call test_coupled_solution()
   call test_fold_solution(FOLD_A_MILD, FOLD_MAX_MILD, FOLD_NORM_MILD, FOLD_MILD_NS, "mild")
   call test_fold_solution(FOLD_A_FOLDED, FOLD_MAX_FOLDED, FOLD_NORM_FOLDED, FOLD_FOLDED_NS, &
                           "folded")
   call test_fold_larger_grid()

   write (*, "(a)") "All sparse reference tests passed."

contains

   subroutine test_coupled_jacobian()
      !! Verify both Jacobians of the problem of 8 equations.
      integer, parameter :: n = COUPLED_N
      real(dp), parameter :: lambda = 0.4_dp
      real(dp) :: x(n), v(n), jac(n, n), fd(n, n), rjac(n, n + 1), rfd(n, n + 1)
      integer :: i, ierr

      x = [(0.1_dp*i, i=1, n)]
      call coupled_f(n, x, v, ierr, c_null_ptr)
      call fdjac_f(coupled_f, n, x, v, fd, ierr, c_null_ptr)
      call coupled_fjac(n, x, jac, ierr, c_null_ptr)
      call assert_true(maxval(abs(jac - fd)) < 1e-6_dp, "coupled Jacobian")

      call coupled_rho(n, n, COUPLED_X0, lambda, x, v, ierr, c_null_ptr)
      call fdjac_rho(coupled_rho, n, n, COUPLED_X0, lambda, x, v, rfd, ierr, c_null_ptr)
      call coupled_rhojac(n, n, COUPLED_X0, lambda, x, rjac, ierr, c_null_ptr)
      call assert_true(maxval(abs(rjac - rfd)) < 1e-6_dp, "coupled homotopy Jacobian")
   end subroutine test_coupled_jacobian

   subroutine test_fold_jacobian()
      !! Verify the Jacobian of the fold problem, on a small grid.
      integer, parameter :: n = 9
      real(dp) :: x(n), v(n), jac(n, n + 1), fd(n, n + 1)
      integer :: i, ierr

      x = [(0.2_dp*i, i=1, n)]
      call fold_rho(n, 2, FOLD_A_FOLDED, 0.7_dp, x, v, ierr, c_null_ptr)
      call fdjac_rho(fold_rho, n, 2, FOLD_A_FOLDED, 0.7_dp, x, v, fd, ierr, c_null_ptr)
      call fold_rhojac(n, 2, FOLD_A_FOLDED, 0.7_dp, x, jac, ierr, c_null_ptr)
      call assert_true(maxval(abs(jac - fd)) < 1e-6_dp, "fold Jacobian")
   end subroutine test_fold_jacobian

   subroutine test_coupled_solution()
      !! Solve the problem of 8 equations in both formulations with each dense solver.
      type(xf_callbacks) :: callbacks
      type(nf_solver) :: nf
      type(df_solver) :: df
      type(qf_solver) :: qf
      type(hompack_status) :: status
      type(nf_config) :: config_nf
      type(df_config) :: config_df
      type(qf_config) :: config_qf

      config_nf%track_rtol = COUPLED_TRACK_TOL
      config_nf%track_atol = COUPLED_TRACK_TOL
      config_nf%answer_rtol = COUPLED_ANSWER_TOL
      config_nf%answer_atol = COUPLED_ANSWER_TOL
      config_df%track_tol = COUPLED_TRACK_TOL
      config_df%answer_tol = COUPLED_ANSWER_TOL
      config_qf%track_rtol = COUPLED_TRACK_TOL
      config_qf%track_atol = COUPLED_TRACK_TOL
      config_qf%answer_rtol = COUPLED_ANSWER_TOL
      config_qf%answer_atol = COUPLED_ANSWER_TOL

      callbacks%f => coupled_f
      callbacks%fjac => coupled_fjac
      callbacks%rho => coupled_rho
      callbacks%rhojac => coupled_rhojac
      callbacks%rhoa => coupled_rhoa

      status = nf%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, config=config_nf)
      call check_coupled(nf%solve(COUPLED_X0), "nf zero finding", COUPLED_NS)
      status = df%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, config=config_df)
      call check_coupled(df%solve(COUPLED_X0), "df zero finding", COUPLED_DS)
      ! qf uses another corrector than qs, so only the solution is comparable
      status = qf%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, COUPLED_N, config=config_qf)
      call check_coupled(qf%solve(COUPLED_X0), "qf zero finding")

      status = nf%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, COUPLED_N, &
                             dima=COUPLED_N, config=config_nf)
      call check_coupled(nf%solve(COUPLED_X0, COUPLED_X0), "nf curve tracking", COUPLED_NS)
      status = df%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, COUPLED_N, &
                             dima=COUPLED_N, config=config_df)
      call check_coupled(df%solve(COUPLED_X0, COUPLED_X0), "df curve tracking", COUPLED_DS)
   end subroutine test_coupled_solution

   subroutine check_coupled(result, message, reference)
      !! Compare a result with the reference solution and, if given, with the reference run.
      type(hompack_result), intent(in) :: result
      character(len=*), intent(in) :: message
      type(reference_run), intent(in), optional :: reference

      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, message//" status")
      call assert_vector_close(result%x, COUPLED_SOLUTION, 1e-10_dp, zero, message//" solution")
      if (present(reference)) call check_run(result, reference, message)
   end subroutine check_coupled

   subroutine test_fold_solution(a, x_max, x_norm, reference, message)
      !! Solve the fold problem with the dense normal-flow solver.
      real(dp), intent(in) :: a(2)
      real(dp), intent(in) :: x_max
      real(dp), intent(in) :: x_norm
      type(reference_run), intent(in) :: reference
      character(len=*), intent(in) :: message

      type(xf_callbacks) :: callbacks
      type(nf_solver) :: solver
      type(nf_config) :: config
      type(hompack_status) :: status
      type(hompack_result) :: result
      real(dp) :: x0(FOLD_N)

      callbacks%rho => fold_rho
      callbacks%rhojac => fold_rhojac
      config%track_rtol = FOLD_TRACK_TOL
      config%track_atol = FOLD_TRACK_TOL
      config%answer_rtol = FOLD_ANSWER_TOL
      config%answer_atol = FOLD_ANSWER_TOL

      x0 = zero
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, FOLD_N, dima=2, &
                                 config=config)
      result = solver%solve(x0, a)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, message//" fold status")
      call assert_real_close(maxval(result%x), x_max, zero, 1e-8_dp, message//" fold maximum")
      call assert_real_close(norm2(result%x), x_norm, zero, 1e-8_dp, message//" fold norm")
      call check_run(result, reference, message//" fold")
   end subroutine test_fold_solution

   subroutine test_fold_larger_grid()
      !! Verify that the default maximum step size, which grows with the problem size, does
      !! not make the solver jump to another curve, as larger values do for this problem.
      integer, parameter :: n = 400
      type(xf_callbacks) :: callbacks
      type(nf_solver) :: solver
      type(hompack_status) :: status
      type(hompack_result) :: result
      real(dp) :: x0(n)

      callbacks%rho => fold_rho
      callbacks%rhojac => fold_rhojac
      x0 = zero
      status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, dima=2)
      result = solver%solve(x0, FOLD_A_MILD)
      call assert_integer_equal(result%status%code, HOMPACK_SUCCESS, "larger grid status")
      ! The solution approximates the one of the same differential equation
      call assert_real_close(maxval(result%x), FOLD_MAX_MILD, zero, 0.01_dp, &
                             "larger grid maximum")
   end subroutine test_fold_larger_grid

   subroutine check_run(result, reference, message)
      !! Compare the arc length and the number of Jacobians with those of the original code.
      type(hompack_result), intent(in) :: result
      type(reference_run), intent(in) :: reference
      character(len=*), intent(in) :: message

      ! The algorithms are the same. The margin on the count allows for other compilers.
      call assert_true(abs(result%njev - reference%njev) <= 1 + reference%njev/50, &
                       message//" Jacobian evaluations")
      call assert_real_close(result%arc_length, reference%arc_length, zero, 1e-8_dp, &
                             message//" arc length")
   end subroutine check_run

end program test_sparse_reference
