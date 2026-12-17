program test_gmres
!! Test suite for the iterative solver of [[hompack_gmres]].

   use:: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use hompack_kinds, only: dp, zero, one
   use hompack_gmres
   use hompack_ilu
   use hompack_qr_factorization, only: qr_factorization
   use hompack_sparse_matrix
   use test_assertions
   use test_sparse_problems
   implicit none

   integer :: border

   call test_small_systems()
   call test_coupled()
   do border = 1, 26, 5
      call test_bordered_fold(25, border)
   end do
   call test_bordered_fold(400, 200)
   call test_bordered_fold(400, 401)
   call test_reduction()
   call test_growing_restart()
   call test_singular()
   call test_iteration_limit()
   call test_nonfinite()

   write (*, "(a)") "All GMRES tests passed."

contains

   subroutine solve(matrix, b, x, iterations, status, restart, max_iterations)
      type(csr_matrix), intent(in) :: matrix
      real(dp), intent(in), contiguous :: b(:)
      real(dp), intent(inout), contiguous :: x(:)
      integer, intent(out) :: iterations
      integer, intent(out) :: status
      integer, intent(in), optional :: restart
      integer, intent(in), optional :: max_iterations

      type(ilu_factorization) :: ilu
      type(gmres_solver) :: gmres
      real(dp) :: x0(size(x)), x1(size(x))
      integer :: stat

      call new_ilu_factorization(ilu, matrix, stat)
      call assert_integer_equal(stat, 0, "ILU stat")
      call ilu%factorize(matrix)
      call new_gmres_solver(gmres, matrix%nrow, stat, restart)
      call assert_integer_equal(stat, 0, "GMRES stat")
      if (present(max_iterations)) gmres%max_iterations = max_iterations

      ! The solver must not keep anything from one solution to the next
      x0 = x
      call gmres%solve(matrix, ilu, b, x, iterations, status)
      if (status == GMRES_NONFINITE) return
      x1 = x0
      call gmres%solve(matrix, ilu, b, x1, iterations, status)
      call assert_true(all(abs(x1 - x) <= zero), "same result when repeated")
   end subroutine solve

   subroutine check_solution(matrix, b, message, restart)
      !! Compare the solution with the one of a dense QR factorization.
      type(csr_matrix), intent(in) :: matrix
      real(dp), intent(in), contiguous :: b(:)
      character(len=*), intent(in) :: message
      integer, intent(in), optional :: restart

      type(qr_factorization) :: qr
      real(dp), allocatable :: dense(:, :) ! too large for the default stack in Windows
      real(dp) :: x(size(b)), expected(size(b))
      integer :: iterations, stat, status

      allocate (dense(matrix%nrow, matrix%nrow))
      call csr_to_dense(matrix%row_ptr, matrix%col_ind, matrix%values, dense)
      call qr%alloc(size(b), stat)
      call qr%factorize(dense, status)
      call assert_integer_equal(status, 0, message//" QR")
      call qr%solve(b, expected, status)

      x = zero
      call solve(matrix, b, x, iterations, status, restart)
      call assert_integer_equal(status, GMRES_CONVERGED, message//" status")
      call assert_true(iterations > 0, message//" iterations")
      call assert_vector_close(x, expected, 1e-10_dp, 1e-10_dp, message)

      ! Nothing to do if the initial approximation is the solution
      call solve(matrix, b, x, iterations, status, restart)
      call assert_integer_equal(status, GMRES_CONVERGED, message//" restarted status")
      call assert_integer_equal(iterations, 0, message//" restarted iterations")
   end subroutine check_solution

   subroutine test_small_systems()
      type(csr_matrix) :: matrix
      real(dp) :: x(2)
      integer, allocatable :: entry(:)
      integer :: iterations, stat, status

      call new_csr_matrix(matrix, 1, 1, [1, 2], [1], entry, stat)
      matrix%values = -4.0_dp
      call check_solution(matrix, [2.0_dp], "n = 1")

      call new_csr_matrix(matrix, 2, 2, [1, 3, 5], [1, 2, 1, 2], entry, stat)
      matrix%values(entry) = [one, 2.0_dp, 3.0_dp, 4.0_dp]
      call check_solution(matrix, [one, -one], "n = 2")

      x = [one, 2.0_dp]
      call solve(matrix, [zero, zero], x, iterations, status)
      call assert_integer_equal(status, GMRES_CONVERGED, "zero right-hand side status")
      call assert_vector_close(x, [zero, zero], 1e-13_dp, zero, "zero right-hand side")
   end subroutine test_small_systems

   subroutine test_coupled()
      type(csr_matrix) :: matrix
      integer, allocatable :: entry(:)
      real(dp) :: values(COUPLED_NNZ), b(COUPLED_N)
      integer :: i, stat

      call coupled_values(COUPLED_SOLUTION, values)
      call new_csr_matrix(matrix, COUPLED_N, COUPLED_N, COUPLED_ROW_PTR, COUPLED_COL_IND, &
                          entry, stat, add_diagonal=.true.)
      matrix%values(entry) = values
      b = [(sin(real(i, dp)), i=1, COUPLED_N)]
      call check_solution(matrix, b, "coupled")
      call check_solution(matrix, b, "coupled, small restart", restart=2)
   end subroutine test_coupled

   subroutine test_bordered_fold(n, k)
      !! The system solved for the tangent: the Jacobian of the homotopy map and, as last row,
      !! the unit vector `k`.
      integer, intent(in) :: n
      integer, intent(in) :: k

      type(csr_matrix) :: matrix
      integer, allocatable :: row_ptr(:), col_ind(:), rows(:), columns(:), entry(:)
      real(dp), allocatable :: values(:), all_values(:)
      real(dp) :: drho_dlambda(n), b(n + 1)
      integer :: i, stat

      call fold_pattern(n, row_ptr, col_ind)
      allocate (values(size(col_ind)))
      call fold_values(FOLD_A_FOLDED, 0.8_dp, [(one + sin(real(i, dp)), i=1, n)], row_ptr, &
                       col_ind, values, drho_dlambda)

      rows = [1]
      allocate (columns(0), all_values(0))
      do i = 1, n
         associate (p => row_ptr(i), q => row_ptr(i + 1) - 1)
            columns = [columns, col_ind(p:q), n + 1]
            all_values = [all_values, values(p:q), drho_dlambda(i)]
         end associate
         rows = [rows, size(columns) + 1]
      end do
      columns = [columns, k]
      all_values = [all_values, one]
      rows = [rows, size(columns) + 1]

      call new_csr_matrix(matrix, n + 1, n + 1, rows, columns, entry, stat, &
                          add_diagonal=.true.)
      call assert_integer_equal(stat, 0, "bordered stat")
      matrix%values(entry) = all_values
      b = zero
      b(n + 1) = 0.3_dp
      call check_solution(matrix, b, "bordered fold")
   end subroutine test_bordered_fold

   subroutine cyclic_shift(n, shift, matrix)
      !! The sum of a cyclic permutation and a multiple of the identity matrix. Its ILU
      !! factorization is poor, and restarted GMRES converges slowly or not at all.
      integer, intent(in) :: n
      real(dp), intent(in) :: shift
      type(csr_matrix), intent(out) :: matrix

      integer, allocatable :: entry(:)
      integer :: i, stat

      call new_csr_matrix(matrix, n, n, [(i, i=1, n + 1)], [(modulo(i, n) + 1, i=1, n)], &
                          entry, stat, add_diagonal=.true.)
      matrix%values(entry) = one
      matrix%values(matrix%diag) = shift
   end subroutine cyclic_shift

   subroutine test_reduction()
      !! A less accurate solution takes fewer iterations.
      integer, parameter :: n = 400
      type(csr_matrix) :: matrix
      type(ilu_factorization) :: ilu
      type(gmres_solver) :: gmres
      integer, allocatable :: row_ptr(:), col_ind(:), entry(:)
      real(dp), allocatable :: values(:)
      real(dp) :: drho_dlambda(n), b(n), x(n), residual(n)
      integer :: iterations(2), stat, status

      call fold_pattern(n, row_ptr, col_ind)
      allocate (values(size(col_ind)))
      b = one
      call fold_values(FOLD_A_MILD, 0.5_dp, b, row_ptr, col_ind, values, drho_dlambda)
      call new_csr_matrix(matrix, n, n, row_ptr, col_ind, entry, stat)
      matrix%values(entry) = values
      call new_ilu_factorization(ilu, matrix, stat)
      call ilu%factorize(matrix)
      call new_gmres_solver(gmres, n, stat)

      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations(1), status)
      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations(2), status, reduction=1e-6_dp)
      call assert_integer_equal(status, GMRES_CONVERGED, "reduction status")
      call matrix%multiply(x, residual)
      residual = residual - b
      call assert_true(norm2(residual) <= 1e-6_dp*norm2(b), "reduction residual")
      call assert_true(iterations(2) < iterations(1), "reduction iterations")
   end subroutine test_reduction

   subroutine test_growing_restart()
      !! Without preconditioning, the residual of a cyclic permutation does not decrease at all
      !! until the dimension of the Krylov subspace is `n`.
      integer, parameter :: n = 20
      type(csr_matrix) :: matrix, identity
      type(ilu_factorization) :: ilu
      type(gmres_solver) :: gmres
      real(dp) :: b(n), x(n), expected(n)
      integer :: iterations, stat, status

      call cyclic_shift(n, zero, matrix)
      identity = matrix
      identity%values = zero
      identity%values(identity%diag) = one
      call new_ilu_factorization(ilu, identity, stat)
      call ilu%factorize(identity)
      b = zero
      b(1) = one
      expected = zero
      expected(2) = one

      call new_gmres_solver(gmres, n, stat, restart=3)
      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations, status)
      call assert_integer_equal(status, GMRES_CONVERGED, "growing restart status")
      call assert_integer_equal(iterations, n, "growing restart iterations")
      call assert_vector_close(x, expected, 1e-12_dp, zero, "growing restart")
      call assert_integer_equal(gmres%restart, 3, "initial restart is kept")

      ! It fails cleanly if the dimension cannot increase enough
      gmres%restart_max = 10
      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations, status)
      call assert_integer_equal(status, GMRES_STAGNATED, "stagnation status")
   end subroutine test_growing_restart

   subroutine test_singular()
      type(csr_matrix) :: matrix
      integer, allocatable :: entry(:)
      real(dp) :: x(3)
      integer :: iterations, stat, status

      ! Two equal rows, and an inconsistent right-hand side
      call new_csr_matrix(matrix, 3, 3, [1, 4, 7, 10], [1, 2, 3, 1, 2, 3, 1, 2, 3], entry, stat)
      matrix%values = [one, 2.0_dp, 3.0_dp, one, 2.0_dp, 3.0_dp, 4.0_dp, one, one]
      x = zero
      call solve(matrix, [one, 2.0_dp, 3.0_dp], x, iterations, status)
      call assert_true(status /= GMRES_CONVERGED, "inconsistent system")

      matrix%values = zero
      x = zero
      call solve(matrix, [one, 2.0_dp, 3.0_dp], x, iterations, status)
      call assert_integer_equal(status, GMRES_SINGULAR, "zero matrix")
      call assert_vector_close(x, [zero, zero, zero], zero, zero, "zero matrix solution")
   end subroutine test_singular

   subroutine test_iteration_limit()
      type(csr_matrix) :: matrix
      type(ilu_factorization) :: ilu
      type(gmres_solver) :: gmres
      real(dp) :: b(20), x(20)
      integer :: iterations, stat, status

      call cyclic_shift(20, 0.9_dp, matrix)
      b = zero
      b(1) = one
      x = zero
      call solve(matrix, b, x, iterations, status, restart=1, max_iterations=1)
      call assert_integer_equal(status, GMRES_ITER_LIMIT, "iteration limit status")
      call assert_integer_equal(iterations, 1, "iteration limit count")

      ! The limit of a single solution can only be lower than the one of the solver
      call new_ilu_factorization(ilu, matrix, stat)
      call ilu%factorize(matrix)
      call new_gmres_solver(gmres, 20, stat, restart=1)
      gmres%max_iterations = 3
      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations, status, max_iterations=2)
      call assert_integer_equal(status, GMRES_ITER_LIMIT, "argument limit status")
      call assert_integer_equal(iterations, 2, "argument limit count")
      x = zero
      call gmres%solve(matrix, ilu, b, x, iterations, status, max_iterations=100)
      call assert_integer_equal(iterations, 3, "solver limit count")
   end subroutine test_iteration_limit

   subroutine test_nonfinite()
      type(csr_matrix) :: matrix
      real(dp) :: b(20), x(20)
      integer :: iterations, status

      call cyclic_shift(20, 0.9_dp, matrix)
      b = one
      x = zero
      matrix%values(7) = ieee_value(one, ieee_quiet_nan)
      call solve(matrix, b, x, iterations, status)
      call assert_integer_equal(status, GMRES_NONFINITE, "NaN in the matrix")

      call cyclic_shift(20, 0.9_dp, matrix)
      b(3) = ieee_value(one, ieee_quiet_nan)
      x = zero
      call solve(matrix, b, x, iterations, status)
      call assert_integer_equal(status, GMRES_NONFINITE, "NaN in the right-hand side")
   end subroutine test_nonfinite

end program test_gmres
