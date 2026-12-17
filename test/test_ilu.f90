program test_ilu
!! Test suite for the incomplete factorization of [[hompack_ilu]].

   use hompack_kinds, only: dp, zero, one
   use hompack_ilu
   use hompack_qr_factorization, only: qr_factorization
   use hompack_sparse_matrix
   use test_assertions
   use test_sparse_problems
   implicit none

   real(dp), parameter :: tol = 1.0e-12_dp

   call test_exact_cases()
   call test_incomplete()
   call test_zero_pivots()

   write (*, "(a)") "All ILU tests passed."

contains

   subroutine dense_to_matrix(dense, matrix)
      !! Store the nonzeros of a matrix, and its diagonal.
      real(dp), intent(in) :: dense(:, :)
      type(csr_matrix), intent(out) :: matrix

      integer, allocatable :: row_ptr(:), col_ind(:), entry(:)
      real(dp), allocatable :: values(:)
      integer :: i, j, stat

      row_ptr = [1]
      allocate (col_ind(0), values(0))
      do i = 1, size(dense, 1)
         do j = 1, size(dense, 2)
            if (abs(dense(i, j)) > zero) then
               col_ind = [col_ind, j]
               values = [values, dense(i, j)]
            end if
         end do
         row_ptr = [row_ptr, size(col_ind) + 1]
      end do
      call new_csr_matrix(matrix, size(dense, 1), size(dense, 2), row_ptr, col_ind, entry, &
                          stat, add_diagonal=.true.)
      call assert_integer_equal(stat, 0, "matrix stat")
      matrix%values(entry) = values
   end subroutine dense_to_matrix

   subroutine get_inverse(dense, inverse, modified_pivots)
      !! Apply the factorization to the columns of the identity matrix.
      real(dp), intent(in) :: dense(:, :)
      real(dp), intent(out), contiguous :: inverse(:, :)
      integer, intent(out) :: modified_pivots

      type(csr_matrix) :: matrix
      type(ilu_factorization) :: ilu
      integer :: j, stat

      call dense_to_matrix(dense, matrix)
      call new_ilu_factorization(ilu, matrix, stat)
      call assert_integer_equal(stat, 0, "factorization stat")
      ! The second factorization must not depend on the first
      do j = 1, 2
         call ilu%factorize(matrix)
      end do
      modified_pivots = ilu%modified_pivots
      inverse = zero
      do j = 1, size(dense, 1)
         inverse(j, j) = one
         call ilu%solve(matrix, inverse(:, j))
      end do
   end subroutine get_inverse

   subroutine check_exact(dense, message)
      !! Verify that the factorization is complete.
      real(dp), intent(in) :: dense(:, :)
      character(len=*), intent(in) :: message

      real(dp), dimension(size(dense, 1), size(dense, 1)) :: inverse, identity
      integer :: i, modified_pivots

      call get_inverse(dense, inverse, modified_pivots)
      call assert_integer_equal(modified_pivots, 0, message//" pivots")
      identity = zero
      do i = 1, size(dense, 1)
         identity(i, i) = one
      end do
      call assert_true(maxval(abs(matmul(dense, inverse) - identity)) < tol, message)
   end subroutine check_exact

   subroutine test_exact_cases()
      !! Matrices whose elimination causes no fill-in.
      real(dp) :: full(6, 6), tridiagonal(6, 6), lower(6, 6), border(6, 6)
      integer :: i, j

      ! The original code read past the end of the rows of this matrix, and got the last pivot
      ! wrong
      call check_exact(reshape([2.0_dp, zero, one, zero, 2.0_dp, zero, zero, one, 2.0_dp], &
                               [3, 3]), "legacy case")
      call check_exact(reshape([-3.0_dp], [1, 1]), "single equation")

      do j = 1, 6
         do i = 1, 6
            full(i, j) = sin(real(3*i + 7*j + i*j, dp))
         end do
         full(j, j) = full(j, j) + 6.0_dp
      end do
      tridiagonal = full
      lower = full
      border = full
      do j = 1, 6
         do i = 1, 6
            if (abs(i - j) > 1) tridiagonal(i, j) = zero
            if (i < j) lower(i, j) = zero
            if (i /= j .and. max(i, j) < 6) border(i, j) = zero
         end do
      end do
      call check_exact(full, "full")
      call check_exact(tridiagonal, "tridiagonal")
      call check_exact(lower, "lower triangular")
      call check_exact(transpose(lower), "upper triangular")
      call check_exact(border, "bordered diagonal")
   end subroutine test_exact_cases

   subroutine test_incomplete()
      !! With fill-in, `L*U` must still agree with the matrix in the entries that it stores.
      integer, parameter :: n = 25
      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp), allocatable :: values(:)
      real(dp), dimension(n, n) :: dense, inverse, product
      real(dp) :: drho_dlambda(n), unit(n)
      type(qr_factorization) :: qr
      integer :: j, modified_pivots, stat, status

      call fold_pattern(n, row_ptr, col_ind)
      allocate (values(size(col_ind)))
      call fold_values(FOLD_A_MILD, 0.5_dp, spread(one, 1, n), row_ptr, col_ind, values, &
                       drho_dlambda)
      call csr_to_dense(row_ptr, col_ind, values, dense)
      call get_inverse(dense, inverse, modified_pivots)
      call assert_integer_equal(modified_pivots, 0, "incomplete pivots")

      call qr%alloc(n, stat)
      call qr%factorize(inverse, status)
      do j = 1, n
         unit = zero
         unit(j) = one
         call qr%solve(unit, product(:, j), status)
         call assert_integer_equal(status, 0, "incomplete inverse")
      end do
      call assert_true(maxval(abs(product - dense), mask=abs(dense) > zero) < tol, &
                       "incomplete agreement")
      call assert_true(maxval(abs(product - dense)) > 0.1_dp, "incomplete fill-in")
   end subroutine test_incomplete

   subroutine test_zero_pivots()
      !! The factorization completes if pivots vanish.
      real(dp) :: inverse2(2, 2), inverse3(3, 3)
      integer :: modified_pivots

      call get_inverse(reshape([zero, one, one, zero], [2, 2]), inverse2, modified_pivots)
      call assert_integer_equal(modified_pivots, 1, "zero pivot")
      call assert_true(all(abs(inverse2 - reshape([zero, one, one, zero], [2, 2])) < 1e-6_dp), &
                       "zero pivot solution")

      ! Singular, with an empty row
      call get_inverse(reshape([one, zero, zero, one, zero, one, zero, zero, one], [3, 3]), &
                       inverse3, modified_pivots)
      call assert_integer_equal(modified_pivots, 1, "empty row")
      call assert_true(all(abs(inverse3) < 1e9_dp), "empty row solution")
   end subroutine test_zero_pivots

end program test_ilu
