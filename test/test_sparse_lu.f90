program test_sparse_lu
!! Test suite for the ordering of [[hompack_ordering]] and the factorization of
!! [[hompack_sparse_lu]].

   use hompack_kinds, only: dp, zero, one
   use hompack_ordering
   use hompack_sparse_lu
   use hompack_sparse_matrix
   use test_assertions
   use test_sparse_problems
   implicit none

   call test_simple_patterns()
   call test_random_matrices()
   call test_grid()
   call test_dense_border()
   call test_pivoting()
   call test_growth()
   call test_negligible_unknowns()
   call test_scaling()
   call test_extreme_scales()
   call test_singular()

   write (*, "(a)") "All sparse LU tests passed."

contains

   subroutine dense_to_matrix(dense, matrix)
      !! Store the nonzeros of a matrix.
      real(dp), intent(in) :: dense(:, :)
      type(csr_matrix), intent(out) :: matrix

      integer :: row_ptr(size(dense, 1) + 1)
      integer, allocatable :: col_ind(:), entry(:)
      real(dp), allocatable :: values(:)
      integer :: i, j, nnz, stat

      allocate (col_ind(count(abs(dense) > zero)), values(count(abs(dense) > zero)))
      nnz = 0
      row_ptr(1) = 1
      do i = 1, size(dense, 1)
         do j = 1, size(dense, 2)
            if (abs(dense(i, j)) > zero) then
               nnz = nnz + 1
               col_ind(nnz) = j
               values(nnz) = dense(i, j)
            end if
         end do
         row_ptr(i + 1) = nnz + 1
      end do
      call new_csr_matrix(matrix, size(dense, 1), size(dense, 2), row_ptr, col_ind, entry, stat)
      call assert_integer_equal(stat, 0, "matrix stat")
      matrix%values(entry) = values
   end subroutine dense_to_matrix

   subroutine check_order(matrix, expected_dense, message)
      !! Verify that the order is a permutation.
      type(csr_matrix), intent(in) :: matrix
      integer, intent(in) :: expected_dense
      character(len=*), intent(in) :: message

      integer :: order(matrix%nrow), times(matrix%nrow)
      integer :: k, ndense, stat

      call minimum_degree_order(matrix, order, ndense, stat)
      call assert_integer_equal(stat, 0, message//" order stat")
      call assert_integer_equal(ndense, expected_dense, message//" dense unknowns")
      times = 0
      do k = 1, matrix%nrow
         call assert_true(order(k) >= 1 .and. order(k) <= matrix%nrow, message//" order range")
         times(order(k)) = times(order(k)) + 1
      end do
      call assert_true(all(times == 1), message//" order permutation")
   end subroutine check_order

   subroutine check_solve(lu, matrix, message, tol)
      !! Factorize a matrix and solve a system with a known solution.
      type(sparse_lu), intent(inout) :: lu
      type(csr_matrix), intent(in) :: matrix
      character(len=*), intent(in) :: message
      real(dp), intent(in) :: tol

      real(dp), dimension(matrix%nrow) :: b, expected, x
      integer :: i, status

      expected = [(one + sin(3.0_dp*i), i=1, matrix%nrow)]
      call matrix%multiply(expected, b)
      call lu%factorize(matrix, status)
      call assert_integer_equal(status, LU_OK, message//" factorize")
      call lu%solve(matrix, b, x, status)
      call assert_integer_equal(status, LU_OK, message//" solve")
      call assert_vector_close(x, expected, tol, tol, message//" solution")
   end subroutine check_solve

   pure integer function shuffled(i)
      !! A permutation of the numbers from 1 to 30.
      integer, intent(in) :: i
      shuffled = mod(7*i, 31)
   end function shuffled

   subroutine test_simple_patterns()
      !! Patterns that can be factorized without any fill-in.
      integer, parameter :: n = 30
      real(dp) :: dense(n, n)
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: i, stat

      dense = zero
      do i = 1, n
         dense(i, i) = 4.0_dp
      end do
      call dense_to_matrix(dense, matrix)
      call check_order(matrix, 0, "diagonal")
      call new_sparse_lu(lu, matrix, stat)
      call assert_integer_equal(stat, 0, "diagonal stat")
      call check_solve(lu, matrix, "diagonal", 1e-15_dp)

      ! The first unknown is connected to all the others, which are not connected
      dense(1, :) = one
      dense(:, 1) = one
      dense(1, 1) = 40.0_dp
      call dense_to_matrix(dense, matrix)
      call check_order(matrix, 0, "arrow")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "arrow", 1e-13_dp)
      call assert_integer_equal(lu%nnz_l, n - 1, "arrow nnz of L")
      call assert_integer_equal(lu%nnz_u, n - 1, "arrow nnz of U")

      ! Tridiagonal, with the unknowns shuffled
      dense = zero
      do i = 1, n
         dense(shuffled(i), shuffled(i)) = 4.0_dp
         if (i < n) dense(shuffled(i), shuffled(i + 1)) = -one
         if (i > 1) dense(shuffled(i), shuffled(i - 1)) = -2.0_dp
      end do
      call dense_to_matrix(dense, matrix)
      call check_order(matrix, 0, "tridiagonal")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "tridiagonal", 1e-13_dp)
      call assert_integer_equal(lu%nnz_l, n - 1, "tridiagonal nnz of L")
      call assert_integer_equal(lu%nnz_u, n - 1, "tridiagonal nnz of U")

      ! Full, but too small to be considered dense
      do i = 1, n
         dense(:, i) = one/real(i, dp)
         dense(i, i) = 40.0_dp
      end do
      call dense_to_matrix(dense, matrix)
      call check_order(matrix, 0, "full")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "full", 1e-13_dp)
      call assert_integer_equal(lu%nnz_l, n*(n - 1)/2, "full nnz of L")

      call dense_to_matrix(dense(1:1, 1:1), matrix)
      call check_order(matrix, 0, "scalar")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "scalar", 1e-15_dp)
   end subroutine test_simple_patterns

   subroutine test_random_matrices()
      !! Matrices without any structure, with a diagonal that can vanish or be small.
      integer, parameter :: sizes(6) = [2, 5, 20, 60, 150, 300]
      real(dp), allocatable :: dense(:, :), noise(:, :)
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      character(len=32) :: message
      integer :: i, k, n, sample, seed_size, stat

      call random_seed(size=seed_size)
      call random_seed(put=[(17*i, i=1, seed_size)])

      do k = 1, size(sizes)
         n = sizes(k)
         allocate (dense(n, n), noise(n, n))
         do sample = 1, 10
            call random_number(noise)
            call random_number(dense)
            dense = merge(dense - 0.5_dp, zero, noise < 3.0_dp/n)
            ! Large elements on the other diagonal, so that the matrix is not singular
            do i = 1, n
               dense(i, n + 1 - i) = 5.0_dp
            end do
            write (message, "(a, i0, a, i0)") "random ", n, " ", sample
            call dense_to_matrix(dense, matrix)
            call new_sparse_lu(lu, matrix, stat)
            call assert_integer_equal(stat, 0, trim(message)//" stat")
            call check_solve(lu, matrix, trim(message), 1e-10_dp)
            ! The second factorization must not depend on the first
            matrix%values = matrix%values*2
            call check_solve(lu, matrix, trim(message)//" again", 1e-10_dp)
         end do
         deallocate (dense, noise)
      end do
   end subroutine test_random_matrices

   subroutine get_grid_matrix(m, bordered, matrix)
      !! Jacobian of the fold problem on a grid of `m` by `m` points, optionally with a full
      !! first row and column.
      integer, intent(in) :: m
      logical, intent(in) :: bordered
      type(csr_matrix), intent(out) :: matrix

      integer, allocatable :: row_ptr(:), col_ind(:), entry(:), rows(:), columns(:)
      real(dp), allocatable :: values(:), all_values(:)
      real(dp) :: drho_dlambda(m*m), x(m*m)
      integer :: i, n, p, q, stat

      n = m*m
      x = one
      call fold_pattern(n, row_ptr, col_ind)
      allocate (values(size(col_ind)))
      call fold_values(FOLD_A_MILD, 0.5_dp, x, row_ptr, col_ind, values, drho_dlambda)
      if (.not. bordered) then
         call new_csr_matrix(matrix, n, n, row_ptr, col_ind, entry, stat)
         matrix%values(entry) = values
         return
      end if

      allocate (rows(n + 2), columns(size(col_ind) + 2*n + 1))
      allocate (all_values(size(columns)), source=one)
      rows(1:2) = [1, n + 2]
      columns(1:n + 1) = [(i, i=1, n + 1)]
      p = n + 1
      do i = 1, n
         ! Much larger than the other elements, which must not attract the pivots
         p = p + 1
         columns(p) = 1
         all_values(p) = 1e8_dp
         do q = row_ptr(i), row_ptr(i + 1) - 1
            p = p + 1
            columns(p) = col_ind(q) + 1
            all_values(p) = values(q)
         end do
         rows(i + 2) = p + 1
      end do
      call new_csr_matrix(matrix, n + 1, n + 1, rows, columns, entry, stat)
      matrix%values(entry) = all_values
   end subroutine get_grid_matrix

   subroutine test_grid()
      !! The fill-in of a 5-point stencil is far below that of a band factorization.
      integer, parameter :: m = 40
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: stat

      call get_grid_matrix(m, .false., matrix)
      call check_order(matrix, 0, "grid")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "grid", 1e-10_dp)
      call assert_integer_equal(lu%nnz_l, lu%nnz_u, "grid symmetry")
      call assert_true(3*lu%nnz_l < m**3, "grid fill-in")
   end subroutine test_grid

   subroutine test_dense_border()
      !! A full row and column hardly add any fill-in.
      integer, parameter :: m = 40
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: nnz_l, stat

      call get_grid_matrix(m, .false., matrix)
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "no border", 1e-10_dp)
      nnz_l = lu%nnz_l
      call get_grid_matrix(m, .true., matrix)
      call check_order(matrix, 1, "border")
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "border", 1e-6_dp)
      call assert_true(lu%nnz_l <= nnz_l + m**2 + m, "border fill-in")
   end subroutine test_dense_border

   subroutine test_pivoting()
      !! Matrices that cannot be factorized without exchanging unknowns.
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: stat

      call dense_to_matrix(reshape([zero, one, one, zero], [2, 2]), matrix)
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "zero pivots", 1e-15_dp)

      call dense_to_matrix(reshape([1e-20_dp, one, one, one], [2, 2]), matrix)
      call new_sparse_lu(lu, matrix, stat)
      call check_solve(lu, matrix, "small pivot", 1e-14_dp)
   end subroutine test_pivoting

   subroutine test_growth()
      !! Matrices that are far from singular, but whose factors grow exponentially unless a
      !! dense unknown is eliminated early.
      integer, parameter :: sizes(4) = [60, 110, 150, 300]
      real(dp), parameter :: diagonals(3) = [0.7_dp, 0.5_dp, 0.1_dp]
      real(dp), allocatable :: dense(:, :)
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      character(len=32) :: message
      real(dp) :: h
      integer :: i, j, k, n, stat

      do k = 1, size(sizes)
         n = sizes(k)
         allocate (dense(n, n))

         ! Periodic chain, with a full row and column
         do j = 1, size(diagonals)
            dense = zero
            do i = 1, n
               dense(i, mod(i, n) + 1) = one
               dense(i, i) = dense(i, i) + diagonals(j)
               dense(i, n) = dense(i, n) + 0.3_dp
               dense(n, i) = dense(n, i) + 0.2_dp
            end do
            write (message, "(a, i0, a, f3.1)") "chain ", n, " ", diagonals(j)
            call dense_to_matrix(dense, matrix)
            call new_sparse_lu(lu, matrix, stat)
            call check_solve(lu, matrix, trim(message), 1e-12_dp)
         end do

         ! u' = -60*u + p, with an unknown p and a given mean of u
         dense = zero
         h = one/(n - 2)
         do i = 1, n - 2
            dense(i, i) = 30*h - one
            dense(i, i + 1) = 30*h + one
            dense(i, n) = -10*h
         end do
         dense(n - 1, n - 1) = one
         dense(n, :n - 1) = one/(n - 1)
         write (message, "(a, i0)") "mean ", n
         call dense_to_matrix(dense, matrix)
         call new_sparse_lu(lu, matrix, stat)
         call check_solve(lu, matrix, trim(message), 1e-12_dp)

         deallocate (dense)
      end do
   end subroutine test_growth

   subroutine test_negligible_unknowns()
      !! Unknowns that decay until they underflow do not make the solution inaccurate.
      integer, parameter :: n = 300
      real(dp), allocatable :: dense(:, :)
      real(dp) :: b(n), x(n)
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: i, k, stat, status

      allocate (dense(n, n), source=zero)
      do i = 1, n
         dense(i, i) = 100.0_dp
         if (i > 1) dense(i, i - 1) = -one
         if (i < n) dense(i, i + 1) = -one
      end do
      call dense_to_matrix(dense, matrix)
      call new_sparse_lu(lu, matrix, stat)
      call lu%factorize(matrix, status)
      call assert_integer_equal(status, LU_OK, "decay factorize")
      do k = 1, 2
         b = zero
         b(1) = merge(one, 1e-300_dp, k == 1)
         call lu%solve(matrix, b, x, status)
         call assert_integer_equal(status, LU_OK, "decay solve")
         call assert_real_close(x(1)/b(1), 0.0100010002_dp, 1e-10_dp, zero, "decay first unknown")
         call assert_real_close(x(2)/x(1), x(1)/b(1), zero, 1e-10_dp, "decay ratio")
      end do
   end subroutine test_negligible_unknowns

   subroutine test_scaling()
      !! The scale of the equations and unknowns is not mistaken for a singular matrix.
      integer, parameter :: n = 3
      real(dp), parameter :: row_scale(n) = [1e-30_dp, one, 1e20_dp]
      real(dp), parameter :: col_scale(n) = [1e15_dp, 1e-25_dp, one]
      real(dp) :: dense(n, n)
      real(dp), dimension(n) :: b, expected, x
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: i, stat, status

      dense = reshape([4.0_dp, 1.0_dp, 2.0_dp, 1.0_dp, 5.0_dp, 1.0_dp, 0.5_dp, 1.0_dp, 3.0_dp], &
                      [n, n])
      expected = [one, 2.0_dp, 3.0_dp]
      b = matmul(dense, expected)*row_scale
      do i = 1, n
         dense(i, :) = dense(i, :)*row_scale(i)*col_scale
      end do
      call dense_to_matrix(dense, matrix)
      call new_sparse_lu(lu, matrix, stat)
      call lu%factorize(matrix, status)
      call assert_integer_equal(status, LU_OK, "scaled factorize")
      call lu%solve(matrix, b, x, status)
      call assert_integer_equal(status, LU_OK, "scaled solve")
      call assert_vector_close(x*col_scale, expected, 1e-14_dp, zero, "scaled solution")
   end subroutine test_scaling

   subroutine test_extreme_scales()
      !! The results do not depend on the size of the matrix or of the right-hand side, up to the
      !! largest and smallest numbers.
      real(dp), parameter :: scales(6) = [huge(one)/4, 1e300_dp, 1e150_dp, 1e-150_dp, &
                                          1e-300_dp, 4*tiny(one)]
      real(dp), parameter :: regular(2, 2) = reshape([one, one, one, -one], [2, 2])
      real(dp), parameter :: nearly_singular(2, 2) = &
                             reshape([one, one, one, one - 2.0_dp**(-51)], [2, 2])
      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      real(dp) :: x(2)
      character(len=32) :: message
      integer :: i, j, stat, status

      do i = 1, size(scales)
         write (message, "(a, es8.1)") "scale ", scales(i)
         call check_singular(scales(i)*nearly_singular, trim(message)//" singular")
         call dense_to_matrix(scales(i)*regular, matrix)
         call new_sparse_lu(lu, matrix, stat)
         call lu%factorize(matrix, status)
         call assert_integer_equal(status, LU_OK, trim(message)//" factorize")

         ! The solution is [1, 2]
         call lu%solve(matrix, scales(i)*[3.0_dp, -one], x, status)
         call assert_integer_equal(status, LU_OK, trim(message)//" solve")
         call assert_vector_close(x, [one, 2.0_dp], 1e-15_dp, zero, trim(message)//" solution")
      end do

      ! A matrix and a right-hand side of different sizes
      do j = 1, 2
         call dense_to_matrix(merge(1e-200_dp, 1e200_dp, j == 1)*regular, matrix)
         call new_sparse_lu(lu, matrix, stat)
         call lu%factorize(matrix, status)
         call lu%solve(matrix, [3.0_dp, -one], x, status)
         call assert_integer_equal(status, LU_OK, "other scale solve")
         x = x*merge(1e-200_dp, 1e200_dp, j == 1)
         call assert_vector_close(x, [one, 2.0_dp], 1e-14_dp, zero, "other scale solution")
      end do

      ! The solution cannot be represented
      call dense_to_matrix(1e-200_dp*regular, matrix)
      call lu%factorize(matrix, status)
      call lu%solve(matrix, 1e200_dp*[3.0_dp, -one], x, status)
      call assert_integer_equal(status, LU_INACCURATE, "overflow")
   end subroutine test_extreme_scales

   subroutine check_singular(dense, message)
      real(dp), intent(in) :: dense(:, :)
      character(len=*), intent(in) :: message

      type(csr_matrix) :: matrix
      type(sparse_lu) :: lu
      integer :: stat, status

      call dense_to_matrix(dense, matrix)
      call new_sparse_lu(lu, matrix, stat)
      call lu%factorize(matrix, status)
      call assert_integer_equal(status, LU_SINGULAR, message)
   end subroutine check_singular

   subroutine test_singular()
      integer, parameter :: n = 40
      real(dp) :: dense(n, n)
      integer :: i

      call check_singular(reshape([one, zero, one, zero], [2, 2]), "empty row")
      call check_singular(reshape([one, one, zero, zero], [2, 2]), "empty column")
      call check_singular(reshape([one, one, one, one], [2, 2]), "equal rows")

      ! Each row adds up to zero, up to rounding errors
      call random_number(dense)
      do i = 1, n
         dense(i, i) = dense(i, i) - sum(dense(i, :))
      end do
      call check_singular(dense, "zero row sums")
   end subroutine test_singular

end program test_sparse_lu
