program test_sparse_matrix
!! Test suite for the sparse matrices of [[hompack_sparse_matrix]].

   use hompack_kinds, only: dp, zero
   use hompack_sparse_matrix
   use test_assertions
   use test_sparse_problems
   implicit none

   real(dp), parameter :: tol = 1.0e-14_dp

   ! [ .  3  1  . ]
   ! [ .  .  .  . ]
   ! [ 5  .  4  2 ]
   integer, parameter :: nrow = 3, ncol = 4
   integer, parameter :: row_ptr(nrow + 1) = [1, 3, 3, 6]
   integer, parameter :: col_ind(5) = [3, 2, 4, 1, 3]
   real(dp), parameter :: values(5) = [1.0_dp, 3.0_dp, 2.0_dp, 5.0_dp, 4.0_dp]

   call test_sorted_pattern()
   call test_added_diagonal()
   call test_coupled_pattern()
   call test_invalid_patterns()
   call test_coloring()

   write (*, "(a)") "All sparse matrix tests passed."

contains

   subroutine check_matrix(matrix, expected, message)
      !! Verify the order of the columns, the diagonal, the values and the product.
      type(csr_matrix), intent(in) :: matrix
      real(dp), intent(in) :: expected(:, :)
      character(len=*), intent(in) :: message

      real(dp) :: dense(size(expected, 1), size(expected, 2))
      real(dp) :: x(size(expected, 2)), y(size(expected, 1))
      integer :: i, p

      do i = 1, matrix%nrow
         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 2
            call assert_true(matrix%col_ind(p) < matrix%col_ind(p + 1), message//" order")
         end do
      end do

      do i = 1, size(matrix%diag)
         p = matrix%diag(i)
         if (p == 0) cycle
         call assert_true(p >= matrix%row_ptr(i) .and. p < matrix%row_ptr(i + 1), &
                          message//" diagonal row")
         call assert_integer_equal(matrix%col_ind(p), i, message//" diagonal column")
      end do

      call csr_to_dense(matrix%row_ptr, matrix%col_ind, matrix%values, dense)
      call assert_true(all(abs(dense - expected) <= zero), message//" values")

      x = [(cos(real(i, dp)), i=1, size(x))]
      call matrix%multiply(x, y)
      call assert_vector_close(y, matmul(expected, x), tol, tol, message//" product")
   end subroutine check_matrix

   subroutine test_sorted_pattern()
      type(csr_matrix) :: matrix
      integer, allocatable :: entry(:)
      real(dp) :: dense(nrow, ncol)
      integer :: stat

      call new_csr_matrix(matrix, nrow, ncol, row_ptr, col_ind, entry, stat)
      call assert_integer_equal(stat, 0, "sorted stat")
      call assert_integer_equal(size(matrix%values), size(values), "sorted nnz")
      call assert_true(all(matrix%diag == [0, 0, 4]), "sorted diagonal")
      matrix%values(entry) = values
      call csr_to_dense(row_ptr, col_ind, values, dense)
      call check_matrix(matrix, dense, "sorted")
   end subroutine test_sorted_pattern

   subroutine test_added_diagonal()
      type(csr_matrix) :: matrix
      integer, allocatable :: entry(:)
      real(dp) :: dense(nrow, ncol)
      integer :: i, stat

      call new_csr_matrix(matrix, nrow, ncol, row_ptr, col_ind, entry, stat, &
                          add_diagonal=.true.)
      call assert_integer_equal(stat, 0, "diagonal stat")
      call assert_integer_equal(size(matrix%values), size(values) + 2, "diagonal nnz")
      call assert_true(all(matrix%diag > 0), "diagonal stored")
      matrix%values(entry) = values
      matrix%values(matrix%diag) = matrix%values(matrix%diag) + 10.0_dp
      call csr_to_dense(row_ptr, col_ind, values, dense)
      do i = 1, nrow
         dense(i, i) = dense(i, i) + 10.0_dp
      end do
      call check_matrix(matrix, dense, "diagonal")
   end subroutine test_added_diagonal

   subroutine test_coupled_pattern()
      !! A pattern with a missing diagonal entry and a dense row.
      type(csr_matrix) :: matrix
      integer, allocatable :: entry(:)
      real(dp) :: coupled(COUPLED_NNZ), dense(COUPLED_N, COUPLED_N)
      integer :: stat

      call coupled_values(COUPLED_X0, coupled)
      call csr_to_dense(COUPLED_ROW_PTR, COUPLED_COL_IND, coupled, dense)
      call new_csr_matrix(matrix, COUPLED_N, COUPLED_N, COUPLED_ROW_PTR, COUPLED_COL_IND, &
                          entry, stat, add_diagonal=.true.)
      call assert_integer_equal(stat, 0, "coupled stat")
      call assert_true(all(matrix%diag > 0), "coupled diagonal stored")
      matrix%values(entry) = coupled
      call check_matrix(matrix, dense, "coupled")
   end subroutine test_coupled_pattern

   subroutine test_invalid_patterns()
      character(len=:), allocatable :: message
      integer :: stat

      call check_csr_pattern(nrow, ncol, row_ptr, col_ind, message, stat)
      call assert_integer_equal(stat, 0, "pattern stat")
      call assert_true(.not. allocated(message), "valid pattern")

      call check_error(row_ptr(:nrow), col_ind, "one element more")
      call check_error([0, 2, 2, 5], col_ind, "start at 1")
      call check_error([1, 3, 2, 6], col_ind, "not decrease; see row 2")
      call check_error([1, 3, 3, 5], col_ind, "size of `col_ind`")
      call check_error([1, 3, 3, 7], col_ind, "size of `col_ind`")
      call check_error(row_ptr, [3, 2, 0, 1, 3], "out of range in row 3")
      call check_error(row_ptr, [3, 5, 4, 1, 3], "out of range in row 1")
      call check_error(row_ptr, [3, 2, 4, 1, 4], "repeated column in row 3")

      ! The same patterns numbered from 0, as in C
      call check_csr_pattern(nrow, ncol, row_ptr - 1, col_ind - 1, message, stat, base=0)
      call assert_true(.not. allocated(message), "valid pattern, base 0")
      call check_error(row_ptr, col_ind, "start at 0", base=0)
      call check_error([0, 2, 1, 5], col_ind - 1, "not decrease; see row 1", base=0)
      call check_error([0, 2, 2, 4], col_ind - 1, "size of `col_ind`", base=0)
      call check_error(row_ptr - 1, [2, 1, -1, 0, 2], "out of range in row 2", base=0)
      call check_error(row_ptr - 1, [2, 4, 3, 0, 2], "out of range in row 0", base=0)
      call check_error(row_ptr - 1, [2, 1, 3, 0, 3], "repeated column in row 2", base=0)

      ! Row numbers with several digits
      call check_wide_row(9)
      call check_wide_row(10)
      call check_wide_row(1203)
      call check_wide_row(100000)
   end subroutine test_invalid_patterns

   subroutine check_wide_row(row)
      !! Check the message about an invalid column in a given row of a diagonal matrix.
      integer, intent(in) :: row

      character(len=:), allocatable :: message
      character(len=12) :: number
      integer :: columns(row), i, stat

      columns = [(i, i=1, row)]
      columns(row) = row + 1
      write (number, "(i0)") row
      call check_csr_pattern(row, row, [(i, i=1, row + 1)], columns, message, stat)
      call assert_true(allocated(message), "invalid column in row "//number)
      call assert_true(message == "`col_ind` is out of range in row "//trim(number), &
                       "message: "//message)
   end subroutine check_wide_row

   subroutine check_error(bad_row_ptr, bad_col_ind, expected, base)
      integer, intent(in), contiguous :: bad_row_ptr(:)
      integer, intent(in), contiguous :: bad_col_ind(:)
      character(len=*), intent(in) :: expected
      integer, intent(in), optional :: base

      character(len=:), allocatable :: message
      integer :: stat

      call check_csr_pattern(nrow, ncol, bad_row_ptr, bad_col_ind, message, stat, base)
      call assert_true(allocated(message), "invalid pattern: "//expected)
      call assert_true(index(message, expected) > 0, "message: "//expected)
   end subroutine check_error

   subroutine test_coloring()
      integer, allocatable :: fold_row_ptr(:), fold_col_ind(:)
      integer :: i, ncolor

      ! Tridiagonal, with the minimum number of colors
      call check_coloring(5, [1, 3, 6, 9, 12, 14], [1, 2, 1, 2, 3, 2, 3, 4, 3, 4, 5, 4, 5], &
                          ncolor)
      call assert_integer_equal(ncolor, 3, "tridiagonal colors")

      ! Diagonal, and empty
      call check_coloring(4, [1, 2, 3, 4, 5], [1, 2, 3, 4], ncolor)
      call assert_integer_equal(ncolor, 1, "diagonal colors")
      call check_coloring(2, [1, 1, 1], [integer ::], ncolor)
      call assert_integer_equal(ncolor, 1, "empty colors")

      ! A full row needs one color per column
      call check_coloring(4, [1, 5, 6, 7, 8], [(i, i=1, 4), 2, 3, 4], ncolor)
      call assert_integer_equal(ncolor, 4, "full row colors")

      call check_coloring(COUPLED_N, COUPLED_ROW_PTR, COUPLED_COL_IND, ncolor)
      call check_coloring(ncol, row_ptr, col_ind, ncolor)

      ! The number of colors does not grow with the grid
      call fold_pattern(400, fold_row_ptr, fold_col_ind)
      call check_coloring(400, fold_row_ptr, fold_col_ind, ncolor)
      call assert_true(ncolor <= 8, "fold colors")
   end subroutine test_coloring

   subroutine check_coloring(nc, rows, columns, ncolor)
      !! Verify that the columns of each row have different colors.
      integer, intent(in) :: nc
      integer, intent(in), contiguous :: rows(:)
      integer, intent(in), contiguous :: columns(:)
      integer, intent(out) :: ncolor

      integer :: color(nc), i, p, stat
      logical :: used(nc)

      call color_columns(nc, rows, columns, color, ncolor, stat)
      call assert_integer_equal(stat, 0, "coloring stat")
      call assert_true(all(color >= 1 .and. color <= ncolor), "color range")
      do i = 1, size(rows) - 1
         used = .false.
         do p = rows(i), rows(i + 1) - 1
            call assert_true(.not. used(color(columns(p))), "colors are different")
            used(color(columns(p))) = .true.
         end do
      end do
   end subroutine check_coloring

end program test_sparse_matrix
