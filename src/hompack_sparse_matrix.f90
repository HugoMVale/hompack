module hompack_sparse_matrix
!! Sparse matrices in compressed sparse row (CSR) format.
!!
!! The nonzeros of row `i` are `values(row_ptr(i):row_ptr(i+1)-1)`, and `col_ind` holds their
!! columns. Indices start at 1. The pattern given by the user can have the columns of a row in
!! any order, and does not need to include the diagonal. In a [[csr_matrix]], the columns are
!! sorted.

   use hompack_kinds, only: dp, zero
   implicit none
   private

   public :: new_csr_matrix, check_csr_pattern, color_columns, transpose_pattern

   type, public :: csr_matrix
   !! Sparse matrix in CSR format, with the columns of each row in increasing order.
      integer :: nrow = 0
         !! Number of rows.
      integer :: ncol = 0
         !! Number of columns.
      integer, allocatable :: row_ptr(:)
         !! Position of the first nonzero of each row. `Shape: (nrow+1)`.
      integer, allocatable :: col_ind(:)
         !! Column of each nonzero. `Shape: (nnz)`.
      real(dp), allocatable :: values(:)
         !! Value of each nonzero. `Shape: (nnz)`.
      integer, allocatable :: diag(:)
         !! Position of each diagonal entry; zero if it is not stored.
         !! `Shape: (min(nrow, ncol))`.
   contains
      procedure :: multiply => csr_matrix_multiply
   end type csr_matrix

contains

   pure subroutine check_csr_pattern(nrow, ncol, row_ptr, col_ind, message, stat, base)
   !! Check that a sparsity pattern is valid.
      integer, intent(in) :: nrow
         !! Number of rows.
      integer, intent(in) :: ncol
         !! Number of columns.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row, and one past the last nonzero.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero, in any order within a row.
      character(len=:), allocatable, intent(out) :: message
         !! Description of the first error; not allocated if the pattern is valid.
      integer, intent(out) :: stat
         !! Allocation status: zero on success. Otherwise, the pattern was not checked.
      integer, intent(in), optional :: base
         !! Number of the first row and column, and of the first nonzero: 1 (default) in
         !! Fortran, or 0 in C.

      integer, allocatable :: last_row(:)
      integer :: base_, i, j, p

      stat = 0
      base_ = 1
      if (present(base)) base_ = base

      if (size(row_ptr) /= nrow + 1) then
         message = "`row_ptr` must have one element more than the number of rows"
         return
      end if
      if (row_ptr(1) /= base_) then
         message = "`row_ptr` must start at "//trim(to_string(base_))
         return
      end if
      do i = 1, nrow
         if (row_ptr(i + 1) < row_ptr(i)) then
            message = "`row_ptr` must not decrease; see row "//trim(to_string(i - 1 + base_))
            return
         end if
      end do
      if (row_ptr(nrow + 1) - base_ /= size(col_ind)) then
         message = "the last element of `row_ptr` must be the size of `col_ind` plus "// &
                   trim(to_string(base_))
         return
      end if

      allocate (last_row(ncol), source=0, stat=stat)
      if (stat /= 0) return
      do i = 1, nrow
         do p = row_ptr(i) - base_ + 1, row_ptr(i + 1) - base_
            if (col_ind(p) < base_ .or. col_ind(p) > ncol - 1 + base_) then
               message = "`col_ind` is out of range in row "//trim(to_string(i - 1 + base_))
               return
            end if
            j = col_ind(p) - base_ + 1
            if (last_row(j) == i) then
               message = "`col_ind` has a repeated column in row "//trim(to_string(i - 1 + base_))
               return
            end if
            last_row(j) = i
         end do
      end do

   end subroutine check_csr_pattern

   pure subroutine new_csr_matrix(matrix, nrow, ncol, row_ptr, col_ind, entry, stat, add_diagonal)
   !! Create a matrix with a given sparsity pattern, which must be valid (see
   !! [[check_csr_pattern]]), and with all values set to zero.
   !!
   !! Entry `p` of the given pattern is stored in `matrix%values(entry(p))`. The time is linear
   !! in the number of nonzeros.
      type(csr_matrix), intent(out) :: matrix
         !! Matrix with the sorted pattern.
      integer, intent(in) :: nrow
         !! Number of rows.
      integer, intent(in) :: ncol
         !! Number of columns.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row. `Shape: (nrow+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero, in any order within a row. `Shape: (nnz)`.
      integer, allocatable, intent(out) :: entry(:)
         !! Position in the matrix of each entry of the given pattern. `Shape: (nnz)`.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.
      logical, intent(in), optional :: add_diagonal
         !! Whether to also store the diagonal entries that the pattern does not include.

      integer, allocatable :: col_ptr(:), row_ind(:), position(:), next(:)
      logical, allocatable :: has_diagonal(:)
      integer :: i, j, p, q, nnz, ndiag, nnz_matrix

      ndiag = min(nrow, ncol)
      nnz = size(col_ind)
      allocate (has_diagonal(ndiag), next(nrow), entry(nnz), matrix%row_ptr(nrow + 1), &
                matrix%diag(ndiag), stat=stat)
      if (stat /= 0) return

      has_diagonal = .true.
      if (present(add_diagonal)) then
         if (add_diagonal) then
            do i = 1, ndiag
               has_diagonal(i) = any(col_ind(row_ptr(i):row_ptr(i + 1) - 1) == i)
            end do
         end if
      end if

      nnz_matrix = nnz + count(.not. has_diagonal)
      allocate (matrix%col_ind(nnz_matrix), matrix%values(nnz_matrix), stat=stat)
      if (stat /= 0) return
      matrix%nrow = nrow
      matrix%ncol = ncol
      matrix%values = zero
      matrix%diag = 0

      matrix%row_ptr(1) = 1
      do i = 1, nrow
         matrix%row_ptr(i + 1) = matrix%row_ptr(i) + row_ptr(i + 1) - row_ptr(i)
         if (i <= ndiag) then
            if (.not. has_diagonal(i)) matrix%row_ptr(i + 1) = matrix%row_ptr(i + 1) + 1
         end if
      end do

      ! Going through the pattern by columns fills each row in increasing order
      call transpose_pattern(ncol, row_ptr, col_ind, col_ptr, row_ind, position, stat)
      if (stat /= 0) return
      next = matrix%row_ptr(1:nrow)
      do j = 1, ncol
         do q = col_ptr(j), col_ptr(j + 1) - 1
            i = row_ind(q)
            p = next(i)
            next(i) = p + 1
            matrix%col_ind(p) = j
            entry(position(q)) = p
            if (i == j) matrix%diag(j) = p
         end do
         if (j <= ndiag) then
            if (.not. has_diagonal(j)) then
               matrix%col_ind(next(j)) = j
               matrix%diag(j) = next(j)
               next(j) = next(j) + 1
            end if
         end if
      end do

   end subroutine new_csr_matrix

   pure subroutine csr_matrix_multiply(self, x, y)
   !! Compute `y = A*x`.
      class(csr_matrix), intent(in) :: self
         !! Matrix `A`.
      real(dp), intent(in), contiguous :: x(:)
         !! Vector. `Shape: (ncol)`.
      real(dp), intent(out), contiguous :: y(:)
         !! Product. `Shape: (nrow)`.

      real(dp) :: total
      integer :: i, p

      do i = 1, self%nrow
         total = zero
         do p = self%row_ptr(i), self%row_ptr(i + 1) - 1
            total = total + self%values(p)*x(self%col_ind(p))
         end do
         y(i) = total
      end do

   end subroutine csr_matrix_multiply

   pure subroutine color_columns(ncol, row_ptr, col_ind, color, ncolor, stat)
   !! Assign a color to each column, such that two columns with a nonzero in the same row have
   !! different colors.
   !!
   !! All columns of the same color can then be approximated with a single finite difference,
   !! so that a sparse Jacobian needs `ncolor` function evaluations, instead of `ncol` (Curtis,
   !! Powell and Reid, 1974). The columns are colored in order, each with the first color that
   !! is available, so `ncolor` is not necessarily the minimum.
      integer, intent(in) :: ncol
         !! Number of columns.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row. `Shape: (nrow+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero. `Shape: (nnz)`.
      integer, intent(out), contiguous :: color(:)
         !! Color of each column, from 1 to `ncolor`. `Shape: (ncol)`.
      integer, intent(out) :: ncolor
         !! Number of colors.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      integer, allocatable :: col_ptr(:), row_ind(:), position(:), used_by(:)
      integer :: c, i, j, p, q

      color = 0
      ncolor = 0
      call transpose_pattern(ncol, row_ptr, col_ind, col_ptr, row_ind, position, stat)
      if (stat /= 0) return
      allocate (used_by(0:ncol), source=0, stat=stat)
      if (stat /= 0) return

      do j = 1, ncol
         ! Mark the colors of the columns that share a row with column `j`
         do q = col_ptr(j), col_ptr(j + 1) - 1
            i = row_ind(q)
            do p = row_ptr(i), row_ptr(i + 1) - 1
               used_by(color(col_ind(p))) = j
            end do
         end do
         c = 1
         do while (used_by(c) == j)
            c = c + 1
         end do
         color(j) = c
         ncolor = max(ncolor, c)
      end do

   end subroutine color_columns

   pure subroutine transpose_pattern(ncol, row_ptr, col_ind, col_ptr, row_ind, position, stat)
   !! Get the pattern by columns, with the rows of each column in increasing order.
      integer, intent(in) :: ncol
         !! Number of columns.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row. `Shape: (nrow+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero. `Shape: (nnz)`.
      integer, allocatable, intent(out) :: col_ptr(:)
         !! Position of the first nonzero of each column. `Shape: (ncol+1)`.
      integer, allocatable, intent(out) :: row_ind(:)
         !! Row of each nonzero. `Shape: (nnz)`.
      integer, allocatable, intent(out) :: position(:)
         !! Position of each nonzero in the pattern by rows. `Shape: (nnz)`.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      integer, allocatable :: next(:)
      integer :: i, j, p

      allocate (col_ptr(ncol + 1), next(ncol), row_ind(size(col_ind)), &
                position(size(col_ind)), stat=stat)
      if (stat /= 0) return

      col_ptr = 0
      do p = 1, size(col_ind)
         col_ptr(col_ind(p) + 1) = col_ptr(col_ind(p) + 1) + 1
      end do
      col_ptr(1) = 1
      do j = 1, ncol
         col_ptr(j + 1) = col_ptr(j) + col_ptr(j + 1)
      end do

      next = col_ptr(1:ncol)
      do i = 1, size(row_ptr) - 1
         do p = row_ptr(i), row_ptr(i + 1) - 1
            j = col_ind(p)
            row_ind(next(j)) = i
            position(next(j)) = p
            next(j) = next(j) + 1
         end do
      end do

   end subroutine transpose_pattern

   pure function to_string(i) result(string)
   !! Convert an integer to a string. An internal `write` is not used, because the I/O library of
   !! gfortran is not free of data races between threads.
      integer, intent(in) :: i
      character(len=12) :: string

      character(len=12) :: digits
      integer :: first, rest

      ! The remainders are taken from a negative number, so that '-huge(i) - 1' is also valid
      digits = ""
      first = len(digits) + 1
      rest = i
      if (i > 0) rest = -i
      do
         first = first - 1
         digits(first:first) = achar(iachar("0") - mod(rest, 10))
         rest = rest/10
         if (rest == 0) exit
      end do
      if (i < 0) then
         first = first - 1
         digits(first:first) = "-"
      end if
      string = digits(first:)

   end function to_string

end module hompack_sparse_matrix
