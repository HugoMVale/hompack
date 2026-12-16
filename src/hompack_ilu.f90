module hompack_ilu
!! Incomplete LU factorization without fill-in, ILU(0), used to precondition the iterative
!! solution of sparse linear systems.

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_sparse_matrix, only: csr_matrix
   implicit none
   private

   public :: new_ilu_factorization

   type, public :: ilu_factorization
   !! Factors `L` (with unit diagonal) and `U` such that `L*U` agrees with the matrix `A` in all
   !! the entries that `A` stores, and that have the same sparsity pattern.
   !!
   !! If elimination causes no fill-in (e.g. if `A` is tridiagonal or full), then `L*U = A`.
      integer :: modified_pivots = 0
         !! Number of negligible pivots that were replaced in the last factorization.
      real(dp), allocatable, private :: lu(:)
         !! Both factors, stored like the values of the matrix.
      integer, allocatable, private :: position(:)
         !! Position in `lu` of each column of the current row; zero if not stored.
   contains
      procedure :: factorize => ilu_factorization_factorize
      procedure :: solve => ilu_factorization_solve
   end type ilu_factorization

contains

   pure subroutine new_ilu_factorization(factorization, matrix, stat)
   !! Allocate the factorization of matrices with the sparsity pattern of `matrix`.
      type(ilu_factorization), intent(out) :: factorization
         !! Factorization.
      type(csr_matrix), intent(in) :: matrix
         !! Square matrix that stores all its diagonal entries.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      allocate (factorization%lu(size(matrix%values)), factorization%position(matrix%nrow), &
                stat=stat)

   end subroutine new_ilu_factorization

   pure subroutine ilu_factorization_factorize(self, matrix)
   !! Compute the incomplete factors.
   !!
   !! The factorization always completes: a pivot that is negligible compared to its row is
   !! replaced by a small number of the same sign. The factors are only an approximation, so
   !! this affects the rate of convergence of the iterative method, but not its solution.
      class(ilu_factorization), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix, with the pattern given to [[new_ilu_factorization]]; the columns of its rows
         !! must be sorted.

      real(dp), parameter :: small = sqrt(eps64)

      real(dp) :: factor, row_scale
      integer :: i, k, p, q, r

      self%modified_pivots = 0
      self%position = 0
      self%lu = matrix%values

      associate (lu => self%lu, position => self%position, row_ptr => matrix%row_ptr, &
                 col_ind => matrix%col_ind, diag => matrix%diag)

         do i = 1, matrix%nrow
            do p = row_ptr(i), row_ptr(i + 1) - 1
               position(col_ind(p)) = p
            end do
            row_scale = maxval(abs(lu(row_ptr(i):row_ptr(i + 1) - 1)))

            ! Eliminate the entries on the left of the diagonal
            do p = row_ptr(i), diag(i) - 1
               k = col_ind(p)
               factor = lu(p)/lu(diag(k))
               lu(p) = factor
               do q = diag(k) + 1, row_ptr(k + 1) - 1
                  r = position(col_ind(q))
                  if (r > 0) lu(r) = lu(r) - factor*lu(q)
               end do
            end do

            if (abs(lu(diag(i))) <= eps64*row_scale) then
               if (.not. row_scale > zero) row_scale = one
               lu(diag(i)) = sign(small*row_scale, lu(diag(i)))
               self%modified_pivots = self%modified_pivots + 1
            end if

            do p = row_ptr(i), row_ptr(i + 1) - 1
               position(col_ind(p)) = 0
            end do
         end do

      end associate

   end subroutine ilu_factorization_factorize

   pure subroutine ilu_factorization_solve(self, matrix, x)
   !! Solve `L*U*x = b`.
      class(ilu_factorization), intent(in) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix that was factorized. Only its sparsity pattern is used.
      real(dp), intent(inout), contiguous :: x(:)
         !! On input, the right-hand side `b`. On output, the solution. `Shape: (n)`.

      real(dp) :: total
      integer :: i, p

      do i = 1, matrix%nrow
         total = x(i)
         do p = matrix%row_ptr(i), matrix%diag(i) - 1
            total = total - self%lu(p)*x(matrix%col_ind(p))
         end do
         x(i) = total
      end do

      do i = matrix%nrow, 1, -1
         total = x(i)
         do p = matrix%diag(i) + 1, matrix%row_ptr(i + 1) - 1
            total = total - self%lu(p)*x(matrix%col_ind(p))
         end do
         x(i) = total/self%lu(matrix%diag(i))
      end do

   end subroutine ilu_factorization_solve

end module hompack_ilu
