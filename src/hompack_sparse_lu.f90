module hompack_sparse_lu
!! LU factorization of sparse matrices, for the direct solution of linear systems.

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_sparse_matrix, only: csr_matrix
   use hompack_ordering, only: minimum_degree_order
   implicit none
   private

   public :: new_sparse_lu

   integer, parameter, public :: LU_OK = 0
      !! Success.
   integer, parameter, public :: LU_SINGULAR = 1
      !! The matrix is singular to working precision.
   integer, parameter, public :: LU_INACCURATE = 2
      !! The solution is not accurate.
   integer, parameter, public :: LU_MEMORY_ERROR = 3
      !! A memory allocation failed.

   real(dp), parameter :: DIAGONAL_TOL = 1.0e-3_dp
      !! Smallest diagonal element accepted as a pivot, relative to the largest candidate.
   real(dp), parameter :: SPARSE_TOL = 1.0e-5_dp
      !! Smallest element accepted as a pivot instead of one of a dense unknown, relative to
      !! the largest element of the equation.
   real(dp), parameter :: MAX_CONDITION = 0.01_dp/eps64
      !! Condition number above which a matrix is considered singular.
   real(dp), parameter :: MAX_ERROR = 1.0e-8_dp
      !! Largest backward error of an acceptable solution.
   integer, parameter :: MAX_REFINEMENTS = 5
      !! Maximum number of steps of iterative refinement.

   type, public :: sparse_lu
   !! Factorization of a square matrix `A`, stored by rows. The equations are eliminated in an
   !! order that is chosen once, from the sparsity pattern, to reduce the fill-in. At each step,
   !! the unknown to eliminate is chosen among those of the equation, from the values. The one
   !! on the diagonal is preferred, because it agrees with the order of the equations.
   !!
   !! With `B` the matrix `A` after scaling its columns and permuting both its rows and
   !! columns, the factors are such that `B^T = L*U`, with a unit diagonal in `L`. Both are
   !! stored by columns, so column `k` is found from equation `k` and the previous columns
   !! (Gilbert and Peierls, 1988), in a time proportional to the number of operations.
      integer :: n = 0
         !! Order of the matrix.
      integer :: nnz_l = 0
         !! Number of nonzeros of `L`, without the diagonal.
      integer :: nnz_u = 0
         !! Number of nonzeros of `U`, without the diagonal.
      integer, allocatable, private :: equation(:)
         !! Equation eliminated at each step. `Shape: (n)`.
      integer, allocatable, private :: unknown(:)
         !! Unknown eliminated at each step. `Shape: (n)`.
      integer, allocatable, private :: step(:)
         !! Step at which each unknown is eliminated; zero if it has not been. `Shape: (n)`.
      logical, allocatable, private :: is_dense(:)
         !! Whether each unknown, and the equation with the same number, is connected to a
         !! large part of the others. `Shape: (n)`.
      real(dp), allocatable, private :: scale(:)
         !! Largest absolute value of each column of `A`. `Shape: (n)`.
      integer, allocatable, private :: l_ptr(:), u_ptr(:)
         !! Position of the first nonzero of each column of `L` and `U`. `Shape: (n+1)`.
      integer, allocatable, private :: l_ind(:)
         !! Unknown of each nonzero of `L`.
      integer, allocatable, private :: u_ind(:)
         !! Step of each nonzero of `U`.
      real(dp), allocatable, private :: l_val(:), u_val(:)
         !! Values of the nonzeros of `L` and `U`.
      real(dp), allocatable, private :: pivot(:)
         !! Diagonal of `U`. `Shape: (n)`.
      integer, allocatable, private :: pattern(:), stack(:), next(:), visited(:)
         !! Workspace for the search of the nonzeros of a column. `Shape: (n)`.
      real(dp), allocatable, private :: column(:)
         !! Values of the column that is being eliminated, zero otherwise. `Shape: (n)`.
      real(dp), allocatable, private :: residual(:), correction(:)
         !! Right-hand side and solution of `solve_residual`. `Shape: (n)`.
      real(dp), allocatable, private :: y(:)
         !! Workspace. `Shape: (n)`.
   contains
      procedure :: factorize => sparse_lu_factorize
      procedure :: solve => sparse_lu_solve
      procedure, private :: find_pattern => sparse_lu_find_pattern
      procedure, private :: choose_pivot => sparse_lu_choose_pivot
      procedure, private :: solve_residual => sparse_lu_solve_residual
      procedure, private :: is_singular => sparse_lu_is_singular
   end type sparse_lu

contains

   subroutine new_sparse_lu(lu, matrix, stat)
   !! Choose the order of the equations, and allocate the factorization of matrices with the
   !! sparsity pattern of `matrix`.
      type(sparse_lu), intent(out) :: lu
         !! Factorization.
      type(csr_matrix), intent(in) :: matrix
         !! Square matrix. Only its sparsity pattern is used.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      integer :: n, ndense, nnz

      n = matrix%nrow
      nnz = size(matrix%col_ind)
      lu%n = n
      allocate (lu%equation(n), lu%unknown(n), lu%step(n), lu%l_ptr(n + 1), lu%u_ptr(n + 1), &
                lu%pattern(n), lu%stack(n), lu%next(n), lu%visited(n), lu%l_ind(2*nnz + n), &
                lu%u_ind(2*nnz + n), source=0, stat=stat)
      if (stat /= 0) return
      allocate (lu%scale(n), lu%pivot(n), lu%column(n), lu%y(n), lu%residual(n), &
                lu%correction(n), lu%l_val(2*nnz + n), lu%u_val(2*nnz + n), source=zero, &
                stat=stat)
      if (stat /= 0) return
      allocate (lu%is_dense(n), source=.false., stat=stat)
      if (stat /= 0) return

      call minimum_degree_order(matrix, lu%equation(:), ndense, stat)
      if (stat /= 0) return
      lu%is_dense(lu%equation(n - ndense + 1:)) = .true.

   end subroutine new_sparse_lu

   subroutine sparse_lu_factorize(self, matrix, status)
   !! Compute the factors.
      class(sparse_lu), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix, with the pattern given to [[new_sparse_lu]].
      integer, intent(out) :: status
         !! `LU_OK`, `LU_SINGULAR` or `LU_MEMORY_ERROR`.

      real(dp) :: largest, value
      integer :: first, i, j, k, p, q, s, stat

      status = LU_SINGULAR
      self%scale = zero
      do p = 1, size(matrix%values)
         j = matrix%col_ind(p)
         self%scale(j) = max(self%scale(j), abs(matrix%values(p)))
      end do
      if (.not. all(self%scale > zero)) return

      self%step = 0
      self%visited = 0
      self%column = zero
      self%nnz_l = 0
      self%nnz_u = 0
      self%l_ptr(1) = 1
      self%u_ptr(1) = 1

      do k = 1, self%n

         call reserve(self%l_ind, self%l_val, self%nnz_l, self%n, stat)
         if (stat == 0) call reserve(self%u_ind, self%u_val, self%nnz_u, self%n, stat)
         if (stat /= 0) then
            status = LU_MEMORY_ERROR
            return
         end if

         i = self%equation(k)
         call self%find_pattern(matrix, k, first)

         largest = zero
         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 1
            j = matrix%col_ind(p)
            self%column(j) = matrix%values(p)/self%scale(j)
            if (.not. self%is_dense(j)) largest = max(largest, abs(self%column(j)))
         end do

         ! Eliminate the unknowns of the previous steps
         associate (column => self%column, l_ind => self%l_ind, l_val => self%l_val)
            do q = first, self%n
               j = self%pattern(q)
               s = self%step(j)
               if (s == 0) cycle
               value = column(j)
               do p = self%l_ptr(s), self%l_ptr(s + 1) - 1
                  column(l_ind(p)) = column(l_ind(p)) - l_val(p)*value
               end do
               self%nnz_u = self%nnz_u + 1
               self%u_ind(self%nnz_u) = s
               self%u_val(self%nnz_u) = value
               column(j) = zero
            end do
         end associate

         j = self%choose_pivot(i, first, largest)
         if (j == 0) return
         self%unknown(k) = j
         self%step(j) = k
         self%pivot(k) = self%column(j)
         self%column(j) = zero

         do q = first, self%n
            j = self%pattern(q)
            if (self%step(j) /= 0) cycle
            self%nnz_l = self%nnz_l + 1
            self%l_ind(self%nnz_l) = j
            self%l_val(self%nnz_l) = self%column(j)/self%pivot(k)
            self%column(j) = zero
         end do

         self%l_ptr(k + 1) = self%nnz_l + 1
         self%u_ptr(k + 1) = self%nnz_u + 1

      end do

      if (.not. self%is_singular(matrix)) status = LU_OK

   end subroutine sparse_lu_factorize

   pure subroutine sparse_lu_find_pattern(self, matrix, k, first)
   !! Find the unknowns of equation `k` after the elimination of the previous steps: those that
   !! can be reached from the unknowns of the original equation in the graph of `L`. They are
   !! stored in `pattern(first:n)`, in an order such that eliminating one only changes those
   !! after it.
      class(sparse_lu), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix to factorize.
      integer, intent(in) :: k
         !! Current step.
      integer, intent(out) :: first
         !! Position of the first unknown in `pattern`.

      integer :: depth, i, j, last, p, q

      first = self%n + 1
      i = self%equation(k)

      associate (stack => self%stack, next => self%next, visited => self%visited, &
                 step => self%step, l_ptr => self%l_ptr, l_ind => self%l_ind)

         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 1

            ! Depth-first search. 'next' is the position in 'L' where the search continues
            j = matrix%col_ind(p)
            if (visited(j) == k) cycle
            visited(j) = k
            depth = 1
            stack(1) = j
            next(1) = 0
            if (step(j) > 0) next(1) = l_ptr(step(j))

            do while (depth > 0)
               j = stack(depth)
               last = -1
               if (step(j) > 0) last = l_ptr(step(j) + 1) - 1
               q = next(depth)
               do while (q <= last)
                  if (visited(l_ind(q)) /= k) exit
                  q = q + 1
               end do
               next(depth) = q + 1
               if (q <= last) then
                  j = l_ind(q)
                  visited(j) = k
                  depth = depth + 1
                  stack(depth) = j
                  next(depth) = 0
                  if (step(j) > 0) next(depth) = l_ptr(step(j))
               else
                  depth = depth - 1
                  first = first - 1
                  self%pattern(first) = j
               end if
            end do

         end do

      end associate

   end subroutine sparse_lu_find_pattern

   pure integer function sparse_lu_choose_pivot(self, i, first, largest) result(pivot)
   !! Choose the unknown to eliminate from equation `i`, or return zero if all its coefficients
   !! vanish.
   !!
   !! The unknown on the diagonal is chosen unless it is too small. A dense unknown is only
   !! chosen if the others nearly vanish, because eliminating it early would fill the
   !! factors.
      class(sparse_lu), intent(in) :: self
      integer, intent(in) :: i
         !! Equation.
      integer, intent(in) :: first
         !! Position of the first unknown in `pattern`.
      real(dp), intent(in) :: largest
         !! Largest coefficient of the original equation, without the dense unknowns.

      real(dp) :: largest_dense, largest_sparse, value
      integer :: dense_pivot, j, q

      pivot = 0
      dense_pivot = 0
      largest_sparse = zero
      largest_dense = zero
      do q = first, self%n
         j = self%pattern(q)
         if (self%step(j) /= 0) cycle
         value = abs(self%column(j))
         if (self%is_dense(j)) then
            if (value > largest_dense) then
               largest_dense = value
               dense_pivot = j
            end if
         else if (value > largest_sparse) then
            largest_sparse = value
            pivot = j
         end if
      end do

      if (largest_dense > largest_sparse .and. &
          (self%is_dense(i) .or. largest_sparse <= SPARSE_TOL*largest)) pivot = dense_pivot
      if (pivot == 0 .or. self%step(i) /= 0) return
      if (self%is_dense(i) .neqv. self%is_dense(pivot)) return
      if (abs(self%column(i)) >= DIAGONAL_TOL*abs(self%column(pivot)) .and. &
          abs(self%column(i)) > zero) pivot = i

   end function sparse_lu_choose_pivot

   pure subroutine sparse_lu_solve_residual(self)
   !! Solve `A*correction = residual` with the factors.
      class(sparse_lu), intent(inout) :: self

      real(dp) :: total
      integer :: k, p

      do k = 1, self%n
         total = self%residual(self%equation(k))
         do p = self%u_ptr(k), self%u_ptr(k + 1) - 1
            total = total - self%u_val(p)*self%y(self%u_ind(p))
         end do
         self%y(k) = total/self%pivot(k)
      end do

      do k = self%n, 1, -1
         total = self%y(k)
         do p = self%l_ptr(k), self%l_ptr(k + 1) - 1
            total = total - self%l_val(p)*self%correction(self%l_ind(p))
         end do
         self%correction(self%unknown(k)) = total
      end do
      self%correction = self%correction/self%scale

   end subroutine sparse_lu_solve_residual

   logical function sparse_lu_is_singular(self, matrix) result(is_singular)
   !! Estimate whether the matrix is singular to working precision: whether a right-hand side
   !! without any structure, and of the size of the equations, has a solution that is much
   !! larger than the unknowns. The result does not depend on the scale of the equations, nor
   !! of the unknowns.
      class(sparse_lu), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix that was factorized.

      real(dp) :: largest, total
      integer :: i, p

      do i = 1, self%n
         largest = maxval(abs(matrix%values(matrix%row_ptr(i):matrix%row_ptr(i + 1) - 1)))
         self%residual(i) = largest*(one + 0.5_dp*sin(real(i, dp)**2))
         if (mod(i, 2) == 0) self%residual(i) = -self%residual(i)
      end do
      call self%solve_residual()

      is_singular = .true.
      do i = 1, self%n
         total = zero
         largest = zero
         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 1
            total = total + abs(matrix%values(p)*self%correction(matrix%col_ind(p)))
            largest = max(largest, abs(matrix%values(p)))
         end do
         ! The total is not a number if the solution overflowed
         if (.not. total <= MAX_CONDITION*largest) return
      end do
      is_singular = .false.

   end function sparse_lu_is_singular

   subroutine sparse_lu_solve(self, matrix, b, x, status)
   !! Solve `A*x = b`, with iterative refinement.
      class(sparse_lu), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix that was factorized.
      real(dp), intent(in), contiguous :: b(:)
         !! Right-hand side. `Shape: (n)`.
      real(dp), intent(out), contiguous :: x(:)
         !! Solution. `Shape: (n)`.
      integer, intent(out) :: status
         !! `LU_OK` or `LU_INACCURATE`.

      real(dp) :: error, previous_error
      integer :: i

      self%residual = b
      call self%solve_residual()
      x = self%correction
      call get_residual(matrix, b, x, self%residual, error)
      do i = 1, MAX_REFINEMENTS
         if (.not. error > eps64) exit
         previous_error = error
         call self%solve_residual()
         self%y = x
         x = x + self%correction
         call get_residual(matrix, b, x, self%residual, error)
         if (error <= 0.5_dp*previous_error) cycle
         if (.not. error <= previous_error) then
            x = self%y
            error = previous_error
         end if
         exit
      end do

      status = LU_OK
      if (.not. error <= MAX_ERROR) status = LU_INACCURATE

   end subroutine sparse_lu_solve

   pure subroutine get_residual(matrix, b, x, residual, error)
   !! Compute the residual of an approximate solution of `A*x = b`.
      type(csr_matrix), intent(in) :: matrix
         !! Matrix `A`.
      real(dp), intent(in), contiguous :: b(:)
         !! Right-hand side. `Shape: (n)`.
      real(dp), intent(in), contiguous :: x(:)
         !! Approximate solution. `Shape: (n)`.
      real(dp), intent(out), contiguous :: residual(:)
         !! Residual `b - A*x`. Not complete if `x` is not finite. `Shape: (n)`.
      real(dp), intent(out) :: error
         !! Smallest relative change of the elements of `A` and `b` such that `x` is the exact
         !! solution. Not finite if `x` is not finite.

      real(dp) :: absolute, term, total
      integer :: i, p

      error = zero
      do i = 1, matrix%nrow
         total = b(i)
         absolute = abs(b(i))
         do p = matrix%row_ptr(i), matrix%row_ptr(i + 1) - 1
            term = matrix%values(p)*x(matrix%col_ind(p))
            total = total - term
            absolute = absolute + abs(term)
         end do
         residual(i) = total
         if (.not. absolute <= huge(absolute)) then
            error = absolute
            return
         end if
         if (absolute > zero) error = max(error, abs(total)/absolute)
      end do

   end subroutine get_residual

   pure subroutine reserve(indices, values, used, additional, stat)
   !! Make sure that there is room for more nonzeros.
      integer, allocatable, intent(inout) :: indices(:)
         !! Indices of the nonzeros.
      real(dp), allocatable, intent(inout) :: values(:)
         !! Values of the nonzeros.
      integer, intent(in) :: used
         !! Number of nonzeros that are stored.
      integer, intent(in) :: additional
         !! Number of nonzeros that may be added.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      integer, allocatable :: new_indices(:)
      real(dp), allocatable :: new_values(:)
      integer :: new_size

      stat = 0
      if (additional <= size(values) - used) return

      stat = 1
      if (used > huge(used) - additional) return
      new_size = used + additional
      new_size = new_size + min(new_size/2, huge(new_size) - new_size)
      allocate (new_indices(new_size), new_values(new_size), stat=stat)
      if (stat /= 0) return
      new_indices(:used) = indices(:used)
      new_values(:used) = values(:used)
      call move_alloc(new_indices, indices)
      call move_alloc(new_values, values)

   end subroutine reserve

end module hompack_sparse_lu
