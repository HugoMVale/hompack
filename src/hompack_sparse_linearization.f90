module hompack_sparse_linearization
!! Linearization of the homotopy map with a sparse Jacobian, see [[hompack_linearization]].

   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: xs_callbacks, HOMPACK_PROBLEM_CURVE_TRACK, &
                              HOMPACK_PROBLEM_FIX_POINT
   use hompack_homotopy, only: evaluate_f, fd_step
   use hompack_linearization, only: homotopy_linearization
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_RANK_LOSS, HOMPACK_CALLBACK_ERROR, &
                                   HOMPACK_NONFINITE, HOMPACK_MEMORY_ERROR, &
                                   HOMPACK_LINEAR_FAILED
   use hompack_sparse_matrix, only: csr_matrix, new_csr_matrix, color_columns
   use hompack_ilu, only: ilu_factorization, new_ilu_factorization
   use hompack_sparse_lu, only: sparse_lu, new_sparse_lu, LU_OK, LU_SINGULAR, LU_MEMORY_ERROR
   use hompack_gmres, only: gmres_solver, new_gmres_solver, GMRES_CONVERGED, GMRES_MEMORY_ERROR
   implicit none
   private

   public :: sparse_linearization, new_sparse_linearization
   public :: check_linear_solver

   ! Linear solver "enum"
   integer, parameter, public :: HOMPACK_LINEAR_DIRECT = 1
      !! LU factorization with an ordering that reduces its fill-in. It is accurate, and detects
      !! when the Jacobian loses rank, but the factors can need much more memory than the
      !! Jacobian.
   integer, parameter, public :: HOMPACK_LINEAR_ITERATIVE = 2
      !! GMRES method, preconditioned with an incomplete factorization, ILU(0). It needs little
      !! memory, but can take many iterations or fail, and may not detect a loss of rank.
      !! It can also fail because the preconditioner is poor, although the Jacobian has full
      !! rank: try the direct solver if it returns `HOMPACK_LINEAR_FAILED`.

   real(dp), parameter :: NEWTON_REDUCTION = 1.0e-6_dp
      !! Relative residual of the system solved for the Newton step. Since the corrector
      !! iterates, a more accurate step does not change its result.

   type :: jacobian_coloring
   !! Groups of columns of the Jacobian that a single finite difference can approximate.
      integer :: ncolor = 0
         !! Number of groups.
      integer, allocatable :: color(:)
         !! Group of each column. `Shape: (n)`.
      integer, allocatable :: row(:)
         !! Row of each nonzero. `Shape: (nnz)`.
      integer, allocatable :: entry_ptr(:)
         !! Position in `entry` of the first nonzero of each group. `Shape: (ncolor+1)`.
      integer, allocatable :: entry(:)
         !! Nonzeros, sorted by group. `Shape: (nnz)`.
   end type jacobian_coloring

   type, extends(homotopy_linearization) :: sparse_linearization
   !! Linearization with a sparse Jacobian. The kernel and the Newton step are found from the
   !! square system that has an additional row, \( c^T \), and is not singular if the Jacobian
   !! has full rank and `c` is not orthogonal to its kernel:
   !! \[ M = \begin{bmatrix} \partial\rho/\partial x & \partial\rho/\partial\lambda \\
   !! c_x^T & c_\lambda \end{bmatrix} \]
   !! The tangent at the previous point is used as `c`, multiplied by the size of the
   !! Jacobian, so that the accuracy does not depend on the scale of the homotopy map. With
   !! \(\lambda\) as the last unknown, the dense row and column cause little fill-in.
      integer :: linear_solver = HOMPACK_LINEAR_DIRECT
         !! Method that solves the system.
      integer :: n = 0
         !! Problem dimension.
      type(xs_callbacks) :: callbacks
         !! User-supplied callbacks.
      integer, allocatable :: row_ptr(:), col_ind(:)
         !! Sparsity pattern of `df/dx` or `d rho/dx`, as given by the user.
      real(dp), allocatable :: values(:)
         !! Nonzeros of the Jacobian, in the order given by the user. `Shape: (nnz)`.
      real(dp), allocatable :: drho_dlambda(:)
         !! Derivative of the homotopy map with respect to `lambda`. `Shape: (n)`.
      type(jacobian_coloring) :: coloring
         !! Groups of columns. Only used for finite differences.
      type(csr_matrix) :: matrix
         !! Matrix `M`, of order `n+1`.
      integer, allocatable :: jac_entry(:)
         !! Position in `M` of each nonzero of the Jacobian. `Shape: (nnz)`.
      integer, allocatable :: column_entry(:)
         !! Position in `M` of the elements of the last column, without the last row.
         !! `Shape: (n)`.
      type(sparse_lu) :: lu
         !! Factorization of `M`. Only used by the direct solver.
      type(ilu_factorization) :: ilu
         !! Preconditioner of `M`. Only used by the iterative solver.
      type(gmres_solver) :: gmres
         !! Iterative solver.
      integer(int64) :: total_iterations = 0
         !! Iterations of all the solutions with the iterative solver since the initialization.
      real(dp), allocatable :: b(:), z(:)
         !! Right-hand side and solution of the system. `Shape: (n+1)`.
      real(dp), allocatable :: v(:), vh(:), xh(:), h(:), map(:)
         !! Workspace for the evaluation of the Jacobian. `Shape: (n)`.
   contains
      procedure :: initialize => sparse_linearization_initialize
      procedure :: evaluate => sparse_linearization_evaluate
      procedure :: tangent => sparse_linearization_tangent
      procedure :: newton_step => sparse_linearization_newton_step
      procedure :: hyperplane_step => sparse_linearization_hyperplane_step
      procedure, private :: evaluate_fd => sparse_linearization_evaluate_fd
      procedure, private :: set_last_row => sparse_linearization_set_last_row
      procedure, private :: solve_system => sparse_linearization_solve_system
      procedure, private :: solve_kernel => sparse_linearization_solve_kernel
      procedure, private :: solve_step => sparse_linearization_solve_step
   end type sparse_linearization

contains

   pure logical function check_linear_solver(linear_solver) result(valid)
   !! Whether a number identifies a linear solver.
      integer, intent(in) :: linear_solver
      valid = linear_solver == HOMPACK_LINEAR_DIRECT .or. &
              linear_solver == HOMPACK_LINEAR_ITERATIVE
   end function check_linear_solver

   subroutine new_sparse_linearization(linearization, callbacks, n, row_ptr, col_ind, stat, &
                                       linear_solver)
   !! Create a linearization with a sparse Jacobian, after releasing the previous one.

      class(homotopy_linearization), allocatable, intent(out) :: linearization
         !! Linearization. Not allocated if `stat` is not zero.
      type(xs_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row of the Jacobian. `Shape: (n+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero, see [[check_csr_pattern]]. `Shape: (nnz)`.
      integer, intent(out) :: stat
         !! Error status of the allocation.
      integer, intent(in), optional :: linear_solver
         !! Linear solver: `HOMPACK_LINEAR_DIRECT` (default) or `HOMPACK_LINEAR_ITERATIVE`.

      type(sparse_linearization), allocatable :: sparse

      allocate (sparse, stat=stat)
      if (stat /= 0) return
      call sparse%initialize(callbacks, n, row_ptr, col_ind, stat, linear_solver)
      if (stat == 0) call move_alloc(sparse, linearization)

   end subroutine new_sparse_linearization

   subroutine sparse_linearization_initialize(self, callbacks, n, row_ptr, col_ind, stat, &
                                              linear_solver)
   !! Set the callbacks and the sparsity pattern, and allocate the arrays.

      class(sparse_linearization), intent(out) :: self
         !! Linearization. Not usable if `stat` is not zero.
      type(xs_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row of the Jacobian. `Shape: (n+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero, see [[check_csr_pattern]]. `Shape: (nnz)`.
      integer, intent(out) :: stat
         !! Error status of the allocation.
      integer, intent(in), optional :: linear_solver
         !! Linear solver: `HOMPACK_LINEAR_DIRECT` (default) or `HOMPACK_LINEAR_ITERATIVE`.

      integer, allocatable :: rows(:), columns(:), entry(:), jac_position(:), &
                              column_position(:)
      integer :: i, nnz, p, q

      nnz = size(col_ind)
      ! The positions in 'M', with the added diagonal, must fit in an integer
      stat = 1
      if (int(nnz, int64) + 3_int64*n + 2 > huge(nnz)) return
      allocate (self%row_ptr(n + 1), self%col_ind(nnz), self%jac_entry(nnz), &
                self%column_entry(n), stat=stat)
      if (stat /= 0) return
      allocate (self%values(nnz), self%drho_dlambda(n), self%b(n + 1), &
                self%z(n + 1), self%v(n), self%vh(n), self%xh(n), self%h(n), &
                self%map(n), source=zero, stat=stat)
      if (stat /= 0) return

      ! Pattern of 'M': each row of the Jacobian and one more element, and a full row
      allocate (rows(n + 2), columns(nnz + 2*n + 1), jac_position(nnz), column_position(n), &
                stat=stat)
      if (stat /= 0) return
      p = 0
      rows(1) = 1
      do i = 1, n
         do q = row_ptr(i), row_ptr(i + 1) - 1
            p = p + 1
            columns(p) = col_ind(q)
            jac_position(q) = p
         end do
         p = p + 1
         columns(p) = n + 1
         column_position(i) = p
         rows(i + 1) = p + 1
      end do
      columns(p + 1:) = [(i, i=1, n + 1)]
      rows(n + 2) = size(columns) + 1

      call new_csr_matrix(self%matrix, n + 1, n + 1, rows, columns, entry, stat, &
                          add_diagonal=.true.)
      if (stat /= 0) return
      self%jac_entry = entry(jac_position)
      self%column_entry = entry(column_position)
      if (present(linear_solver)) self%linear_solver = linear_solver
      if (self%linear_solver == HOMPACK_LINEAR_DIRECT) then
         call new_sparse_lu(self%lu, self%matrix, stat)
      else
         call new_ilu_factorization(self%ilu, self%matrix, stat)
         if (stat == 0) call new_gmres_solver(self%gmres, n + 1, stat)
      end if
      if (stat /= 0) return
      call new_jacobian_coloring(self%coloring, n, row_ptr, col_ind, stat)
      if (stat /= 0) return

      self%n = n
      self%callbacks = callbacks
      self%row_ptr = row_ptr
      self%col_ind = col_ind
      self%has_rhojac = associated(callbacks%rhojacs)

   end subroutine sparse_linearization_initialize

   pure subroutine new_jacobian_coloring(coloring, n, row_ptr, col_ind, stat)
   !! Color the columns of the Jacobian, and sort its nonzeros by color.

      type(jacobian_coloring), intent(out) :: coloring
         !! Coloring.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in), contiguous :: row_ptr(:)
         !! Position of the first nonzero of each row. `Shape: (n+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero. `Shape: (nnz)`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer, allocatable :: next(:)
      integer :: c, i, p

      allocate (coloring%color(n), coloring%row(size(col_ind)), coloring%entry(size(col_ind)), &
                stat=stat)
      if (stat /= 0) return
      call color_columns(n, row_ptr, col_ind, coloring%color, coloring%ncolor, stat)
      if (stat /= 0) return
      allocate (coloring%entry_ptr(coloring%ncolor + 1), source=0, stat=stat)
      if (stat /= 0) return

      associate (color => coloring%color, entry_ptr => coloring%entry_ptr)
         do p = 1, size(col_ind)
            c = color(col_ind(p))
            entry_ptr(c + 1) = entry_ptr(c + 1) + 1
         end do
         entry_ptr(1) = 1
         do c = 1, coloring%ncolor
            entry_ptr(c + 1) = entry_ptr(c) + entry_ptr(c + 1)
         end do
         next = entry_ptr
         do i = 1, n
            do p = row_ptr(i), row_ptr(i + 1) - 1
               coloring%row(p) = i
               c = color(col_ind(p))
               coloring%entry(next(c)) = p
               next(c) = next(c) + 1
            end do
         end do
      end associate

   end subroutine new_jacobian_coloring

   subroutine sparse_linearization_evaluate(self, problem_type, a, y, nfev, njev, status, rho)
   !! Evaluate the nonzeros of the Jacobian of the homotopy map. See
   !! [[homotopy_linearization]], and [[homotopy_jacobian]] for the dense equivalent.

      class(sparse_linearization), intent(inout) :: self
      integer, intent(in) :: problem_type
      real(dp), intent(in), contiguous :: a(:)
      real(dp), intent(in), contiguous :: y(:)
      integer, intent(inout) :: nfev
      integer, intent(inout) :: njev
      integer, intent(out) :: status
      real(dp), intent(out), optional, contiguous :: rho(:)

      integer :: ierr, nnz
      logical :: user_jacobian

      status = HOMPACK_CALLBACK_ERROR
      ierr = 0
      self%iterations = 0

      associate (n => self%n, callbacks => self%callbacks, lambda => y(1), &
                 x => y(2:self%n + 1), values => self%values, matrix => self%matrix, &
                 drho_dlambda => self%drho_dlambda)

         nnz = size(self%col_ind)

         if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then

            user_jacobian = associated(callbacks%rhojacs)
            ! The value of the map is needed if requested, or by the finite differences
            if (present(rho) .or. .not. user_jacobian) then
               nfev = nfev + 1
               call callbacks%rho(n, size(a), a, lambda, x, self%v, ierr, callbacks%data)
               if (ierr /= 0) return
               if (present(rho)) rho = self%v
            end if
            if (user_jacobian) then
               njev = njev + 1
               call callbacks%rhojacs(n, size(a), nnz, a, lambda, x, values, drho_dlambda, &
                                      ierr, callbacks%data)
            end if

         else

            user_jacobian = associated(callbacks%fjacs)
            nfev = nfev + 1
            call evaluate_f(callbacks, problem_type, n, a, lambda, x, self%v, self%map, &
                            drho_dlambda, ierr)
            if (ierr /= 0) return
            if (present(rho)) rho = self%map
            if (user_jacobian) then
               njev = njev + 1
               call callbacks%fjacs(n, nnz, x, values, ierr, callbacks%data)
            end if

         end if

         if (.not. user_jacobian) call self%evaluate_fd(problem_type, a, y, nfev, ierr)
         if (ierr /= 0) return

         matrix%values = zero
         if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
            matrix%values(self%jac_entry) = values
         else if (problem_type == HOMPACK_PROBLEM_FIX_POINT) then
            ! i - lambda*df(x)
            matrix%values(self%jac_entry) = -lambda*values
            matrix%values(matrix%diag(1:n)) = matrix%values(matrix%diag(1:n)) + one
         else
            ! lambda*df(x) + (1 - lambda)*i
            matrix%values(self%jac_entry) = lambda*values
            matrix%values(matrix%diag(1:n)) = matrix%values(matrix%diag(1:n)) + (one - lambda)
         end if
         matrix%values(self%column_entry) = drho_dlambda

         status = HOMPACK_NONE
         if (.not. all(ieee_is_finite(matrix%values))) status = HOMPACK_NONFINITE
         if (present(rho)) then
            if (.not. all(ieee_is_finite(rho))) status = HOMPACK_NONFINITE
         end if

      end associate

   end subroutine sparse_linearization_evaluate

   subroutine sparse_linearization_evaluate_fd(self, problem_type, a, y, nfev, ierr)
   !! Approximate the nonzeros of `df/dx` or `d rho/dx`, and `d rho/d lambda`, by finite
   !! differences. The value of `f` or `rho` at `y` must be in `v`. Columns of the same color
   !! are perturbed together, so this costs `ncolor` evaluations, and one more for
   !! `d rho/d lambda`. The steps are those of the dense finite differences, see [[fdjac_f]]
   !! and [[fdjac_rho]].

      class(sparse_linearization), intent(inout) :: self
      integer, intent(in) :: problem_type
         !! Problem type.
      real(dp), intent(in), contiguous :: a(:)
         !! Parameter vector of the homotopy.
      real(dp), intent(in), contiguous :: y(:)
         !! Point `(lambda, x)`. `Shape: (n+1)`.
      integer, intent(inout) :: nfev
         !! Number of evaluations of `f` or `rho`.
      integer, intent(out) :: ierr
         !! Error flag of the callback.

      real(dp) :: dlambda
      integer :: c, i, p, q
      logical :: is_curve

      is_curve = problem_type == HOMPACK_PROBLEM_CURVE_TRACK

      associate (n => self%n, callbacks => self%callbacks, coloring => self%coloring, &
                 lambda => y(1), x => y(2:self%n + 1), v => self%v, vh => self%vh, &
                 xh => self%xh, h => self%h)

         if (is_curve) then
            dlambda = fd_step(lambda)
            if (lambda + dlambda > one) dlambda = fd_step(lambda, backward=.true.)
            nfev = nfev + 1
            call callbacks%rho(n, size(a), a, lambda + dlambda, x, vh, ierr, callbacks%data)
            if (ierr /= 0) return
            self%drho_dlambda = (vh - v)/dlambda
         end if

         ierr = 0
         h = fd_step(x)
         do c = 1, coloring%ncolor
            xh = merge(x + h, x, coloring%color == c)
            nfev = nfev + 1
            if (is_curve) then
               call callbacks%rho(n, size(a), a, lambda, xh, vh, ierr, callbacks%data)
            else
               call callbacks%f(n, xh, vh, ierr, callbacks%data)
            end if
            if (ierr /= 0) return
            do q = coloring%entry_ptr(c), coloring%entry_ptr(c + 1) - 1
               p = coloring%entry(q)
               i = coloring%row(p)
               self%values(p) = (vh(i) - v(i))/h(self%col_ind(p))
            end do
         end do

      end associate

   end subroutine sparse_linearization_evaluate_fd

   subroutine sparse_linearization_tangent(self, ypold, yp, status, max_iterations)
   !! Compute the tangent vector, and leave the matrix `M` ready for the Newton step. See
   !! [[homotopy_linearization]].

      class(sparse_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: ypold(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status
      integer, intent(in), optional :: max_iterations

      integer :: i

      associate (n => self%n, b => self%b, z => self%z)

         b(1:n) = ypold(2:)
         b(n + 1) = ypold(1)
         z = b
         call self%solve_kernel(status, max_iterations)

         if (status == HOMPACK_RANK_LOSS .or. status == HOMPACK_LINEAR_FAILED) then
            ! The kernel may be orthogonal to 'ypold'. Use a vector without any structure,
            ! which it is not orthogonal to, unless the rank is really lost
            b = [(one + sin(real(i, dp)), i=1, n + 1)]
            b = b/norm2(b)
            z = zero
            call self%solve_kernel(status, max_iterations)
         end if
         if (status /= HOMPACK_NONE) return

         z = z/norm2(z)
         yp(1) = z(n + 1)
         yp(2:) = z(1:n)
         if (dot_product(yp, ypold) < zero) yp = -yp

      end associate

   end subroutine sparse_linearization_tangent

   subroutine sparse_linearization_set_last_row(self, c, scale, status)
   !! Set the last row of `M` to `c`, multiplied by the size of the Jacobian, and factorize
   !! `M` or its preconditioner. A row of zeros in the Jacobian is reported as a loss of rank:
   !! the iterative method does not notice it if its initial approximation solves the system.

      class(sparse_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: c(:)
         !! Unit vector, with \(\lambda\) as the last unknown. `Shape: (n+1)`.
      real(dp), intent(out) :: scale
         !! Size of the Jacobian.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS` or `HOMPACK_MEMORY_ERROR`.

      real(dp) :: row_scale
      integer :: i, lu_status

      status = HOMPACK_RANK_LOSS
      scale = zero

      associate (matrix => self%matrix)
         do i = 1, self%n
            row_scale = maxval(abs(matrix%values(matrix%row_ptr(i):matrix%row_ptr(i + 1) - 1)))
            if (row_scale <= zero) return
            scale = max(scale, row_scale)
         end do
         matrix%values(matrix%row_ptr(self%n + 1):) = scale*c
         status = HOMPACK_NONE
         if (self%linear_solver == HOMPACK_LINEAR_DIRECT) then
            call self%lu%factorize(matrix, lu_status)
            if (lu_status == LU_SINGULAR) status = HOMPACK_RANK_LOSS
            if (lu_status == LU_MEMORY_ERROR) status = HOMPACK_MEMORY_ERROR
         else
            call self%ilu%factorize(matrix)
         end if
      end associate

   end subroutine sparse_linearization_set_last_row

   subroutine sparse_linearization_solve_system(self, status, reduction, max_iterations)
   !! Solve `M*z = b`. The iterative method starts from the value of `z`.

      class(sparse_linearization), intent(inout) :: self
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS`, `HOMPACK_LINEAR_FAILED` or
         !! `HOMPACK_MEMORY_ERROR`.
      real(dp), intent(in), optional :: reduction
         !! Relative residual of an acceptable solution. By default, the solution is as
         !! accurate as possible, which the direct solver always tries to achieve.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations. By default, the limit of the iterative solver.

      integer :: iterations, gmres_status, lu_status

      if (self%linear_solver == HOMPACK_LINEAR_DIRECT) then
         call self%lu%solve(self%matrix, self%b(:), self%z(:), lu_status)
         select case (lu_status)
         case (LU_OK)
            status = HOMPACK_NONE
         case (LU_SINGULAR)
            status = HOMPACK_RANK_LOSS
         case (LU_MEMORY_ERROR)
            status = HOMPACK_MEMORY_ERROR
         case default
            status = HOMPACK_LINEAR_FAILED
         end select
         return
      end if

      call self%gmres%solve(self%matrix, self%ilu, self%b, self%z, iterations, &
                            gmres_status, reduction=reduction, max_iterations=max_iterations)
      self%total_iterations = self%total_iterations + iterations
      select case (gmres_status)
      case (GMRES_CONVERGED)
         status = HOMPACK_NONE
         self%iterations = max(self%iterations, iterations)
      case (GMRES_MEMORY_ERROR)
         status = HOMPACK_MEMORY_ERROR
      case default
         ! Also if the method found a singular matrix: it includes the preconditioner, which can be
         ! nearly singular when the Jacobian is not
         status = HOMPACK_LINEAR_FAILED
      end select

   end subroutine sparse_linearization_solve_system

   subroutine sparse_linearization_solve_kernel(self, status, max_iterations)
   !! Find the vector `z` in the kernel of the Jacobian whose scalar product with `b` is one.

      class(sparse_linearization), intent(inout) :: self
         !! On input, `b` is the vector that becomes the last row of `M`, and `z` the initial
         !! approximation.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS`, `HOMPACK_LINEAR_FAILED` or
         !! `HOMPACK_MEMORY_ERROR`.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations. By default, the limit of the iterative solver.

      real(dp) :: scale

      call self%set_last_row(self%b(:), scale, status)
      if (status /= HOMPACK_NONE) return
      self%b = zero
      self%b(self%n + 1) = scale
      call self%solve_system(status, max_iterations=max_iterations)

   end subroutine sparse_linearization_solve_kernel

   subroutine sparse_linearization_solve_step(self, rho, dz, status, max_iterations)
   !! Solve `[d rho] dz = -rho`, with `dz` orthogonal to the last row of `M`.

      class(sparse_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: rho(:)
         !! Value of the homotopy map. `Shape: (n)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Solution. `Shape: (n+1)`.
      integer, intent(out) :: status
         !! Same as in `solve_kernel`.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations. By default, the limit of the iterative solver.

      associate (n => self%n)
         self%b(1:n) = -rho
         self%b(n + 1) = zero
         self%z = zero
         call self%solve_system(status, reduction=NEWTON_REDUCTION, &
                                max_iterations=max_iterations)
         dz(1) = self%z(n + 1)
         dz(2:) = self%z(1:n)
      end associate

   end subroutine sparse_linearization_solve_step

   subroutine sparse_linearization_newton_step(self, rho, yp, dz, status, max_iterations)
   !! Compute the Newton step with the matrix set by `tangent`. See
   !! [[homotopy_linearization]].

      class(sparse_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: rho(:)
      real(dp), intent(in), contiguous :: yp(:)
      real(dp), intent(out), contiguous :: dz(:)
      integer, intent(out) :: status
      integer, intent(in), optional :: max_iterations

      call self%solve_step(rho, dz, status, max_iterations)

      ! Any solution, without its component in the kernel, is the one of minimum norm
      if (status == HOMPACK_NONE) dz = dz - dot_product(dz, yp)*yp

   end subroutine sparse_linearization_newton_step

   subroutine sparse_linearization_hyperplane_step(self, rho, normal, dz, status, &
                                                   max_iterations)
   !! Compute the Newton step in a hyperplane: the solution of `[d rho] dz = -rho` that is
   !! orthogonal to `normal`. Unlike `newton_step`, it can be called right after `evaluate`,
   !! because it does not need the tangent.

      class(sparse_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: rho(:)
         !! Value of the homotopy map. `Shape: (n)`.
      real(dp), intent(in), contiguous :: normal(:)
         !! Unit normal vector of the hyperplane. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Newton step. `Shape: (n+1)`.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS` (also if the hyperplane contains the tangent),
         !! `HOMPACK_LINEAR_FAILED` or `HOMPACK_MEMORY_ERROR`.
      integer, intent(in), optional :: max_iterations
         !! Number of iterations after which the iterative solver gives up, with
         !! `HOMPACK_LINEAR_FAILED`. By default, it only does so after very many.

      real(dp) :: scale

      self%b(1:self%n) = normal(2:)
      self%b(self%n + 1) = normal(1)
      call self%set_last_row(self%b(:), scale, status)
      if (status /= HOMPACK_NONE) return
      call self%solve_step(rho, dz, status, max_iterations)

   end subroutine sparse_linearization_hyperplane_step

end module hompack_sparse_linearization
