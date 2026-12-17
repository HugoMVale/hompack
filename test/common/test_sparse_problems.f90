module test_sparse_problems
!! Problems with a sparse Jacobian, and reference results of the original HOMPACK90.
!!
!! * `coupled`: the system of 8 equations of the original sparse driver (`MAINS.f`), whose
!!   Jacobian is symmetric. It can be solved as a zero-finding problem or, with the
!!   equivalent homotopy, as a curve-tracking problem.
!! * `fold`: the curve-tracking problem \( -\Delta x = \lambda \mu \exp(x/(1+\epsilon x)) \)
!!   on a square grid, with `a = [mu, epsilon]` and any square number `n` of unknowns. For
!!   `epsilon = 0.2`, the zero curve from `x = 0` has no folds if `mu = 9`, and two if
!!   `mu = 12`.
!! * `bratu`: the fold problem with `mu = 1`, `epsilon = 0` and `lambda = 1`, solved as a
!!   zero-finding problem.
!!
!! The sparsity patterns are in compressed sparse row format, with 1-based sorted indices,
!! and only contain structural nonzeros. They are those of `df/dx` and `d rho/dx`; the
!! homotopy parameter is not included.
!!
!! The reference results were computed with `scripts/reference_sparse.f90`.

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, zero, one
   implicit none
   private

   public :: coupled_f, coupled_fjac, coupled_rho, coupled_rhojac, coupled_rhoa
   public :: coupled_values
   public :: fold_rho, fold_rhojac
   public :: fold_pattern, fold_values
   public :: bratu_f
   public :: csr_to_dense

   type, public :: reference_run
   !! Outcome of a solve with the original code.
      integer :: njev
         !! Number of Jacobian evaluations.
      real(dp) :: arc_length
         !! Arc length of the zero curve.
   end type reference_run

   ! Problem of 8 equations
   integer, parameter, public :: COUPLED_N = 8
   integer, parameter, public :: COUPLED_NNZ = 26
   integer, parameter, public :: COUPLED_ROW_PTR(COUPLED_N + 1) = [1, 4, 8, 12, 14, 18, 20, 22, 27]
   integer, parameter, public :: COUPLED_COL_IND(COUPLED_NNZ) = &
                                 [1, 2, 3, 1, 2, 3, 5, 1, 2, 3, 5, 4, 8, 2, 3, 5, 8, 6, 8, 7, 8, &
                                  4, 5, 6, 7, 8]
   real(dp), parameter, public :: COUPLED_X0(COUPLED_N) = 0.5_dp
      !! Initial point, and parameter vector of the curve-tracking problem.
   real(dp), parameter, public :: COUPLED_TRACK_TOL = 0.5e-4_dp
      !! Tracking tolerance (`ARCRE`, `ARCAE` or `ARCTOL`) of the reference runs.
   real(dp), parameter, public :: COUPLED_ANSWER_TOL = 1e-12_dp
      !! Answer tolerance (`ANSRE`, `ANSAE` or `EPS`) of the reference runs.
   real(dp), parameter, public :: COUPLED_SOLUTION(COUPLED_N) = &
                                  [4.008640190671424e-01_dp, 2.654548925980950e-01_dp, &
                                   8.404211033347189e-02_dp, 4.830425270660602e-01_dp, &
                                   3.017971323901765e-01_dp, 2.325089939231505e-01_dp, &
                                   4.966398534922263e-01_dp, 3.009088944340961e-01_dp]
   ! The runs are the same for the zero-finding and curve-tracking formulations
   type(reference_run), parameter, public :: COUPLED_DS = reference_run(70, 1.281071862682253_dp)
   type(reference_run), parameter, public :: COUPLED_NS = reference_run(20, 1.274564817128260_dp)
   type(reference_run), parameter, public :: COUPLED_QS = reference_run(33, 1.274480300647210_dp)

   ! Fold problem
   integer, parameter, public :: FOLD_N = 100
      !! Number of unknowns of the reference runs, which start from `x = 0`.
   real(dp), parameter, public :: FOLD_A_MILD(2) = [9.0_dp, 0.2_dp]
      !! Parameter vector for a curve without folds.
   real(dp), parameter, public :: FOLD_A_FOLDED(2) = [12.0_dp, 0.2_dp]
      !! Parameter vector for a curve with two folds.
   real(dp), parameter, public :: FOLD_TRACK_TOL = 1e-5_dp
   real(dp), parameter, public :: FOLD_ANSWER_TOL = 1e-10_dp
   real(dp), parameter, public :: FOLD_MAX_MILD = 2.217269311341999_dp
      !! Largest component of the solution.
   real(dp), parameter, public :: FOLD_NORM_MILD = 12.67953723437341_dp
      !! Euclidean norm of the solution.
   real(dp), parameter, public :: FOLD_MAX_FOLDED = 86.53657478988546_dp
   real(dp), parameter, public :: FOLD_NORM_FOLDED = 517.9806400022885_dp
   real(dp), parameter, public :: BRATU_A(2) = [one, zero]
      !! Parameter vector of the fold problem that gives the Bratu problem.
   type(reference_run), parameter, public :: FOLD_MILD_DS = reference_run(84, 12.75286113613750_dp)
   type(reference_run), parameter, public :: FOLD_MILD_NS = reference_run(27, 12.75263235603272_dp)
   type(reference_run), parameter, public :: FOLD_MILD_QS = reference_run(39, 12.75261334744004_dp)
   type(reference_run), parameter, public :: FOLD_FOLDED_DS = reference_run(310, 518.3399457606436_dp)
   type(reference_run), parameter, public :: FOLD_FOLDED_NS = reference_run(530, 518.3395883911280_dp)
   type(reference_run), parameter, public :: FOLD_FOLDED_QS = reference_run(1049, 518.3395762121111_dp)

contains

   pure subroutine csr_to_dense(row_ptr, col_ind, values, dense)
   !! Expand a matrix in compressed sparse row format.
      integer, intent(in) :: row_ptr(:)
      integer, intent(in) :: col_ind(:)
      real(dp), intent(in) :: values(:)
      real(dp), intent(out) :: dense(:, :)

      integer :: i, p

      dense = zero
      do i = 1, size(row_ptr) - 1
         do p = row_ptr(i), row_ptr(i + 1) - 1
            dense(i, col_ind(p)) = values(p)
         end do
      end do
   end subroutine csr_to_dense

   subroutine coupled_f(n, x, v, ierr, data)
   !! Evaluate the system of 8 equations.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v(1) = x(1)**3 + 6*x(2)*x(3) - one + 2*x(1)
      v(2) = 6*x(1)*x(3) + x(2)**4*x(5) - one + 3*x(2)
      v(3) = 6*x(1)*x(2) + x(3)*x(5) - one + 4*x(3)
      v(4) = x(4)**3*x(8) - one + 2*x(4)
      v(5) = x(2)**5/5 + x(3)**2/2 + x(8)*x(5) - one + 3*x(5)
      v(6) = x(6)*x(8) - one + 4*x(6)
      v(7) = x(7)**2*x(8)**3 - one + 2*x(7)
      v(8) = x(4)**4/4 + x(5)**2/2 + x(6)**2/2 + x(7)**3*x(8)**2 - one + 3*x(8)
      ierr = 0
   end subroutine coupled_f

   pure subroutine coupled_values(x, values)
   !! Evaluate the nonzeros of the Jacobian of [[coupled_f]], in the order of the pattern.
      real(dp), intent(in) :: x(COUPLED_N)
      real(dp), intent(out) :: values(COUPLED_NNZ)

      values(1:3) = [3*x(1)**2 + 2, 6*x(3), 6*x(2)]
      values(4:7) = [6*x(3), 4*x(2)**3*x(5) + 3, 6*x(1), x(2)**4]
      values(8:11) = [6*x(2), 6*x(1), x(5) + 4, x(3)]
      values(12:13) = [3*x(4)**2*x(8) + 2, x(4)**3]
      values(14:17) = [x(2)**4, x(3), x(8) + 3, x(5)]
      values(18:19) = [x(8) + 4, x(6)]
      values(20:21) = [2*x(7)*x(8)**3 + 2, 3*x(7)**2*x(8)**2]
      values(22:26) = [x(4)**3, x(5), x(6), 3*x(7)**2*x(8)**2, 2*x(7)**3*x(8) + 3]
   end subroutine coupled_values

   subroutine coupled_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[coupled_f]] as a full matrix.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: values(COUPLED_NNZ)

      call coupled_values(x, values)
      call csr_to_dense(COUPLED_ROW_PTR, COUPLED_COL_IND, values, jac)
      ierr = 0
   end subroutine coupled_fjac

   subroutine coupled_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy `lambda*f(x) + (1 - lambda)*(x - a)` of [[coupled_f]].
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call coupled_f(n, x, v, ierr, data)
      v = lambda*v + (one - lambda)*(x - a)
   end subroutine coupled_rho

   subroutine coupled_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[coupled_rho]] as a full matrix.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      call coupled_f(n, x, jac(:, 1), ierr, data)
      jac(:, 1) = jac(:, 1) - x + a
      call coupled_fjac(n, x, jac(:, 2:n + 1), ierr, data)
      jac(:, 2:n + 1) = lambda*jac(:, 2:n + 1)
      do k = 1, n
         jac(k, k + 1) = jac(k, k + 1) + one - lambda
      end do
   end subroutine coupled_rhojac

   subroutine coupled_rhoa(n, dima, a, lambda, x, ierr, data)
   !! Recompute `a` of [[coupled_rho]] such that its zero curve passes through the point.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(inout) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: v(n)

      call coupled_f(n, x, v, ierr, data)
      a = lambda*v/(one - lambda) + x
   end subroutine coupled_rhoa

   pure integer function grid_size(n) result(m)
   !! Number of points along each side of the grid of the fold problem.
      integer, intent(in) :: n

      m = nint(sqrt(real(n, dp)))
      if (m**2 /= n) error stop "The size of the fold problem must be a square number."
   end function grid_size

   subroutine fold_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy map of the fold problem, with 5-point differences multiplied by
   !! the square of the grid spacing.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k, m

      m = grid_size(n)
      do k = 1, n
         v(k) = 4*x(k) - lambda*a(1)/(m + 1)**2*exp(x(k)/(one + a(2)*x(k)))
         if (k > m) v(k) = v(k) - x(k - m)
         if (mod(k - 1, m) > 0) v(k) = v(k) - x(k - 1)
         if (mod(k, m) > 0) v(k) = v(k) - x(k + 1)
         if (k <= n - m) v(k) = v(k) - x(k + m)
      end do
      ierr = 0
   end subroutine fold_rho

   subroutine bratu_f(n, x, v, ierr, data)
   !! Evaluate the residuals of the Bratu problem.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call fold_rho(n, size(BRATU_A), BRATU_A, one, x, v, ierr, data)
   end subroutine bratu_f

   subroutine fold_pattern(n, row_ptr, col_ind)
   !! Sparsity pattern of `d rho/dx` of the fold problem.
      integer, intent(in) :: n
      integer, allocatable, intent(out) :: row_ptr(:)
      integer, allocatable, intent(out) :: col_ind(:)

      integer :: k, m, p

      m = grid_size(n)
      allocate (row_ptr(n + 1), col_ind(5*n - 4*m))
      p = 0
      do k = 1, n
         row_ptr(k) = p + 1
         if (k > m) call append(k - m)
         if (mod(k - 1, m) > 0) call append(k - 1)
         call append(k)
         if (mod(k, m) > 0) call append(k + 1)
         if (k <= n - m) call append(k + m)
      end do
      row_ptr(n + 1) = p + 1

   contains

      subroutine append(column)
         integer, intent(in) :: column

         p = p + 1
         col_ind(p) = column
      end subroutine append

   end subroutine fold_pattern

   pure subroutine fold_values(a, lambda, x, row_ptr, col_ind, values, drho_dlambda)
   !! Evaluate the nonzeros of `d rho/dx`, in the order of [[fold_pattern]], and
   !! `d rho/d lambda`.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      integer, intent(in) :: row_ptr(:)
      integer, intent(in) :: col_ind(:)
      real(dp), intent(out) :: values(:)
      real(dp), intent(out) :: drho_dlambda(:)

      integer :: k, p

      drho_dlambda = -a(1)/(grid_size(size(x)) + 1)**2*exp(x/(one + a(2)*x))
      values = -one
      do k = 1, size(x)
         do p = row_ptr(k), row_ptr(k + 1) - 1
            if (col_ind(p) == k) &
               values(p) = 4.0_dp + lambda*drho_dlambda(k)/(one + a(2)*x(k))**2
         end do
      end do
   end subroutine fold_values

   subroutine fold_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[fold_rho]] as a full matrix.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp), allocatable :: values(:)

      call fold_pattern(n, row_ptr, col_ind)
      allocate (values(size(col_ind)))
      call fold_values(a, lambda, x, row_ptr, col_ind, values, jac(:, 1))
      call csr_to_dense(row_ptr, col_ind, values, jac(:, 2:n + 1))
      ierr = 0
   end subroutine fold_rhojac

end module test_sparse_problems
