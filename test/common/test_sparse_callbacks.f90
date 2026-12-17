module test_sparse_callbacks
!! Sparse Jacobian callbacks: those of the problems of [[test_sparse_problems]], and adapters
!! that let the sparse solvers run tests written for dense callbacks, with a full pattern.

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, one
   use hompack, only: xf_callbacks, xs_callbacks, fjac_t, rhojac_t
   use test_sparse_problems
   implicit none
   private

   public :: to_sparse_callbacks, full_pattern
   public :: coupled_fjacs, fold_rhojacs, unsolvable_rhojacs
   public :: dependent_rho, dependent_rhojacs
   public :: scaled_fold_rho, scaled_fold_rhojacs
   public :: bratu_fjacs

   ! Dense callbacks called by the adapters
   procedure(fjac_t), pointer :: dense_fjac => null()
   procedure(rhojac_t), pointer :: dense_rhojac => null()

   real(dp), parameter :: FOLD_SCALE = 1.0e-12_dp
      !! Factor of the rescaled fold problem.

   integer, public :: unsolvable_calls = 0
      !! Number of calls to `unsolvable_rhojacs`.

   integer, public :: linear_solver
      !! Linear solver used by the tests of the sparse solvers, all of which run with both. If
      !! it were a variable of the test programs, passing their internal procedures as arguments
      !! would need an executable stack, which Flang does not get in Windows.

contains

   function to_sparse_callbacks(dense) result(sparse)
      !! Convert dense callbacks into sparse ones, for a full pattern. Only the result of the
      !! last call can be used.
      type(xf_callbacks), intent(in) :: dense
      type(xs_callbacks) :: sparse

      sparse%problem_callbacks = dense%problem_callbacks
      dense_fjac => dense%fjac
      dense_rhojac => dense%rhojac
      if (associated(dense%fjac)) sparse%fjacs => full_fjacs
      if (associated(dense%rhojac)) sparse%rhojacs => full_rhojacs
   end function to_sparse_callbacks

   pure subroutine full_pattern(n, row_ptr, col_ind)
      !! Pattern of a matrix without zeros, with the columns in decreasing order.
      integer, intent(in) :: n
      integer, allocatable, intent(out) :: row_ptr(:)
      integer, allocatable, intent(out) :: col_ind(:)

      integer :: i, j

      row_ptr = [(i*n + 1, i=0, max(n, 0))]
      col_ind = [((j, j=n, 1, -1), i=1, n)]
   end subroutine full_pattern

   subroutine full_fjacs(n, nnz, x, values, ierr, data)
      !! Evaluate `dense_fjac`.
      integer, intent(in) :: n
      integer, intent(in) :: nnz
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: jac(n, n)

      call dense_fjac(n, x, jac, ierr, data)
      values = reshape(transpose(jac(:, n:1:-1)), [nnz])
   end subroutine full_fjacs

   subroutine full_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! Evaluate `dense_rhojac`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      integer, intent(in) :: nnz
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      real(dp), intent(out) :: drho_dlambda(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: jac(n, n + 1)

      call dense_rhojac(n, dima, a, lambda, x, jac, ierr, data)
      drho_dlambda = jac(:, 1)
      values = reshape(transpose(jac(:, n + 1:2:-1)), [nnz])
   end subroutine full_rhojacs

   subroutine coupled_fjacs(n, nnz, x, values, ierr, data)
      !! Evaluate the Jacobian of the problem of 8 equations.
      integer, intent(in) :: n
      integer, intent(in) :: nnz
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call coupled_values(x, values)
      ierr = 0
   end subroutine coupled_fjacs

   subroutine bratu_fjacs(n, nnz, x, values, ierr, data)
      !! Evaluate the Jacobian of the Bratu problem.
      integer, intent(in) :: n
      integer, intent(in) :: nnz
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer, allocatable :: row_ptr(:), col_ind(:)
      real(dp) :: drho_dlambda(n)

      call fold_pattern(n, row_ptr, col_ind)
      call fold_values(BRATU_A, one, x, row_ptr, col_ind, values, drho_dlambda)
      ierr = 0
   end subroutine bratu_fjacs

   subroutine fold_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! Evaluate the Jacobian of the fold problem.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      integer, intent(in) :: nnz
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      real(dp), intent(out) :: drho_dlambda(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer, allocatable :: row_ptr(:), col_ind(:)

      call fold_pattern(n, row_ptr, col_ind)
      call fold_values(a, lambda, x, row_ptr, col_ind, values, drho_dlambda)
      ierr = 0
   end subroutine fold_rhojacs

   subroutine scaled_fold_rho(n, dima, a, lambda, x, v, ierr, data)
      !! Evaluate the fold problem, multiplied by a small number.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call fold_rho(n, dima, a, lambda, x, v, ierr, data)
      v = FOLD_SCALE*v
   end subroutine scaled_fold_rho

   subroutine scaled_fold_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! Evaluate the Jacobian of [[scaled_fold_rho]].
      integer, intent(in) :: n
      integer, intent(in) :: dima
      integer, intent(in) :: nnz
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      real(dp), intent(out) :: drho_dlambda(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      call fold_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      values = FOLD_SCALE*values
      drho_dlambda = FOLD_SCALE*drho_dlambda
   end subroutine scaled_fold_rhojacs

   subroutine dependent_rho(n, dima, a, lambda, x, v, ierr, data)
      !! Homotopy map whose zero curve is `x = (lambda, 0)`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v(1) = x(1) - lambda
      v(2) = x(2)
      ierr = 0
   end subroutine dependent_rho

   subroutine dependent_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! For a full pattern: the Jacobian of `dependent_rho` at the start, and afterwards one
      !! with two equal rows, whose kernel contains the tangent to the curve.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      integer, intent(in) :: nnz
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      real(dp), intent(out) :: drho_dlambda(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      values = [1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
      drho_dlambda = [-1.0_dp, 0.0_dp]
      if (lambda > 0.05_dp) then
         values(3:4) = values(1:2)
         drho_dlambda(2) = drho_dlambda(1)
      end if
      ierr = 0
   end subroutine dependent_rhojacs

   subroutine unsolvable_rhojacs(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! For a diagonal pattern: a regular Jacobian at the initial point, and afterwards one
      !! with another kernel, and elements so small that the preconditioner overflows.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      integer, intent(in) :: nnz
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: values(nnz)
      real(dp), intent(out) :: drho_dlambda(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      unsolvable_calls = unsolvable_calls + 1
      values = merge(1.0_dp, tiny(1.0_dp)*1.0e-10_dp, unsolvable_calls == 1)
      drho_dlambda = merge(values(1), -values(1), unsolvable_calls == 1)
      ierr = 0
   end subroutine unsolvable_rhojacs

end module test_sparse_callbacks
