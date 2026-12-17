module ns_zero_find_problem
!! The Bratu problem, \(-\nabla^2 u = \mu e^u\) in the unit square with \(u = 0\) on its
!! boundary, discretized with finite differences on a grid of `m` by `m` interior points.

   use iso_c_binding, only: c_ptr, c_f_pointer
   use hompack, only: dp
   implicit none
   private

   public :: bratu_problem, new_bratu_problem, bratu_f, bratu_fjacs

   type :: bratu_problem
   !! Parameters of the problem and sparsity pattern of its Jacobian.
      integer :: m
         !! Number of interior grid points in each direction.
      real(dp) :: mu
         !! Coefficient of the source term.
      integer, allocatable :: row_ptr(:)
         !! Position of the first nonzero of each row, and one past the last nonzero.
      integer, allocatable :: col_ind(:)
         !! Column of each nonzero.
   end type bratu_problem

contains

   function new_bratu_problem(m, mu) result(problem)
   !! Create a problem and the sparsity pattern of its Jacobian. The equation of a grid point
   !! depends on this point and on its neighbors in the four directions.

      integer, intent(in) :: m
         !! Number of interior grid points in each direction.
      real(dp), intent(in) :: mu
         !! Coefficient of the source term.
      type(bratu_problem) :: problem

      integer :: i, j, k, nnz

      problem%m = m
      problem%mu = mu
      allocate (problem%row_ptr(m**2 + 1), problem%col_ind(5*m**2 - 4*m))

      nnz = 0
      do j = 1, m
         do i = 1, m
            k = i + (j - 1)*m
            problem%row_ptr(k) = nnz + 1
            if (j > 1) call add(k - m)
            if (i > 1) call add(k - 1)
            call add(k)
            if (i < m) call add(k + 1)
            if (j < m) call add(k + m)
         end do
      end do
      problem%row_ptr(m**2 + 1) = nnz + 1

   contains

      subroutine add(column)
      !! Add a nonzero to the current row.
         integer, intent(in) :: column
            !! Column of the nonzero.
         nnz = nnz + 1
         problem%col_ind(nnz) = column
      end subroutine add

   end function new_bratu_problem

   subroutine bratu_f(n, x, v, ierr, data)
   !! Evaluate the residuals of the discretized equations.

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Values of \(u\) at the grid points.
      real(dp), intent(out) :: v(n)
         !! Residuals.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! Pointer to a `bratu_problem`.

      type(bratu_problem), pointer :: problem
      real(dp) :: h
      integer :: k

      call c_f_pointer(data, problem)
      h = 1.0_dp/(problem%m + 1)
      do k = 1, n
         associate (neighbors => problem%col_ind(problem%row_ptr(k):problem%row_ptr(k + 1) - 1))
            v(k) = 5*x(k) - sum(x(neighbors)) - problem%mu*h**2*exp(x(k))
         end associate
      end do
      ierr = 0

   end subroutine bratu_f

   subroutine bratu_fjacs(n, nnz, x, values, ierr, data)
   !! Evaluate the nonzeros of the Jacobian, in the order of the sparsity pattern.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: nnz
         !! Number of nonzeros.
      real(dp), intent(in) :: x(n)
         !! Values of \(u\) at the grid points.
      real(dp), intent(out) :: values(nnz)
         !! Nonzeros of the Jacobian.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! Pointer to a `bratu_problem`.

      type(bratu_problem), pointer :: problem
      real(dp) :: h
      integer :: k, p

      call c_f_pointer(data, problem)
      h = 1.0_dp/(problem%m + 1)
      do k = 1, n
         do p = problem%row_ptr(k), problem%row_ptr(k + 1) - 1
            if (problem%col_ind(p) == k) then
               values(p) = 4.0_dp - problem%mu*h**2*exp(x(k))
            else
               values(p) = -1.0_dp
            end if
         end do
      end do
      ierr = 0

   end subroutine bratu_fjacs

end module ns_zero_find_problem

program ns_zero_find
!! Solve the Bratu problem with the normal-flow solver for sparse Jacobians (`ns`).

   use iso_c_binding, only: c_loc
   use hompack, only: dp, xs_callbacks, hompack_result, ns_solver, hompack_status, &
                      HOMPACK_ITER_LIMIT, HOMPACK_TOL_INCREASED, HOMPACK_PROBLEM_ZERO_FIND
   use ns_zero_find_problem, only: bratu_problem, new_bratu_problem, bratu_f, bratu_fjacs
   implicit none

   integer, parameter :: m = 31
   integer, parameter :: n = m**2
   integer, parameter :: max_restarts = 10

   type(bratu_problem), target :: problem
   type(xs_callbacks) :: callbacks
   type(ns_solver) :: solver
   type(hompack_status) :: status
   type(hompack_result) :: result
   real(dp) :: x0(n), v(n)
   integer :: i, ierr

   problem = new_bratu_problem(m, mu=5.0_dp)

   ! The Jacobian is optional; without it, finite differences are used. Thanks to the sparsity
   ! pattern, they only take a few evaluations of the function.
   callbacks%f => bratu_f
   callbacks%fjacs => bratu_fjacs
   callbacks%data = c_loc(problem)

   ! Initialize the solver with the problem type, callbacks, dimension, and sparsity pattern
   status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n, problem%row_ptr, &
                              problem%col_ind)
   if (.not. status%ok()) then
      error stop trim(status%message())
   end if

   ! Solve for a given initial guess
   x0 = 0.0_dp
   result = solver%solve(x0)

   ! These two outcomes are not failures: the solve can be continued where it stopped
   do i = 1, max_restarts
      if (result%status%code /= HOMPACK_ITER_LIMIT .and. &
          result%status%code /= HOMPACK_TOL_INCREASED) exit
      result = solver%restart()
   end do

   if (.not. result%status%ok()) then
      error stop trim(result%status%message())
   end if

   call bratu_f(n, result%x, v, ierr, callbacks%data)

   print '(a, i0, a, i0)', "Unknowns: ", n, ", nonzeros of the Jacobian: ", size(problem%col_ind)
   print '(a, f0.8)', "Value at the center: ", result%x((n + 1)/2)
   print '(a, es8.2)', "Residual norm: ", norm2(v)
   print '(a, f0.6)', "Arc length: ", result%arc_length
   print '(a, i0)', "Steps: ", result%steps
   print '(a, i0, a, i0)', "Function evaluations: ", result%nfev, ", Jacobian evaluations: ", result%njev

end program ns_zero_find
