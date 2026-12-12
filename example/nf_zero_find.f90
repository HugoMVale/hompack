module nf_zero_find_problem
!! Brown's almost-linear function and its Jacobian.

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, one
   implicit none
   private

   public :: brown_f, brown_fjac

contains

   subroutine brown_f(n, x, v, ierr, data)
   !! Evaluate Brown's almost-linear function \(f(x)\).

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: v(n)
         !! Function value vector `v = f(x)`.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! User data, not used here.

      v(1) = product(x) - one
      v(2:n) = x(2:n) + sum(x) - real(n + 1, dp)
      ierr = 0

   end subroutine brown_f

   subroutine brown_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of Brown's almost-linear function.

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: jac(n, n)
         !! Jacobian matrix of \(f(x)\).
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! User data, not used here.

      integer :: k

      jac = one
      do k = 1, n
         jac(1, k) = product(x(:k - 1))*product(x(k + 1:))
         if (k > 1) jac(k, k) = jac(k, k) + one
      end do
      ierr = 0

   end subroutine brown_fjac

end module nf_zero_find_problem

program nf_zero_find
!! Find a zero of Brown's almost-linear function with the normal-flow (`nf`) solver.

   use hompack_kinds, only: dp, zero
   use hompack_nf, only: xf_callbacks, nf_config, hompack_result, nf_solver, hompack_status
   use hompack_nf, only: HOMPACK_ITER_LIMIT, HOMPACK_TOL_INCREASED, &
                         HOMPACK_PROBLEM_ZERO_FIND
   use nf_zero_find_problem, only: brown_f, brown_fjac
   implicit none

   integer, parameter :: n = 5
   integer, parameter :: max_restarts = 10

   type(xf_callbacks) :: callbacks
   type(nf_config) :: config
   type(nf_solver) :: solver
   type(hompack_status) :: status
   type(hompack_result) :: result
   real(dp) :: x0(n), v(n)
   integer :: i, ierr

   ! The Jacobian is optional; without it, finite differences are used
   callbacks%f => brown_f
   callbacks%fjac => brown_fjac

   ! Only the settings that differ from the defaults need to be set
   config%ansre = 1e-12_dp
   config%ansae = 1e-12_dp

   ! Initialize the solver with the problem type, callbacks, dimension, and configuration
   status = solver%initialize(HOMPACK_PROBLEM_ZERO_FIND, callbacks, n, config=config)
   if (.not. status%ok()) then
      error stop trim(status%message())
   end if

   ! Solve for a given initial guess
   x0 = zero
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

   call brown_f(n, result%x, v, ierr, callbacks%data)

   print '(a, *(1x, f0.8))', "Solution x:", result%x
   print '(a, es8.2)', "Residual norm: ", norm2(v)
   print '(a, f0.6)', "Arc length: ", result%arc_length
   print '(a, i0)', "Steps: ", result%steps
   print '(a, i0)', "Jacobian evaluations: ", result%nfe

end program nf_zero_find
