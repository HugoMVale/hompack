module qf_fixed_point_problem
!! Watson's fixed-point map \( f_i(x) = e^{\cos(i \sum_j x_j)} \) and its Jacobian.

   use iso_c_binding, only: c_ptr
   use hompack, only: dp
   implicit none
   private

   public :: watson_f, watson_fjac

contains

   subroutine watson_f(n, x, v, ierr, data)
   !! Evaluate Watson's fixed-point map \(f(x)\).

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

      integer :: i

      do i = 1, n
         v(i) = exp(cos(i*sum(x)))
      end do
      ierr = 0

   end subroutine watson_f

   subroutine watson_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of Watson's fixed-point map.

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

      integer :: i

      do i = 1, n
         jac(i, :) = -i*sin(i*sum(x))*exp(cos(i*sum(x)))
      end do
      ierr = 0

   end subroutine watson_fjac

end module qf_fixed_point_problem

program qf_fixed_point
!! Find a fixed point of Watson's map with the augmented Jacobian matrix (`qf`) solver.
!! The zero curve of this problem is long and has many turns. The solver updates an
!! approximation of the Jacobian between evaluations, so it needs fewer of them than `nf`.
!! Zero-finding and curve-tracking problems are solved as in the `nf_zero_find` and
!! `df_curve_track` examples, with the `qf` types.

   use hompack, only: dp, xf_callbacks, qf_config, hompack_result, qf_solver, &
                      hompack_status, HOMPACK_ITER_LIMIT, HOMPACK_TOL_INCREASED, &
                      HOMPACK_PROBLEM_FIX_POINT
   use qf_fixed_point_problem, only: watson_f, watson_fjac
   implicit none

   integer, parameter :: n = 3
   integer, parameter :: max_restarts = 10

   type(xf_callbacks) :: callbacks
   type(qf_config) :: config
   type(qf_solver) :: solver
   type(hompack_status) :: status
   type(hompack_result) :: result
   real(dp) :: x0(n), v(n)
   integer :: i, ierr

   ! The Jacobian is optional; without it, finite differences are used
   callbacks%f => watson_f
   callbacks%fjac => watson_fjac

   ! Only the settings that differ from the defaults need to be set
   config%answer_rtol = 1e-12_dp
   config%answer_atol = 1e-12_dp

   ! Initialize the solver with the problem type, callbacks, dimension, and configuration
   status = solver%initialize(HOMPACK_PROBLEM_FIX_POINT, callbacks, n, config=config)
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

   call watson_f(n, result%x, v, ierr, callbacks%data)

   print '(a, *(1x, f10.8))', "Solution x:", result%x
   print '(a, es8.2)', "Residual norm: ", norm2(result%x - v)
   print '(a, f0.6)', "Arc length: ", result%arc_length
   print '(a, i0)', "Steps: ", result%steps
   print '(a, i0, a, i0)', "Function evaluations: ", result%nfev, ", Jacobian evaluations: ", result%njev

end program qf_fixed_point
