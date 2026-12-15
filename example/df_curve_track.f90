module df_curve_track_problem
!! A homotopy map \( \rho(a,\lambda,x) = \lambda f(x) + (1-\lambda)(x - a) \), its Jacobian,
!! and the parameter vector \(a\) of the zero curve through a given point.

   use iso_c_binding, only: c_ptr
   use hompack, only: dp
   implicit none
   private

   public :: f, rho, rhojac, rhoa

contains

   pure function f(x) result(v)
   !! The function whose zero is sought, i.e., \( \rho(a,1,x) \).

      real(dp), intent(in) :: x(2)
         !! Independent variable \(x\).
      real(dp) :: v(2)

      v(1) = x(1) - 0.5_dp*sin(x(2)) - 10.0_dp
      v(2) = x(2) - 0.5_dp*cos(x(1)) - 20.0_dp

   end function f

   subroutine rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy map.

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector \(a\).
      real(dp), intent(in) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: v(n)
         !! Function value vector.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! User data, not used here.

      v = lambda*f(x) + (1.0_dp - lambda)*(x - a)
      ierr = 0

   end subroutine rho

   subroutine rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of the homotopy map with respect to \((\lambda,x)\).

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector \(a\).
      real(dp), intent(in) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      real(dp), intent(out) :: jac(n, n + 1)
         !! Jacobian matrix.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! User data, not used here.

      jac = 0.0_dp
      jac(:, 1) = f(x) - (x - a)
      jac(1, 2) = 1.0_dp
      jac(2, 3) = 1.0_dp
      jac(1, 3) = -0.5_dp*lambda*cos(x(2))
      jac(2, 2) = 0.5_dp*lambda*sin(x(1))
      ierr = 0

   end subroutine rhojac

   subroutine rhoa(n, dima, a, lambda, x, ierr, data)
   !! Compute the parameter vector \(a\) for which \( \rho(a,\lambda,x) = 0 \).

      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector \(a\).
      real(dp), intent(inout) :: a(dima)
         !! Parameter vector \(a\).
      real(dp), intent(in) :: lambda
         !! Homotopy parameter \(\lambda < 1\).
      real(dp), intent(in) :: x(n)
         !! Independent variable \(x\).
      integer, intent(out) :: ierr
         !! Error flag. Zero on success.
      type(c_ptr), value :: data
         !! User data, not used here.

      a = x + lambda*f(x)/(1.0_dp - lambda)
      ierr = 0

   end subroutine rhoa

end module df_curve_track_problem

program df_curve_track
!! Track the zero curve of a homotopy map with the ordinary differential equation (`df`)
!! solver. Fixed-point and zero-finding problems are solved as in the `nf_zero_find`
!! example, with the `df` types in place of the `nf` ones.

   use hompack, only: dp, xf_callbacks, df_config, hompack_result, df_solver, &
                      hompack_status, HOMPACK_ITER_LIMIT, HOMPACK_TOL_INCREASED, &
                      HOMPACK_PROBLEM_CURVE_TRACK
   use df_curve_track_problem, only: f, rho, rhojac, rhoa
   implicit none

   integer, parameter :: n = 2
   integer, parameter :: max_restarts = 10

   type(xf_callbacks) :: callbacks
   type(df_config) :: config
   type(df_solver) :: solver
   type(hompack_status) :: status
   type(hompack_result) :: result
   real(dp) :: a(n), x0(n)
   integer :: i

   ! The Jacobian is optional; without it, finite differences are used. 'rhoa' is optional
   ! too: it lets the solver remove the error made while following the curve.
   callbacks%rho => rho
   callbacks%rhojac => rhojac
   callbacks%rhoa => rhoa

   ! Only the settings that differ from the defaults need to be set
   config%answer_tol = 1e-12_dp

   ! Initialize the solver; the parameter vector of this homotopy has 'n' components
   status = solver%initialize(HOMPACK_PROBLEM_CURVE_TRACK, callbacks, n, dima=n, &
                              config=config)
   if (.not. status%ok()) then
      error stop trim(status%message())
   end if

   ! The curve starts at the solution of rho(a, 0, x) = 0, which is x = a
   a = 0.0_dp
   x0 = a
   result = solver%solve(x0, a=a)

   ! These two outcomes are not failures: the solve can be continued where it stopped
   do i = 1, max_restarts
      if (result%status%code /= HOMPACK_ITER_LIMIT .and. &
          result%status%code /= HOMPACK_TOL_INCREASED) exit
      result = solver%restart()
   end do

   if (.not. result%status%ok()) then
      error stop trim(result%status%message())
   end if

   print '(a, *(1x, f0.8))', "Solution x:", result%x
   print '(a, es8.2)', "Residual norm: ", norm2(f(result%x))
   print '(a, f0.6)', "Arc length: ", result%arc_length
   print '(a, i0)', "Steps: ", result%steps
   print '(a, i0, a, i0)', "Function evaluations: ", result%nfev, ", Jacobian evaluations: ", result%njev

end program df_curve_track
