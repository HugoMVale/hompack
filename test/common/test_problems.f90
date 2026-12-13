module test_problems

   use iso_c_binding, only: c_associated, c_double, c_f_pointer, c_int, c_ptr
   use hompack_kinds, only: dp, zero, one
   implicit none
   private

   public :: callback_probe
   public :: reset_callback_probe
   public :: brown_f
   public :: brown_fjac
   public :: fixed_point_f
   public :: fixed_point_fjac
   public :: linear_zero_f
   public :: linear_zero_fjac
   public :: curve_rho
   public :: curve_rhojac
   public :: blend_rho
   public :: blend_rhojac
   public :: blend_rhoa
   public :: watson_f
   public :: watson_fjac

   real(dp), parameter, public :: fixed_point_solution = 0.5_dp
   real(dp), parameter, public :: blend_target = 30.0_dp

   type, bind(c) :: callback_probe
      integer(c_int) :: f_calls
      integer(c_int) :: jac_calls
      real(c_double) :: scale
   end type callback_probe

contains

   subroutine reset_callback_probe(probe)
   !! Reset callback counters and the curve scale to deterministic defaults.
      type(callback_probe), intent(out) :: probe

      probe%f_calls = 0
      probe%jac_calls = 0
      probe%scale = one
   end subroutine reset_callback_probe

   subroutine brown_f(n, x, v, ierr, data)
   !! Evaluate Brown's almost-linear zero-finding function.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v(1) = product(x) - one
      v(2:n) = sum(x) - real(n + 1, kind=dp) + x(2:n)
      ierr = 0
   end subroutine brown_f

   subroutine brown_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of Brown's function.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: j, k
      real(dp) :: prod

      jac = one
      do k = 1, n
         prod = one
         do j = 1, k - 1
            prod = prod*x(j)
         end do
         do j = k + 1, n
            prod = prod*x(j)
         end do
         jac(1, k) = prod
         if (k > 1) jac(k, k) = jac(k, k) + one
      end do
      ierr = 0
   end subroutine brown_fjac

   subroutine fixed_point_f(n, x, v, ierr, data)
   !! Evaluate the reusable fixed-point test map.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = fixed_point_solution*x + fixed_point_solution**2
      ierr = 0
   end subroutine fixed_point_f

   subroutine fixed_point_fjac(n, x, jac, ierr, data)
   !! Evaluate the fixed-point map Jacobian.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      do k = 1, n
         jac(k, k) = fixed_point_solution
      end do
      ierr = 0
   end subroutine fixed_point_fjac

   subroutine linear_zero_f(n, x, v, ierr, data)
   !! Evaluate a scaled simple linear zero-finding function.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = x - one
      ierr = 0
   end subroutine linear_zero_f

   subroutine linear_zero_fjac(n, x, jac, ierr, data)
   !! Evaluate the linear zero-finding Jacobian.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      do k = 1, n
         jac(k, k) = one
      end do
      ierr = 0
   end subroutine linear_zero_fjac

   subroutine curve_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate a linear general homotopy and count callback use.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: scale
      type(callback_probe), pointer :: probe

      scale = one
      if (c_associated(data)) then
         call c_f_pointer(data, probe)
         probe%f_calls = probe%f_calls + 1
         scale = probe%scale
      end if

      v = x - (a(1) + lambda*scale*a(2))
      ierr = 0
   end subroutine curve_rho

   subroutine curve_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the general homotopy Jacobian and count callback use.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k
      real(dp) :: scale
      type(callback_probe), pointer :: probe

      scale = one
      if (c_associated(data)) then
         call c_f_pointer(data, probe)
         probe%jac_calls = probe%jac_calls + 1
         scale = probe%scale
      end if

      jac = zero
      jac(:, 1) = -scale*a(2)
      do k = 1, n
         jac(k, k + 1) = one
      end do
      ierr = 0
   end subroutine curve_rhojac

   subroutine blend_rho(n, dima, a, lambda, x, v, ierr, data)
   !! Evaluate the homotopy `lambda*f(x) + (1 - lambda)*(x - a)` of
   !! `f(x) = x - sin(x)/2 - blend_target`. At `lambda = 1` it does not depend on `a`, and
   !! its zero curve is long enough to be restarted by the `df` solver.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = lambda*(x - 0.5_dp*sin(x) - blend_target) + (one - lambda)*(x - a)
      ierr = 0
   end subroutine blend_rho

   subroutine blend_rhojac(n, dima, a, lambda, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[blend_rho]].
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(in) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n + 1)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: k

      jac = zero
      jac(:, 1) = a - 0.5_dp*sin(x) - blend_target
      do k = 1, n
         jac(k, k + 1) = one - 0.5_dp*lambda*cos(x(k))
      end do
      ierr = 0
   end subroutine blend_rhojac

   subroutine blend_rhoa(n, dima, a, lambda, x, ierr, data)
   !! Recompute `a` of [[blend_rho]] such that its zero curve passes through the point, and
   !! count the calls in `probe%f_calls`.
      integer, intent(in) :: n
      integer, intent(in) :: dima
      real(dp), intent(inout) :: a(dima)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      type(callback_probe), pointer :: probe

      if (c_associated(data)) then
         call c_f_pointer(data, probe)
         probe%f_calls = probe%f_calls + 1
      end if

      a = x + lambda*(x - 0.5_dp*sin(x) - blend_target)/(one - lambda)
      ierr = 0
   end subroutine blend_rhoa

   subroutine watson_f(n, x, v, ierr, data)
   !! Evaluate Watson's fixed-point map, whose zero curve is long and has many turns.
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: i

      do i = 1, n
         v(i) = exp(cos(i*sum(x)))
      end do
      ierr = 0
   end subroutine watson_f

   subroutine watson_fjac(n, x, jac, ierr, data)
   !! Evaluate the Jacobian of [[watson_f]].
      integer, intent(in) :: n
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: jac(n, n)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: i

      do i = 1, n
         jac(i, :) = -i*sin(i*sum(x))*exp(cos(i*sum(x)))
      end do
      ierr = 0
   end subroutine watson_fjac

end module test_problems
