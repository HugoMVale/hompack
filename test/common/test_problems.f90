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

   real(dp), parameter, public :: fixed_point_solution = 0.5_dp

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

   subroutine brown_f(x, v, ierr, data)
   !! Evaluate Brown's almost-linear zero-finding function.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: n

      n = size(x)
      v(1) = product(x) - one
      v(2:n) = sum(x) - real(n + 1, kind=dp) + x(2:n)
      ierr = 0
   end subroutine brown_f

   subroutine brown_fjac(x, v, k, ierr, data)
   !! Evaluate column `k` of Brown's function Jacobian.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(in) :: k
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      integer :: j, n
      real(dp) :: prod

      n = size(x)
      prod = one
      do j = 1, k - 1
         prod = prod*x(j)
      end do
      do j = k + 1, n
         prod = prod*x(j)
      end do
      v(1) = prod
      v(2:n) = one
      if (k > 1) v(k) = v(k) + one
      ierr = 0
   end subroutine brown_fjac

   subroutine fixed_point_f(x, v, ierr, data)
   !! Evaluate the reusable fixed-point test map.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = fixed_point_solution*x + fixed_point_solution**2
      ierr = 0
   end subroutine fixed_point_f

   subroutine fixed_point_fjac(x, v, k, ierr, data)
   !! Evaluate column `k` of the fixed-point map Jacobian.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(in) :: k
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = zero
      v(k) = fixed_point_solution
      ierr = 0
   end subroutine fixed_point_fjac

   subroutine linear_zero_f(x, v, ierr, data)
   !! Evaluate a scaled simple linear zero-finding function.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = x - one
      ierr = 0
   end subroutine linear_zero_f

   subroutine linear_zero_fjac(x, v, k, ierr, data)
   !! Evaluate column `k` of the linear zero-finding Jacobian.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(in) :: k
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      v = zero
      v(k) = one
      ierr = 0
   end subroutine linear_zero_fjac

   subroutine curve_rho(a, lambda, x, v, ierr, data)
   !! Evaluate a linear general homotopy and count callback use.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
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

   subroutine curve_rhojac(a, lambda, x, v, k, ierr, data)
   !! Evaluate a general homotopy Jacobian column and count callback use.
      real(dp), intent(in) :: a(:)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(in) :: k
      integer, intent(out) :: ierr
      type(c_ptr), value :: data

      real(dp) :: scale
      type(callback_probe), pointer :: probe

      scale = one
      if (c_associated(data)) then
         call c_f_pointer(data, probe)
         probe%jac_calls = probe%jac_calls + 1
         scale = probe%scale
      end if

      if (k == 1) then
         v = -scale*a(2)
      else
         v = zero
         v(k - 1) = one
      end if
      ierr = 0
   end subroutine curve_rhojac

end module test_problems
