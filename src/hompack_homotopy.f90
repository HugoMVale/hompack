module hompack_homotopy
!! The homotopy map, its Jacobian, and the tangent to its zero curve.
   use ieee_arithmetic, only: ieee_is_finite
   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_problem, only: xf_callbacks, f_t, fjac_t, rho_t, rhojac_t, &
                              HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_RANK_LOSS, HOMPACK_INTERNAL_ERROR, &
                                   HOMPACK_CALLBACK_ERROR, HOMPACK_NONFINITE
   implicit none
   private

   public :: homotopy_map, homotopy_jacobian, factor_jacobian, kernel_tangent
   public :: fdjac_f, fdjac_rho

contains

   subroutine evaluate_f(callbacks, problem_type, n, a, lambda, x, v, rho, drho_dlambda, ierr)
   !! Evaluate `f` for a fixed-point or zero-finding problem, and build from it the
   !! homotopy map and its derivative with respect to `lambda`.

      type(xf_callbacks), intent(in) :: callbacks
      integer, intent(in) :: problem_type
      integer, intent(in) :: n
      real(dp), intent(in) :: a(n)
      real(dp), intent(in) :: lambda
      real(dp), intent(in) :: x(n)
      real(dp), intent(out) :: v(n)
         !! Value of `f(x)`.
      real(dp), intent(out) :: rho(n)
         !! Value of the homotopy map. Undefined if `ierr` is not zero.
      real(dp), intent(out) :: drho_dlambda(n)
         !! `d rho/d lambda`. Undefined if `ierr` is not zero.
      integer, intent(out) :: ierr
         !! Error flag of the callback.

      call callbacks%f(n, x, v, ierr, callbacks%data)
      if (ierr /= 0) return

      if (problem_type == HOMPACK_PROBLEM_FIX_POINT) then
         ! d rho/d lambda = a - f(x)
         drho_dlambda = a - v
      else
         ! d rho/d lambda = f(x) - x + a
         drho_dlambda = v - x + a
      end if
      rho = x - a + lambda*drho_dlambda

   end subroutine evaluate_f

   subroutine homotopy_map(callbacks, problem_type, n, a, lambda, x, rho, nfev, status)
   !! This subroutine evaluates the homotopy map at \( (a,\lambda,x) \), without its
   !! Jacobian. The arguments are those of [[homotopy_jacobian]].

      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function evaluation subroutines.
      integer, intent(in) :: problem_type
         !! Problem type: `HOMPACK_PROBLEM_FIX_POINT`, `HOMPACK_PROBLEM_ZERO_FIND` or
         !! `HOMPACK_PROBLEM_CURVE_TRACK`.
      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in), contiguous :: a(:)
         !! Parameter vector of the homotopy.
      real(dp), intent(in) :: lambda
         !! Homotopy parameter.
      real(dp), intent(in) :: x(n)
         !! Independent variable.
      real(dp), intent(out) :: rho(n)
         !! Value of the homotopy map.
      integer, intent(inout) :: nfev
         !! Number of evaluations of `f` or `rho`, incremented by one, also if it fails.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_CALLBACK_ERROR` or `HOMPACK_NONFINITE`.

      real(dp) :: v(n), drho_dlambda(n)
      integer :: ierr

      status = HOMPACK_NONE
      nfev = nfev + 1

      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         call callbacks%rho(n, size(a), a, lambda, x, rho, ierr, callbacks%data)
      else
         call evaluate_f(callbacks, problem_type, n, a, lambda, x, v, rho, drho_dlambda, ierr)
      end if

      if (ierr /= 0) then
         status = HOMPACK_CALLBACK_ERROR
      else if (.not. all(ieee_is_finite(rho))) then
         status = HOMPACK_NONFINITE
      end if

   end subroutine homotopy_map

   subroutine homotopy_jacobian(callbacks, problem_type, n, a, lambda, x, jac, nfev, njev, &
                                status, rho)
   !! This subroutine assembles the Jacobian \( [\partial\rho/\partial\lambda,
   !! \partial\rho/\partial x] \) of the homotopy map at \( (a,\lambda,x) \) and,
   !! optionally, the value of the map itself. The homotopy of fixed-point and zero-finding
   !! problems is built from `f` and `fjac`; for curve tracking, `rho` and `rhojac` are used.
   !! A Jacobian callback that is not supplied is replaced by forward finite differences,
   !! whose evaluations of `f` or `rho` are counted in `nfev`, and not in `njev`.

      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      integer, intent(in) :: problem_type
         !! Problem type: `HOMPACK_PROBLEM_FIX_POINT`, `HOMPACK_PROBLEM_ZERO_FIND` or
         !! `HOMPACK_PROBLEM_CURVE_TRACK`.
      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in), contiguous :: a(:)
         !! Parameter vector of the homotopy.
      real(dp), intent(in) :: lambda
         !! Homotopy parameter.
      real(dp), intent(in) :: x(n)
         !! Independent variable.
      real(dp), intent(out) :: jac(n, n + 1)
         !! Jacobian of the homotopy map. Column 1 is `d rho/d lambda` and column `k+1` is
         !! `d rho/d x(k)`.
      integer, intent(inout) :: nfev
         !! Number of evaluations of `f` or `rho`, including those of finite differences.
         !! Counted as they are requested, also if one fails.
      integer, intent(inout) :: njev
         !! Number of evaluations of the user's Jacobian callbacks `fjac` or `rhojac`, also
         !! if one fails.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_CALLBACK_ERROR` or `HOMPACK_NONFINITE`.
      real(dp), intent(out), optional :: rho(n)
         !! Value of the homotopy map.

      real(dp) :: v(n), map(n)
      integer :: k, ierr

      status = HOMPACK_NONE

      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then

         ! The value of the map is needed if requested, or by the finite differences
         if (present(rho) .or. .not. associated(callbacks%rhojac)) then
            nfev = nfev + 1
            call callbacks%rho(n, size(a), a, lambda, x, v, ierr, callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_CALLBACK_ERROR
               return
            end if
            if (present(rho)) rho = v
         end if

         if (associated(callbacks%rhojac)) then
            njev = njev + 1
            call callbacks%rhojac(n, size(a), a, lambda, x, jac, ierr, callbacks%data)
         else
            call fdjac_rho(callbacks%rho, n, size(a), a, lambda, x, v, jac, ierr, &
                           callbacks%data, nfev)
         end if
         if (ierr /= 0) then
            status = HOMPACK_CALLBACK_ERROR
            return
         end if

      else

         nfev = nfev + 1
         call evaluate_f(callbacks, problem_type, n, a, lambda, x, v, map, jac(:, 1), ierr)
         if (ierr /= 0) then
            status = HOMPACK_CALLBACK_ERROR
            return
         end if
         if (present(rho)) rho = map

         ! Columns 2 to n+1: first df(x)/dx, then the homotopy jacobian
         if (associated(callbacks%fjac)) then
            njev = njev + 1
            call callbacks%fjac(n, x, jac(:, 2:n + 1), ierr, callbacks%data)
         else
            call fdjac_f(callbacks%f, n, x, v, jac(:, 2:n + 1), ierr, callbacks%data, nfev)
         end if
         if (ierr /= 0) then
            status = HOMPACK_CALLBACK_ERROR
            return
         end if

         if (problem_type == HOMPACK_PROBLEM_FIX_POINT) then
            ! i - lambda*df(x)
            jac(:, 2:n + 1) = -lambda*jac(:, 2:n + 1)
            do k = 1, n
               jac(k, k + 1) = one + jac(k, k + 1)
            end do
         else
            ! lambda*df(x) + (1 - lambda)*i
            jac(:, 2:n + 1) = lambda*jac(:, 2:n + 1)
            do k = 1, n
               jac(k, k + 1) = one - lambda + jac(k, k + 1)
            end do
         end if

      end if

      ! A non-finite homotopy map or Jacobian would propagate silently through the QR
      ! factorization, and only surface later as a misleading failure
      if (.not. all(ieee_is_finite(jac))) status = HOMPACK_NONFINITE
      if (present(rho)) then
         if (.not. all(ieee_is_finite(rho))) status = HOMPACK_NONFINITE
      end if

   end subroutine homotopy_jacobian

   subroutine factor_jacobian(n, qr, pivot, tau, work, status)
   !! This subroutine reduces the homotopy Jacobian to upper triangular form, by a QR
   !! decomposition with column pivoting, and checks that it has full rank.

      use hompack_lapack_interfaces, only: dgeqpf

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(inout) :: qr(n, n + 1)
         !! On input, the Jacobian of the homotopy map. On output, its QR factorization.
      integer, intent(out) :: pivot(n + 1)
         !! Column permutation of the factorization.
      real(dp), intent(out) :: tau(n + 1)
         !! Scalar factors of the elementary reflectors.
      real(dp), intent(out) :: work(3*n + 3)
         !! Workspace.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS` or `HOMPACK_INTERNAL_ERROR`.

      integer :: info

      status = HOMPACK_NONE

      pivot = 0
      call dgeqpf(n, n + 1, qr, n, pivot, tau, work, info)
      if (info /= 0) then
         ! Illegal argument; not possible with the dimensions used here
         status = HOMPACK_INTERNAL_ERROR
         return
      end if

      if (abs(qr(n, n)) <= abs(qr(1, 1))*eps64) status = HOMPACK_RANK_LOSS

   end subroutine factor_jacobian

   pure subroutine kernel_tangent(n, qr, pivot, ypold, z, yp)
   !! This subroutine computes the unit vector `yp` spanning the kernel of the homotopy
   !! Jacobian, i.e., the tangent `dy/ds` to the zero curve, from the factorization produced
   !! by [[factor_jacobian]]. The sign is chosen so that `yp` makes an acute angle with
   !! `ypold`.

      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: qr(n, n + 1)
         !! QR factorization of the Jacobian.
      integer, intent(in) :: pivot(n + 1)
         !! Column permutation of the factorization.
      real(dp), intent(in) :: ypold(n + 1)
         !! Unit tangent vector at the previous point.
      real(dp), intent(out) :: z(n + 1)
         !! Workspace.
      real(dp), intent(out) :: yp(n + 1)
         !! Unit tangent vector.

      integer :: i

      z(n + 1) = one
      do i = n, 1, -1
         z(i) = -dot_product(qr(i, i + 1:n + 1), z(i + 1:n + 1))/qr(i, i)
      end do
      yp(pivot) = z/norm2(z)
      if (dot_product(yp, ypold) < zero) yp = -yp

   end subroutine kernel_tangent

   elemental pure function fd_step(x, backward) result(h)
   !! Forward-difference step for a variable with value `x`: `sqrt(eps)*max(|x|, 1)`,
   !! adjusted so that `x + h` is exactly representable. If `backward` is true, the step
   !! is negative.

      real(dp), intent(in) :: x
         !! Value of the perturbed variable.
      logical, intent(in), optional :: backward
         !! Use a negative step.
      real(dp) :: h

      h = sqrt(eps64)*max(abs(x), one)
      if (present(backward)) then
         if (backward) h = -h
      end if
      h = (x + h) - x

   end function fd_step

   subroutine fdjac_f(f, n, x, f0, jac, ierr, data, nfev)
   !! This subroutine approximates the Jacobian of \(f(x)\) by forward finite differences,
   !! \( J_{:,k} \approx (f(x + h_k e_k) - f(x))/h_k \), at a cost of `n` evaluations of `f`.
   !! The value `f0 = f(x)` must be supplied by the caller. The accuracy is of order
   !! \( \sqrt{\epsilon} \) relative to the scale of the Jacobian.

      procedure(f_t) :: f
         !! User routine to evaluate the function \(f(x)\).
      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in) :: x(n)
         !! Point at which the Jacobian is evaluated.
      real(dp), intent(in) :: f0(n)
         !! Function value `f(x)`.
      real(dp), intent(out) :: jac(n, n)
         !! Jacobian matrix, `jac(:, k) = df/dx(k)`.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success, otherwise the nonzero flag returned by `f`.
      type(c_ptr), value :: data
         !! User-defined data passed to `f`.
      integer, intent(inout), optional :: nfev
         !! If present, incremented by one per evaluation of `f`, also if it fails.

      integer :: k
      real(dp) :: h
      real(dp) :: xp(n)

      ierr = 0
      xp = x
      do k = 1, n
         h = fd_step(x(k))
         xp(k) = x(k) + h
         if (present(nfev)) nfev = nfev + 1
         call f(n, xp, jac(:, k), ierr, data)
         if (ierr /= 0) return
         jac(:, k) = (jac(:, k) - f0)/h
         xp(k) = x(k)
      end do

   end subroutine fdjac_f

   subroutine fdjac_rho(rho, n, dima, a, lambda, x, f0, jac, ierr, data, nfev)
   !! This subroutine approximates the Jacobian of \( \rho(a, \lambda, x) \) with respect
   !! to \( (\lambda, x) \) by forward finite differences, at a cost of `n+1` evaluations
   !! of `rho`. The value `f0 = rho(a, lambda, x)` must be supplied by the caller. The
   !! step in \( \lambda \) is reversed if the forward step would take \( \lambda \) above 1,
   !! so that `rho` is not evaluated beyond the end of the homotopy interval.

      procedure(rho_t) :: rho
         !! User routine to evaluate the homotopy function \(\rho(a, \lambda, x)\).
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector.
      real(dp), intent(in) :: a(dima)
         !! Parameter vector.
      real(dp), intent(in) :: lambda
         !! Homotopy parameter.
      real(dp), intent(in) :: x(n)
         !! Independent variable.
      real(dp), intent(in) :: f0(n)
         !! Homotopy function value `rho(a, lambda, x)`.
      real(dp), intent(out) :: jac(n, n + 1)
         !! Jacobian matrix. Column 1 is `d rho/d lambda` and column `k+1` is
         !! `d rho/d x(k)`.
      integer, intent(out) :: ierr
         !! Error flag. Zero on success, otherwise the nonzero flag returned by `rho`.
      type(c_ptr), value :: data
         !! User-defined data passed to `rho`.
      integer, intent(inout), optional :: nfev
         !! If present, incremented by one per evaluation of `rho`, also if it fails.

      integer :: k
      real(dp) :: h
      real(dp) :: xp(n)

      ierr = 0

      ! Derivative with respect to lambda
      h = fd_step(lambda)
      if (lambda + h > one) h = fd_step(lambda, backward=.true.)
      if (present(nfev)) nfev = nfev + 1
      call rho(n, dima, a, lambda + h, x, jac(:, 1), ierr, data)
      if (ierr /= 0) return
      jac(:, 1) = (jac(:, 1) - f0)/h

      ! Derivatives with respect to x
      xp = x
      do k = 1, n
         h = fd_step(x(k))
         xp(k) = x(k) + h
         if (present(nfev)) nfev = nfev + 1
         call rho(n, dima, a, lambda, xp, jac(:, k + 1), ierr, data)
         if (ierr /= 0) return
         jac(:, k + 1) = (jac(:, k + 1) - f0)/h
         xp(k) = x(k)
      end do

   end subroutine fdjac_rho

end module hompack_homotopy
