module hompack_core
!! Core routines used by two or more of the `hompack` solvers.

   use iso_c_binding, only: c_ptr, c_null_ptr
   use hompack_kinds, only: dp
   implicit none
   private

   public :: hompack_xf_callbacks
   public :: root_state, root, qofs
   public :: fdjac_f, fdjac_rho

   ! Problem-type "enum"
   integer, parameter, public :: HOMPACK_PROBLEM_NONE = 100
   integer, parameter, public :: HOMPACK_PROBLEM_FIX_POINT = 0
   integer, parameter, public :: HOMPACK_PROBLEM_ZERO_FIND = -1
   integer, parameter, public :: HOMPACK_PROBLEM_CURVE_TRACK = -2

   abstract interface
      subroutine f_t(n, x, v, ierr, data)
      !! User routine to evaluate the function \(f(x)\).
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         real(dp), intent(in) :: x(n)
            !! Independent variable \(x\).
         real(dp), intent(out) :: v(n)
            !! Function value vector `v = f(x)`.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine f_t

      subroutine fjac_t(n, x, jac, ierr, data)
      !! User routine to evaluate the Jacobian of \(f(x)\).
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         real(dp), intent(in) :: x(n)
            !! Independent variable \(x\).
         real(dp), intent(out) :: jac(n, n)
            !! Full Jacobian matrix, `jac(i, j) = df_i/dx_j`.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine fjac_t

      subroutine rho_t(n, dima, a, lambda, x, v, ierr, data)
      !! User routine to evaluate the homotopy function \(\rho(a, \lambda, x)\).
         import :: dp, c_ptr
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
            !! Homotopy function value vector `v = rho(a, lambda, x)`.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine rho_t

      subroutine rhojac_t(n, dima, a, lambda, x, jac, ierr, data)
      !! User routine to evaluate the Jacobian of \(\rho(a, \lambda, x)\).
         import :: dp, c_ptr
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
            !! Full Jacobian matrix with respect to \( (\lambda, x) \). Column 1 is
            !! `d rho/d lambda` and column `j+1` is `d rho/d x_j`.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine rhojac_t

      subroutine monitor_t(n, step, nfe, s, lambda, x, ierr, data)
      !! User routine to monitor the progress of the homotopy curve tracking. It is called
      !! after every accepted step along the curve; a failed step is not reported. The last
      !! step taken before convergence crosses \(\lambda = 1\); the solution at
      !! \(\lambda = 1\) is then computed by root-finding and is not reported to the monitor.
      !! Argument `x` is valid only for the duration of the call.
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         integer, intent(in) :: step
            !! Cumulative number of steps taken along the curve, starting at 1.
         integer, intent(in) :: nfe
            !! Number of homotopy/Jacobian evaluations performed so far.
         real(dp), intent(in) :: s
            !! Arc length of the curve followed so far.
         real(dp), intent(in) :: lambda
            !! Current value of the homotopy parameter \(\lambda\).
         real(dp), intent(in) :: x(n)
            !! Current value of the independent variable \(x\).
         integer, intent(out) :: ierr
            !! Stop flag. Set to zero to continue, or to any nonzero value to stop the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine monitor_t
   end interface

   type :: hompack_xf_callbacks
   !! Container to hold user routines for f-suffix (dense Jacobian) methods.
      procedure(f_t), nopass, pointer :: f => null()
         !! Vector function \(f(x)\).
      procedure(fjac_t), nopass, pointer :: fjac => null()
         !! Optional routine to compute the Jacobian of \(f(x)\).
      procedure(rho_t), nopass, pointer :: rho => null()
         !! Homotopy function \(\rho(a, \lambda, x)\).
      procedure(rhojac_t), nopass, pointer :: rhojac => null()
         !! Optional routine to compute the Jacobian of \(\rho(a, \lambda, x)\).
      procedure(monitor_t), nopass, pointer :: monitor => null()
         !! Optional routine called after every step along the curve.
      type(c_ptr) :: data = c_null_ptr
   end type

   type :: hompack_xs_callbacks
   !! Container to hold user routines for s-suffix (sparse Jacobian) methods.
   !! To be implemented in the future.
      procedure(f_t), nopass, pointer :: f => null()
      ! procedure(fjacs_t), nopass, pointer :: fjacs => null()
      procedure(rho_t), nopass, pointer :: rho => null()
      ! procedure(rhojacs_t), nopass, pointer :: rhojacs => null()
      type(c_ptr) :: data = c_null_ptr
   end type

   type :: root_state
   !! State variables for [[root]].
      real(dp) :: a
         !! Previous iterate point used for secant step calculation.
      real(dp) :: acbs
         !! Width of the bracketing interval at the last forced bisection checkpoint.
      real(dp) :: acmb
         !! Absolute value of half the current interval length, `|(c - b)/2|`.
      real(dp) :: ae
         !! Internal absolute error tolerance bound, `max(abserr, 0.0)`.
      real(dp) :: cmb
         !! Half-interval vector representation, `(c - b)/2`.
      real(dp) :: fa
         !! Function value evaluated at point `a`, `f(a)`.
      real(dp) :: fb
         !! Function value evaluated at point `b`, `f(b)`.
      real(dp) :: fc
         !! Function value evaluated at point `c`, `f(c)`.
      real(dp) :: fx
         !! Maximum initial absolute function value, used to detect poles or divergence.
      real(dp) :: p
         !! Numerator of the proposed secant step update fraction `(p/q)`.
      real(dp) :: q
         !! Denominator of the proposed secant step update fraction `(p/q)`.
      real(dp) :: re
         !! Internal relative error tolerance bound, `max(relerr, epsilon)`.
      real(dp) :: tol
         !! Dynamic convergence tolerance threshold for the current iteration step.
      integer  :: ic
         !! Counter of sequential secant steps used to force bisection if convergence stalls.
      integer  :: fcount
         !! Total number of function evaluations completed so far.
   end type

contains

   subroutine root(t, ft, b, c, relerr, abserr, iflag, state)
   !! This subroutine computes a root of the nonlinear equation `f(x) = 0` where `f(x)`
   !! is a continuous real function of a single real variable `x`. The method used is a
   !! combination of bisection and the secant rule.
   !!
   !! Normal input consists of a continuous function `f` and an interval `(b, c)` such
   !! that `f(b) * f(c) <= 0.0` . Each iteration finds new values of `b` and `c` such that
   !! the interval `(b, c)` is shrunk and `f(b) * f(c) <= 0.0` . The stopping criterion is
   !!
   !!      `abs(b - c) <= 2.0 * (relerr * abs(b) + abserr)`
   !!
   !! where `relerr` = relative error and `abserr` = absolute error are input quantities.
   !! Set the flag, `iflag`, positive to initialize the computation. As `b`, `c` and
   !! `iflag` are used for both input and output, they must be variables in the calling
   !! program.
   !!
   !! If 0 is a possible root, one should not choose `abserr = 0.0` .
   !!
   !! The output value of `b` is the better approximation to a root as `b` and `c` are
   !! always redefined so that `abs(f(b)) <= abs(f(c))` .
   !!
   !! To solve the equation, `root` must evaluate `f(x)` repeatedly. This is done in the
   !! calling program. When an evaluation of `f` is needed at `t`, `root` returns with
   !! `iflag` negative. Evaluate `ft = f(t)` and call `root` again. Do not alter `iflag`.
   !! When the computation is complete, `root` returns to the calling program with `iflag`
   !! positive.
   !!
   !! This code is a modification of the code `zeroin` which is completely explained and
   !! documented in the text: "Numerical Computing: An Introduction", by L. F. Shampine and
   !! R. C. Allen.

      use hompack_kinds, only: one, zero, eps64
      implicit none

      real(dp), intent(inout) :: t
         !! Point at which the function is to be evaluated.
         !! On output with `iflag < 0`, `t` contains the next point where the caller must
         !! evaluate the function and set `ft = f(t)` before calling `root` again.
         !! When the iteration terminates successfully, `t` contains the final evaluation
         !! point associated with the computed root approximation.
      real(dp), intent(inout) :: ft
         !! Function value at `t`.
         !! When `iflag < 0`, the caller must compute `ft = f(t)` and call `root` again
         !! without modifying `iflag`.
      real(dp), intent(inout) :: b
         !! Lower endpoint of the current bracketing interval.
         !! On input, together with `c`, defines an interval containing a root, typically
         !! satisfying `f(b)*f(c) <= 0`.
         !! On output, contains the best approximation to the root. The algorithm
         !! maintains `abs(f(b)) <= abs(f(c))`.
      real(dp), intent(inout) :: c
         !! Upper endpoint of the current bracketing interval.
         !! On output, contains the second endpoint of the final bracketing interval.
      real(dp), intent(in) :: relerr
         !! Relative error tolerance.
         !! Convergence is declared when `abs(b-c) <= 2*(relerr*abs(b) + abserr)`.
      real(dp), intent(in) :: abserr
         !! Absolute error tolerance.
         !! Used together with `relerr` in the convergence test.
         !! A nonzero value is recommended when a root near zero is possible.
      integer, intent(inout) :: iflag
         !! Reverse-communication control and status flag.
         !!
         !! On input, set to a positive value to initialize the computation.
         !! During iteration, negative values indicate that the caller must evaluate the
         !! function at the point returned in `t` and then call `root` again without
         !! changing `iflag`.
         !!
         !! On successful or terminating return:
         !!
         !! * `1` : root bracketed and convergence criterion satisfied.
         !! * `2` : a point was found for which the computed function value is exactly
         !!         zero.
         !! * `3` : `abs(f(b))` increased relative to the initial values, suggesting
         !!         proximity to a pole or singularity.
         !! * `4` : no odd-order root was detected in the interval; a local minimum
         !!         may have been encountered.
         !! * `5` : maximum number of function evaluations (500) exceeded.
      type(root_state), intent(inout) :: state
         !! Internal state of the root-finding iteration. The caller should not modify it.
         !! Used internally by `root` to maintain the state of the iteration across calls.

      integer, parameter :: max_fcount = 500

      associate (a => state%a, acbs => state%acbs, acmb => state%acmb, &
                 ae => state%ae, cmb => state%cmb, fa => state%fa, &
                 fb => state%fb, fc => state%fc, fx => state%fx, &
                 p => state%p, q => state%q, re => state%re, &
                 tol => state%tol, ic => state%ic, fcount => state%fcount)

         if (iflag >= 0) go to 100
         iflag = abs(iflag)
         if (iflag == 1) go to 200
         if (iflag == 2) go to 300
         if (iflag == 3) go to 400

100      re = max(relerr, eps64)
         ae = max(abserr, zero)
         ic = 0
         acbs = abs(b - c)
         a = c
         t = a
         iflag = -1
         return
200      fa = ft
         t = b
         iflag = -2
         return
300      fb = ft
         fc = fa
         fcount = 2
         fx = max(abs(fb), abs(fc))
1        if (abs(fc) >= abs(fb)) go to 2

         ! Interchange 'b' and 'c' so that 'abs(f(b))<=abs(f(c))'
         a = b
         fa = fb
         b = c
         fb = fc
         c = a
         fc = fa
2        cmb = (c - b)/2
         acmb = abs(cmb)
         tol = re*abs(b) + ae

         ! Test stopping criterion and function count
         if (acmb <= tol) go to 8
         if (fcount >= max_fcount) go to 12

         ! Calculate new iterate explicitly as 'b+p/q' where we arrange 'p>=0'.
         ! The implicit form is used to prevent overflow.
         p = (b - a)*fb
         q = fa - fb
         if (p >= zero) go to 3
         p = -p
         q = -q

         ! Update 'a', check if reduction in the size of bracketing interval is
         ! satisfactory. If not bisect until it is.
3        a = b
         fa = fb
         ic = ic + 1
         if (ic < 4) go to 4
         if (8*acmb >= acbs) go to 6
         ic = 0
         acbs = acmb

         ! Test for too small a change
4        if (p > abs(q)*tol) go to 5

         ! Increment by tolerance
         b = b + sign(tol, cmb)
         go to 7

         ! Accept the secant step only if it remains within the interval
5        if (p >= cmb*q) go to 6

         ! Use secant rule
         b = b + p/q
         go to 7

         ! Use bisection
6        b = (c + b)/2

         ! Have completed computation for new iterate 'b'
7        t = b
         iflag = -3
         return
400      fb = ft
         if (fb == zero) go to 9
         fcount = fcount + 1
         if (sign(one, fb) /= sign(one, fc)) go to 1
         c = a
         fc = fa
         go to 1

         ! Finished. Set 'iflag'.
8        if (sign(one, fb) == sign(one, fc)) go to 11
         if (abs(fb) > fx) go to 10
         iflag = 1
         return
9        iflag = 2
         return
10       iflag = 3
         return
11       iflag = 4
         return
12       iflag = 5
         return

      end associate

   end subroutine root

   elemental pure function fd_step(x, backward) result(h)
   !! Forward-difference step for a variable with value `x`: `sqrt(eps)*max(|x|, 1)`,
   !! adjusted so that `x + h` is exactly representable. If `backward` is true, the step
   !! is negative.

      use hompack_kinds, only: one, eps64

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

   subroutine fdjac_f(f, n, x, f0, jac, ierr, data)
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

      integer :: k
      real(dp) :: h
      real(dp) :: xp(n)

      ierr = 0
      xp = x
      do k = 1, n
         h = fd_step(x(k))
         xp(k) = x(k) + h
         call f(n, xp, jac(:, k), ierr, data)
         if (ierr /= 0) return
         jac(:, k) = (jac(:, k) - f0)/h
         xp(k) = x(k)
      end do

   end subroutine fdjac_f

   subroutine fdjac_rho(rho, n, dima, a, lambda, x, f0, jac, ierr, data)
   !! This subroutine approximates the Jacobian of \( \rho(a, \lambda, x) \) with respect
   !! to \( (\lambda, x) \) by forward finite differences, at a cost of `n+1` evaluations
   !! of `rho`. The value `f0 = rho(a, lambda, x)` must be supplied by the caller. The
   !! step in \( \lambda \) is reversed if the forward step would take \( \lambda \) above 1,
   !! so that `rho` is not evaluated beyond the end of the homotopy interval.

      use hompack_kinds, only: one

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

      integer :: k
      real(dp) :: h
      real(dp) :: xp(n)

      ierr = 0

      ! Derivative with respect to lambda
      h = fd_step(lambda)
      if (lambda + h > one) h = fd_step(lambda, backward=.true.)
      call rho(n, dima, a, lambda + h, x, jac(:, 1), ierr, data)
      if (ierr /= 0) return
      jac(:, 1) = (jac(:, 1) - f0)/h

      ! Derivatives with respect to x
      xp = x
      do k = 1, n
         h = fd_step(x(k))
         xp(k) = x(k) + h
         call rho(n, dima, a, lambda, xp, jac(:, k + 1), ierr, data)
         if (ierr /= 0) return
         jac(:, k + 1) = (jac(:, k + 1) - f0)/h
         xp(k) = x(k)
      end do

   end subroutine fdjac_rho

   elemental pure function qofs(f0, fp0, f1, fp1, dels, s) result(result)
   !! This function computes the Hermite cubic interpolant at a point `s`.

      real(dp), intent(in) :: f0
         !! Function value at the start of the interval.
      real(dp), intent(in) :: fp0
         !! Derivative value at the start of the interval.
      real(dp), intent(in) :: f1
         !! Function value at the end of the interval.
      real(dp), intent(in) :: fp1
         !! Derivative value at the end of the interval.
      real(dp), intent(in) :: dels
         !! Width of the interpolation interval.
      real(dp), intent(in) :: s
         !! Local coordinate of the interpolation point to the start.
      real(dp) :: result

      real(dp) :: dd01, dd001, dd011, dd0011

      ! Calculate divided differences sequentially
      dd01 = (f1 - f0)/dels
      dd001 = (dd01 - fp0)/dels
      dd011 = (fp1 - dd01)/dels
      dd0011 = (dd011 - dd001)/dels

      ! Evaluate the cubic polynomial using Horner's method
      result = ((dd0011*(s - dels) + dd001)*s + fp0)*s + f0

   end function qofs

end module hompack_core
