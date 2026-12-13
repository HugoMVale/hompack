module hompack_core
!! Core routines used by two or more of the `hompack` solvers.

   use ieee_arithmetic, only: ieee_is_finite
   use iso_c_binding, only: c_ptr, c_null_ptr
   use hompack_kinds, only: dp, zero, one, eps64
   implicit none
   private

   public :: xf_callbacks
   public :: root_state, root, qofs
   public :: fdjac_f, fdjac_rho
   public :: homotopy_map, homotopy_jacobian, factor_jacobian, kernel_tangent

   ! Problem-type "enum"
   integer, parameter, public :: HOMPACK_PROBLEM_NONE = 100
   integer, parameter, public :: HOMPACK_PROBLEM_FIX_POINT = 0
   integer, parameter, public :: HOMPACK_PROBLEM_ZERO_FIND = -1
   integer, parameter, public :: HOMPACK_PROBLEM_CURVE_TRACK = -2

   ! Status codes, shared by all solvers
   integer, parameter, public :: HOMPACK_NONE = 0
   integer, parameter, public :: HOMPACK_SUCCESS = 1
   integer, parameter, public :: HOMPACK_TOL_INCREASED = 2
   integer, parameter, public :: HOMPACK_ITER_LIMIT = 3
   integer, parameter, public :: HOMPACK_RANK_LOSS = 4
   integer, parameter, public :: HOMPACK_LOST_CURVE = 5
   integer, parameter, public :: HOMPACK_NEWTON_FAILED = 6
   integer, parameter, public :: HOMPACK_INPUT_ERROR = 7
   integer, parameter, public :: HOMPACK_MEMORY_ERROR = 8
   integer, parameter, public :: HOMPACK_CALLBACK_ERROR = 9
   integer, parameter, public :: HOMPACK_INTERNAL_ERROR = 10
   integer, parameter, public :: HOMPACK_STOPPED = 11
   integer, parameter, public :: HOMPACK_NONFINITE = 12
   integer, parameter, public :: HOMPACK_INACCURATE = 13
   integer, parameter         :: HOMPACK_STATUS_UNKNOWN = -1

   integer, parameter, public :: HOMPACK_STATUS_TEXT_LEN = 160
   integer, parameter, public :: HOMPACK_MESSAGE_LEN = 512

   type, public :: hompack_status_info
   !! Log level and generic description of a status code.
      integer :: code
         !! Status code.
      character(len=7) :: level
         !! Log level: `INFO`, `WARNING` or `ERROR`.
      character(len=HOMPACK_STATUS_TEXT_LEN) :: text
         !! Generic description.
   end type

   type(hompack_status_info), parameter, public :: HOMPACK_STATUS_TABLE(*) = [ &
      hompack_status_info(HOMPACK_NONE, "INFO", &
         "No operation has been performed."), &
      hompack_status_info(HOMPACK_SUCCESS, "INFO", &
         "Successful completion."), &
      hompack_status_info(HOMPACK_TOL_INCREASED, "WARNING", &
         "Requested tolerances cannot be achieved; tolerances have been increased and the &
         &routine may be called again."), &
      hompack_status_info(HOMPACK_ITER_LIMIT, "WARNING", &
         "Iteration limit reached; call again to continue."), &
      hompack_status_info(HOMPACK_RANK_LOSS, "ERROR", &
         "Jacobian matrix lost full rank."), &
      hompack_status_info(HOMPACK_LOST_CURVE, "ERROR", &
         "Tracking algorithm lost the zero curve and is not making progress; the &
         &tolerances were too lenient. Retry with smaller tolerances."), &
      hompack_status_info(HOMPACK_NEWTON_FAILED, "ERROR", &
         "Newton iteration failed to converge; tolerances may be too stringent."), &
      hompack_status_info(HOMPACK_INPUT_ERROR, "ERROR", &
         "Invalid input parameters."), &
      hompack_status_info(HOMPACK_MEMORY_ERROR, "ERROR", &
         "Memory allocation failed."), &
      hompack_status_info(HOMPACK_CALLBACK_ERROR, "ERROR", &
         "A user callback returned a nonzero error flag."), &
      hompack_status_info(HOMPACK_INTERNAL_ERROR, "ERROR", &
         "Internal error: a BLAS or LAPACK routine rejected an argument. This is a bug in &
         &HOMPACK."), &
      hompack_status_info(HOMPACK_STOPPED, "WARNING", &
         "Stopped by the user: the `monitor` callback returned a nonzero flag."), &
      hompack_status_info(HOMPACK_NONFINITE, "ERROR", &
         "A callback returned a non-finite value (NaN or Inf), at the initial point or at &
         &points that could not be avoided by reducing the step size."), &
      hompack_status_info(HOMPACK_INACCURATE, "WARNING", &
         "The point at lambda=1 could not be located accurately; the Jacobian may be &
         &nearly singular there."), &
      hompack_status_info(HOMPACK_STATUS_UNKNOWN, "ERROR", &
         "Unknown status.") &
      ]
      !! Description of each status code. Rows are found by their `code` (see
      !! [[hompack_status_row]]), so neither their order nor the values of the codes matter.

   public :: hompack_status_row

   type, public :: hompack_status
   !! Status of a solver operation.
      integer :: code = HOMPACK_NONE
         !! Status code indicating the result of the operation.
      character(len=128) :: source = ""
         !! Source of the status message, typically the name of the routine that generated it.
      character(len=256) :: text = ""
         !! Detailed status message.
   contains
      procedure :: ok => hompack_status_ok
      procedure :: message => hompack_status_message
   end type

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

      subroutine rhoa_t(n, dima, a, lambda, x, ierr, data)
      !! User routine to compute a parameter vector \(a\) such that
      !! \(\rho(a, \lambda, x) = 0\) at the given point, used by the `df` solver to restart
      !! the curve from a point on it.
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         integer, intent(in) :: dima
            !! Dimension of the parameter vector \(a\).
         real(dp), intent(inout) :: a(dima)
            !! Parameter vector. On input, its current value.
         real(dp), intent(in) :: lambda
            !! Homotopy parameter \(\lambda\).
         real(dp), intent(in) :: x(n)
            !! Independent variable \(x\).
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine rhoa_t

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

   type :: xf_callbacks
   !! Container to hold user routines for f-suffix (dense Jacobian) methods.
      procedure(f_t), nopass, pointer :: f => null()
         !! Vector function \(f(x)\).
      procedure(fjac_t), nopass, pointer :: fjac => null()
         !! Optional routine to compute the Jacobian of \(f(x)\).
      procedure(rho_t), nopass, pointer :: rho => null()
         !! Homotopy function \(\rho(a, \lambda, x)\).
      procedure(rhojac_t), nopass, pointer :: rhojac => null()
         !! Optional routine to compute the Jacobian of \(\rho(a, \lambda, x)\).
      procedure(rhoa_t), nopass, pointer :: rhoa => null()
         !! Optional routine to recompute \(a\) when the `df` solver restarts a curve.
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

   logical pure function hompack_status_ok(self) result(result)
   !! This function checks if the status code indicates success.

      class(hompack_status), intent(in) :: self
         !! Status object.

      result = (self%code == HOMPACK_SUCCESS)

   end function hompack_status_ok

   pure integer function hompack_status_row(code) result(row)
   !! This function returns the row of [[HOMPACK_STATUS_TABLE]] that describes a status code.
   !! Unrecognized codes map to the row of unknown status.

      integer, intent(in) :: code
         !! Status code.

      row = findloc(HOMPACK_STATUS_TABLE%code, code, dim=1)
      if (row == 0) row = findloc(HOMPACK_STATUS_TABLE%code, HOMPACK_STATUS_UNKNOWN, dim=1)

   end function hompack_status_row

   pure function hompack_status_message(self) result(result)
   !! This function returns the message associated with the status object.

      class(hompack_status), intent(in) :: self
         !! Status object.
      character(len=HOMPACK_MESSAGE_LEN) :: result

      type(hompack_status_info) :: info
      character(len=:), allocatable :: text

      info = HOMPACK_STATUS_TABLE(hompack_status_row(self%code))

      text = trim(info%text)
      if (len_trim(self%text) > 0) then
         text = text//" "//trim(self%text)
      end if

      result = "["//trim(info%level)//", `"//trim(self%source)//"`] "//text

   end function hompack_status_message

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

   subroutine homotopy_map(callbacks, problem_type, n, a, lambda, x, rho, status)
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
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_CALLBACK_ERROR` or `HOMPACK_NONFINITE`.

      real(dp) :: v(n), drho_dlambda(n)
      integer :: ierr

      status = HOMPACK_NONE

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

   subroutine homotopy_jacobian(callbacks, problem_type, n, a, lambda, x, jac, status, rho)
   !! This subroutine assembles the Jacobian \( [\partial\rho/\partial\lambda,
   !! \partial\rho/\partial x] \) of the homotopy map at \( (a,\lambda,x) \) and,
   !! optionally, the value of the map itself. The homotopy of fixed-point and zero-finding
   !! problems is built from `f` and `fjac`; for curve tracking, `rho` and `rhojac` are used.
   !! A Jacobian callback that is not supplied is replaced by forward finite differences.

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
            call callbacks%rho(n, size(a), a, lambda, x, v, ierr, callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_CALLBACK_ERROR
               return
            end if
            if (present(rho)) rho = v
         end if

         if (associated(callbacks%rhojac)) then
            call callbacks%rhojac(n, size(a), a, lambda, x, jac, ierr, callbacks%data)
         else
            call fdjac_rho(callbacks%rho, n, size(a), a, lambda, x, v, jac, ierr, &
                           callbacks%data)
         end if
         if (ierr /= 0) then
            status = HOMPACK_CALLBACK_ERROR
            return
         end if

      else

         call evaluate_f(callbacks, problem_type, n, a, lambda, x, v, map, jac(:, 1), ierr)
         if (ierr /= 0) then
            status = HOMPACK_CALLBACK_ERROR
            return
         end if
         if (present(rho)) rho = map

         ! Columns 2 to n+1: first df(x)/dx, then the homotopy jacobian
         if (associated(callbacks%fjac)) then
            call callbacks%fjac(n, x, jac(:, 2:n + 1), ierr, callbacks%data)
         else
            call fdjac_f(callbacks%f, n, x, v, jac(:, 2:n + 1), ierr, callbacks%data)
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

      use lapack_interfaces, only: dgeqpf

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
