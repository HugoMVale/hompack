module hompack_problem
!! Definition of a problem: its type and the user-supplied callbacks.
   use iso_c_binding, only: c_ptr, c_null_ptr
   use hompack_kinds, only: dp
   implicit none
   private

   public :: problem_callbacks, xf_callbacks, xs_callbacks
   public :: f_t, fjac_t, fjacs_t, rho_t, rhojac_t, rhojacs_t, rhoa_t, monitor_t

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

      subroutine fjacs_t(n, nnz, x, values, ierr, data)
      !! User routine to evaluate the nonzeros of the Jacobian of \(f(x)\), in the order of
      !! the sparsity pattern given to the solver at initialization.
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         integer, intent(in) :: nnz
            !! Number of nonzeros in the sparsity pattern.
         real(dp), intent(in) :: x(n)
            !! Independent variable \(x\).
         real(dp), intent(out) :: values(nnz)
            !! Nonzeros of the Jacobian: `values(p) = df_i/dx_j` with `j = col_ind(p)`, for `p`
            !! from `row_ptr(i)` to `row_ptr(i+1) - 1`.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine fjacs_t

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

      subroutine rhojacs_t(n, dima, nnz, a, lambda, x, values, drho_dlambda, ierr, data)
      !! User routine to evaluate the nonzeros of the Jacobian of \(\rho(a, \lambda, x)\) with
      !! respect to \(x\), in the order of the sparsity pattern given to the solver at
      !! initialization, and the derivative with respect to \(\lambda\).
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         integer, intent(in) :: dima
            !! Dimension of the parameter vector \(a\).
         integer, intent(in) :: nnz
            !! Number of nonzeros in the sparsity pattern.
         real(dp), intent(in) :: a(dima)
            !! Parameter vector \(a\).
         real(dp), intent(in) :: lambda
            !! Homotopy parameter \(\lambda\).
         real(dp), intent(in) :: x(n)
            !! Independent variable \(x\).
         real(dp), intent(out) :: values(nnz)
            !! Nonzeros of the Jacobian: `values(p) = d rho_i/d x_j` with `j = col_ind(p)`, for
            !! `p` from `row_ptr(i)` to `row_ptr(i+1) - 1`.
         real(dp), intent(out) :: drho_dlambda(n)
            !! Derivative `d rho/d lambda`, a full vector.
         integer, intent(out) :: ierr
            !! Error flag. Set to zero on success, or to any nonzero value to abort the solve.
         type(c_ptr), value :: data
            !! User-defined data passed to the function.
      end subroutine rhojacs_t

      subroutine rhoa_t(n, dima, a, lambda, x, ierr, data)
      !! User routine to compute a parameter vector \(a\) such that
      !! \(\rho(a, \lambda, x) = 0\) at the given point, used by the `df` and `ds` solvers to
      !! restart the curve from a point on it.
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

      subroutine monitor_t(n, step, nfev, njev, s, lambda, x, ierr, data)
      !! User routine to monitor the progress of the homotopy curve tracking. It is called
      !! after every accepted step along the curve; a failed step is not reported. The last
      !! step taken before convergence crosses \(\lambda = 1\); the solution at
      !! \(\lambda = 1\) is then computed by root-finding and is not reported to the monitor.
      !! The `df` and `ds` solvers can also go back from a step that passed \(\lambda = 1\), so
      !! the next `s` they report can be smaller than the previous one.
      !! Argument `x` is valid only for the duration of the call. The routine must not call
      !! the solver that is calling it.
         import :: dp, c_ptr
         integer, intent(in) :: n
            !! Problem dimension.
         integer, intent(in) :: step
            !! Cumulative number of steps taken along the curve, starting at 1.
         integer, intent(in) :: nfev
            !! Number of evaluations of `f` or `rho` performed so far, including those of
            !! finite differences.
         integer, intent(in) :: njev
            !! Number of evaluations of `fjac` or `rhojac` performed so far.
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

   type :: problem_callbacks
   !! User routines common to all methods. The routines that evaluate the Jacobian depend on
   !! how it is stored, and are added by the extensions of this type.
      procedure(f_t), nopass, pointer :: f => null()
         !! Vector function \(f(x)\).
      procedure(rho_t), nopass, pointer :: rho => null()
         !! Homotopy function \(\rho(a, \lambda, x)\).
      procedure(rhoa_t), nopass, pointer :: rhoa => null()
         !! Optional routine to recompute \(a\) when the `df` or `ds` solver restarts a curve.
      procedure(monitor_t), nopass, pointer :: monitor => null()
         !! Optional routine called after every step along the curve.
      type(c_ptr) :: data = c_null_ptr
         !! User-defined data passed to all the routines.
   end type

   type, extends(problem_callbacks) :: xf_callbacks
   !! Container to hold user routines for f-suffix (dense Jacobian) methods.
      procedure(fjac_t), nopass, pointer :: fjac => null()
         !! Optional routine to compute the Jacobian of \(f(x)\).
      procedure(rhojac_t), nopass, pointer :: rhojac => null()
         !! Optional routine to compute the Jacobian of \(\rho(a, \lambda, x)\).
   end type

   type, extends(problem_callbacks) :: xs_callbacks
   !! Container to hold user routines for s-suffix (sparse Jacobian) methods.
      procedure(fjacs_t), nopass, pointer :: fjacs => null()
         !! Optional routine to compute the nonzeros of the Jacobian of \(f(x)\).
      procedure(rhojacs_t), nopass, pointer :: rhojacs => null()
         !! Optional routine to compute the nonzeros of the Jacobian of
         !! \(\rho(a, \lambda, x)\).
   end type

end module hompack_problem
