module hompack_numerics
!! Scalar root finding and interpolation.
   use hompack_kinds, only: dp, zero, one, eps64
   implicit none
   private

   public :: root_finder, qofs
   public :: ROOT_RUNNING, ROOT_CONVERGED, ROOT_EXACT, ROOT_POLE, ROOT_NO_SIGN_CHANGE, &
             ROOT_MAX_EVALUATIONS

   ! Outcomes of `root_finder`
   integer, parameter :: ROOT_RUNNING = 0
      !! The iteration has not finished: `f(t)` is needed.
   integer, parameter :: ROOT_CONVERGED = 1
      !! A root is bracketed, and the convergence criterion is satisfied.
   integer, parameter :: ROOT_EXACT = 2
      !! A point was found for which the computed function value is exactly zero.
   integer, parameter :: ROOT_POLE = 3
      !! `abs(f(b))` increased relative to the initial values, suggesting proximity to a
      !! pole or singularity.
   integer, parameter :: ROOT_NO_SIGN_CHANGE = 4
      !! No odd-order root was detected in the interval; a local minimum may have been
      !! encountered.
   integer, parameter :: ROOT_MAX_EVALUATIONS = 5
      !! The maximum number of function evaluations (500) was exceeded.

   integer, parameter :: MAX_EVALUATIONS = 500

   ! What the value passed to `update` is the function value of
   integer, parameter :: AT_FIRST_END = 1, AT_SECOND_END = 2, AT_ITERATE = 3

   type :: root_finder
   !! Finds a root of a continuous real function `f` of one real variable, by a combination
   !! of bisection and the secant rule. The function is evaluated by the caller:
   !!
   !!```fortran
   !! call finder%start(b, c, relerr, abserr)
   !! do while (finder%outcome == ROOT_RUNNING)
   !!    call finder%update(f(finder%t))
   !! end do
   !!```
   !!
   !! Normal input consists of an interval `(b, c)` such that `f(b)*f(c) <= 0`. Each
   !! iteration finds new values of `b` and `c` such that the interval is shrunk and still
   !! brackets the root. The stopping criterion is
   !!
   !!      `abs(b - c) <= 2*(relerr*abs(b) + abserr)`
   !!
   !! `b` and `c` are always redefined so that `abs(f(b)) <= abs(f(c))`. If 0 is a possible
   !! root, one should not choose `abserr = 0`.
   !!
   !! This is a modification of the code `zeroin`, which is explained in "Numerical
   !! Computing: An Introduction", by L. F. Shampine and R. C. Allen.
      real(dp) :: t = zero
         !! Point at which the function is to be evaluated next.
      real(dp) :: b = zero
         !! Best approximation to the root.
      real(dp) :: c = zero
         !! Other end of the bracketing interval.
      integer :: outcome = ROOT_RUNNING
         !! `ROOT_RUNNING` until the iteration finishes, then one of the other `ROOT_*`.
      real(dp), private :: a = zero
         !! Previous iterate, used for the secant step.
      real(dp), private :: fa = zero, fb = zero, fc = zero
         !! Function values at `a`, `b` and `c`.
      real(dp), private :: fx = zero
         !! Largest initial absolute function value, used to detect poles.
      real(dp), private :: re = zero, ae = zero
         !! Relative and absolute error tolerances in effect.
      real(dp), private :: acbs = zero
         !! Half-width of the interval at the last check of its reduction.
      integer, private :: ic = 0
         !! Number of secant steps since then, used to force bisection if convergence stalls.
      integer, private :: evaluations = 0
         !! Number of function evaluations so far.
      integer, private :: stage = AT_FIRST_END
         !! What the value passed to the next `update` is the function value of.
   contains
      procedure :: start => root_finder_start
      procedure :: update => root_finder_update
      procedure :: converged => root_finder_converged
      procedure, private :: iterate => root_finder_iterate
   end type

contains

   subroutine root_finder_start(self, b, c, relerr, abserr)
   !! Start the search for a root in the interval `(b, c)`.

      class(root_finder), intent(out) :: self
         !! Finder.
      real(dp), intent(in) :: b
         !! One end of the interval.
      real(dp), intent(in) :: c
         !! Other end of the interval.
      real(dp), intent(in) :: relerr
         !! Relative error tolerance; not less than the machine epsilon is used.
      real(dp), intent(in) :: abserr
         !! Absolute error tolerance. A nonzero value is recommended when a root near zero
         !! is possible.

      self%b = b
      self%c = c
      self%re = max(relerr, eps64)
      self%ae = max(abserr, zero)
      self%acbs = abs(b - c)
      self%a = c
      self%t = c

   end subroutine root_finder_start

   pure subroutine root_finder_update(self, ft)
   !! Take the function value at `t`, and either set the next `t` or finish.

      class(root_finder), intent(inout) :: self
         !! Finder, with `outcome == ROOT_RUNNING`.
      real(dp), intent(in) :: ft
         !! Value `f(t)`.

      select case (self%stage)
      case (AT_FIRST_END)
         self%fa = ft
         self%t = self%b
         self%stage = AT_SECOND_END

      case (AT_SECOND_END)
         self%fb = ft
         self%fc = self%fa
         self%evaluations = 2
         ! A root at either end of the interval
         if (self%fb == zero) then
            self%outcome = ROOT_EXACT
            return
         else if (self%fc == zero) then
            self%b = self%c
            self%fb = zero
            self%outcome = ROOT_EXACT
            return
         end if
         self%fx = max(abs(self%fb), abs(self%fc))
         self%stage = AT_ITERATE
         call self%iterate()

      case (AT_ITERATE)
         self%fb = ft
         if (self%fb == zero) then
            self%outcome = ROOT_EXACT
            return
         end if
         self%evaluations = self%evaluations + 1
         ! Keep the root bracketed by 'b' and 'c'
         if (sign(one, self%fb) == sign(one, self%fc)) then
            self%c = self%a
            self%fc = self%fa
         end if
         call self%iterate()
      end select

   end subroutine root_finder_update

   pure subroutine root_finder_iterate(self)
   !! Test for convergence, and otherwise compute the next point.

      class(root_finder), intent(inout) :: self
         !! Finder.

      real(dp) :: acmb, cmb, p, q, tol
      logical :: bisect

      associate (a => self%a, b => self%b, c => self%c, &
                 fa => self%fa, fb => self%fb, fc => self%fc)

         ! Interchange 'b' and 'c' so that 'abs(f(b)) <= abs(f(c))'
         if (abs(fc) < abs(fb)) then
            a = b
            fa = fb
            b = c
            fb = fc
            c = a
            fc = fa
         end if

         cmb = (c - b)/2
         acmb = abs(cmb)
         tol = self%re*abs(b) + self%ae

         ! Test stopping criterion and function count
         if (acmb <= tol) then
            if (sign(one, fb) == sign(one, fc)) then
               self%outcome = ROOT_NO_SIGN_CHANGE
            else if (abs(fb) > self%fx) then
               self%outcome = ROOT_POLE
            else
               self%outcome = ROOT_CONVERGED
            end if
            return
         end if
         if (self%evaluations >= MAX_EVALUATIONS) then
            self%outcome = ROOT_MAX_EVALUATIONS
            return
         end if

         ! Calculate the new iterate explicitly as 'b+p/q', where we arrange 'p >= 0'.
         ! The implicit form is used to prevent overflow.
         p = (b - a)*fb
         q = fa - fb
         if (p < zero) then
            p = -p
            q = -q
         end if

         a = b
         fa = fb

         ! Bisect if the bracketing interval has not shrunk enough in the last steps
         bisect = .false.
         self%ic = self%ic + 1
         if (self%ic >= 4) then
            bisect = 8*acmb >= self%acbs
            if (.not. bisect) then
               self%ic = 0
               self%acbs = acmb
            end if
         end if

         if (bisect) then
            b = (c + b)/2
         else if (p <= abs(q)*tol) then
            ! Too small a change: increment by the tolerance
            b = b + sign(tol, cmb)
         else if (p < cmb*q) then
            ! Secant rule, as it remains within the interval
            b = b + p/q
         else
            b = (c + b)/2
         end if

         self%t = b

      end associate

   end subroutine root_finder_iterate

   pure logical function root_finder_converged(self) result(converged)
   !! Whether the search has finished with a root.

      class(root_finder), intent(in) :: self
         !! Finder.

      converged = self%outcome == ROOT_CONVERGED .or. self%outcome == ROOT_EXACT

   end function root_finder_converged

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

end module hompack_numerics
