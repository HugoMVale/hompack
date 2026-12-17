module hompack_ode
!! Variable-order, variable-step Adams PECE integrator with interpolation, for systems of
!! ordinary differential equations \( dy/dt = f(t,y) \).
!!
!! This is a modernization of the codes `step` and `intrp` of L. F. Shampine and
!! M. K. Gordon, as adapted for HOMPACK. The method and the implementation are explained in
!! "Computer Solution of Ordinary Differential Equations: The Initial Value Problem", by
!! L. F. Shampine and M. K. Gordon, 1975.
!!
!! All the information needed to continue an integration is held by [[adams_integrator]],
!! so independent integrations can proceed concurrently.

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_NONFINITE, HOMPACK_LINEAR_FAILED
   implicit none
   private

   public :: ode_system, adams_integrator

   integer, parameter :: MAX_ORDER = 12
      !! Maximum order of the method.

   type, abstract :: ode_system
   !! System of ordinary differential equations. Extend it with the data needed to evaluate
   !! the right-hand side.
   contains
      procedure(derivative_i), deferred :: derivative
         !! Right-hand side \( f(t,y) \).
   end type

   abstract interface
      subroutine derivative_i(self, t, y, yp, status)
      !! Evaluate \( dy/dt = f(t,y) \).
         import :: ode_system, dp
         class(ode_system), intent(inout) :: self
            !! System being integrated.
         real(dp), intent(in) :: t
            !! Independent variable.
         real(dp), intent(in), contiguous :: y(:)
            !! Solution.
         real(dp), intent(out), contiguous :: yp(:)
            !! Derivative.
         integer, intent(out) :: status
            !! `HOMPACK_NONE` on success. `HOMPACK_NONFINITE` or `HOMPACK_LINEAR_FAILED` if
            !! the derivative cannot be represented or computed at this point, in which case
            !! the integrator tries a smaller step.
            !! Any other value aborts the step, and is returned to its caller.
      end subroutine derivative_i
   end interface

   type :: adams_integrator
   !! State of an integration. The solution `y` itself is owned by the caller, which passes
   !! it to [[adams_integrator:step]] and [[adams_integrator:interpolate]].
      real(dp) :: t = zero
         !! Independent variable.
      real(dp) :: h = zero
         !! Step size to be attempted next. Its sign sets the direction of integration.
      real(dp) :: hold = zero
         !! Size of the last successful step.
      integer :: order = 1
         !! Order to be attempted next.
      integer :: order_old = 0
         !! Order of the last successful step.
      logical :: start = .true.
         !! Whether the next call to [[adams_integrator:step]] starts a new integration.
      real(dp), allocatable :: yp(:)
         !! Derivative of the solution at `t`, after a successful step.

      ! Everything below is internal to the integrator
      real(dp), allocatable, private :: phi(:, :)
         !! Modified divided differences.
      real(dp), allocatable, private :: p(:)
         !! Predicted solution during a step; previous solution after it.
      real(dp), private :: told = zero
      real(dp), private :: psi(MAX_ORDER) = zero
      real(dp), private :: alpha(MAX_ORDER) = zero
      real(dp), private :: beta(MAX_ORDER) = zero
      real(dp), private :: sig(MAX_ORDER + 1) = zero
      real(dp), private :: v(MAX_ORDER) = zero
      real(dp), private :: w(MAX_ORDER) = zero
      real(dp), private :: g(MAX_ORDER + 1) = zero
      real(dp), private :: gi(MAX_ORDER - 1) = zero
      integer, private :: iv(MAX_ORDER - 2) = 0
      integer, private :: ivc = 0
      integer, private :: kgi = 0
      integer, private :: order_prev = 0
         !! Order for which the coefficients were last computed.
      integer, private :: ns = 0
         !! Number of steps taken with size `h`, including the current one.
      logical, private :: phase1 = .true.
         !! Initial phase, in which the order and step size are increased on every step.
      logical, private :: nornd = .true.
         !! No propagated roundoff control is needed.
   contains
      procedure :: initialize => adams_integrator_initialize
      procedure :: restart => adams_integrator_restart
      procedure :: step => adams_integrator_step
      procedure :: interpolate => adams_integrator_interpolate
      procedure, private :: coefficients => adams_integrator_coefficients
   end type

contains

   pure subroutine adams_integrator_initialize(self, neqn, t0, h0, stat)
   !! Set up a new integration, (re)allocating the arrays.

      class(adams_integrator), intent(inout) :: self
         !! Integrator.
      integer, intent(in) :: neqn
         !! Number of equations.
      real(dp), intent(in) :: t0
         !! Initial value of the independent variable.
      real(dp), intent(in) :: h0
         !! Nominal initial step size, whose sign sets the direction of integration. It is
         !! also an upper bound on the size of the first step.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(3)

      if (allocated(self%yp)) deallocate (self%yp)
      if (allocated(self%phi)) deallocate (self%phi)
      if (allocated(self%p)) deallocate (self%p)

      allocate (self%yp(neqn), source=zero, stat=ierr(1))
      allocate (self%phi(neqn, MAX_ORDER + 4), source=zero, stat=ierr(2))
      allocate (self%p(neqn), source=zero, stat=ierr(3))
      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         return
      end if
      stat = 0

      self%h = h0
      self%hold = zero
      call self%restart(t0)

   end subroutine adams_integrator_initialize

   pure subroutine adams_integrator_restart(self, t)
   !! Start a new integration at `t`, discarding the solution history. The current step size
   !! is kept as the nominal initial step size.

      class(adams_integrator), intent(inout) :: self
         !! Integrator.
      real(dp), intent(in) :: t
         !! Initial value of the independent variable.

      self%t = t
      self%start = .true.

   end subroutine adams_integrator_restart

   subroutine adams_integrator_step(self, system, y, wt, tol, crash, status)
   !! Take one step, normally from `t` to `t + h`, with a predict-evaluate-correct-evaluate
   !! Adams formula. The order and step size are adjusted so that the local error per unit
   !! step is controlled: the 2-norm of the vector with components `error(i)/wt(i)` is less
   !! than `tol` for a successful step.
   !!
   !! If the requested accuracy is too high for the machine precision, no step is taken,
   !! `crash` is true, and `tol` and `h` are changed to acceptable values; the integration
   !! can be continued by simply calling again.

      class(adams_integrator), intent(inout) :: self
         !! Integrator.
      class(ode_system), intent(inout) :: system
         !! System being integrated.
      real(dp), intent(inout), contiguous :: y(:)
         !! Solution at `t`. Updated on a successful step.
      real(dp), intent(in), contiguous :: wt(:)
         !! Nonzero weights of the error criterion.
      real(dp), intent(inout) :: tol
         !! Local error tolerance.
      logical, intent(out) :: crash
         !! Whether no step was taken because `tol` or `h` were too small.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, or the status returned by `system%derivative`.
         !! `HOMPACK_NONFINITE` and `HOMPACK_LINEAR_FAILED` are only returned if they cannot
         !! be avoided by reducing `h`.

      ! Error coefficients of the formulas of order 1 to 13
      real(dp), parameter :: gstr(MAX_ORDER + 1) = [ &
         0.500_dp, 0.0833_dp, 0.0417_dp, 0.0264_dp, 0.0188_dp, 0.0143_dp, 0.0114_dp, &
         0.00936_dp, 0.00789_dp, 0.00679_dp, 0.00592_dp, 0.00524_dp, 0.00468_dp]
      real(dp), parameter :: twou = 2*eps64, fouru = 4*eps64

      real(dp) :: absh, err, erk, erkm1, erkm2, erkp1, half_tol, round, total
      real(dp) :: wrk(size(y)), ynew(size(y))
      integer :: i, ifail, j, k, km1, km2, knew, kp1, kp2
      logical :: undefined

      status = HOMPACK_NONE
      crash = .true.

      associate (t => self%t, h => self%h, phi => self%phi, p => self%p, yp => self%yp, &
                 psi => self%psi, alpha => self%alpha, beta => self%beta, sig => self%sig, &
                 g => self%g)

         ! If step size is too small, determine an acceptable one
         if (abs(h) < fouru*abs(t)) then
            h = sign(fouru*abs(t), h)
            return
         end if
         half_tol = 0.5_dp*tol

         ! If error tolerance is too small, increase it to an acceptable value
         round = twou*sqrt(sum((y/wt)**2))
         if (half_tol < round) then
            tol = 2*round*(one + fouru)
            return
         end if
         crash = .false.
         g(1) = one
         g(2) = 0.5_dp
         sig(1) = one

         ! Initialize, and compute an appropriate step size for the first step
         if (self%start) then
            call system%derivative(t, y, yp, status)
            if (status /= HOMPACK_NONE) return

            phi(:, 1) = yp
            phi(:, 2) = zero
            total = sqrt(sum((yp/wt)**2))
            absh = abs(h)
            if (tol < 16*total*h*h) absh = sqrt(tol/total)/4
            h = sign(max(absh, fouru*abs(t)), h)

            self%hold = zero
            self%order = 1
            self%order_old = 0
            self%order_prev = 0
            self%start = .false.
            self%phase1 = .true.
            self%nornd = .true.
            if (half_tol <= 100*round) then
               self%nornd = .false.
               phi(:, 15) = zero
            end if
         end if

         ! Attempt steps of decreasing size until one succeeds
         ifail = 0
         do
            k = self%order
            kp1 = k + 1
            kp2 = k + 2
            km1 = k - 1
            km2 = k - 2

            call self%coefficients()

            ! Change 'phi' to 'phi star'
            do i = self%ns + 1, k
               phi(:, i) = beta(i)*phi(:, i)
            end do

            ! Predict solution and differences
            phi(:, kp2) = phi(:, kp1)
            phi(:, kp1) = zero
            p = zero
            do j = 1, k
               i = kp1 - j
               p = p + g(i)*phi(:, i)
               phi(:, i) = phi(:, i) + phi(:, i + 1)
            end do
            if (self%nornd) then
               p = y + h*p
            else
               wrk = h*p - phi(:, 15)
               p = y + wrk
               phi(:, 16) = (p - y) - wrk
            end if
            self%told = t
            t = t + h
            absh = abs(h)

            call system%derivative(t, p, yp, status)
            undefined = is_avoidable(status)
            if (status /= HOMPACK_NONE .and. .not. undefined) then
               t = self%told
               return
            end if

            if (.not. undefined) then

               ! Estimate errors at orders k, k-1 and k-2, as if the step size were constant
               erkm2 = zero
               erkm1 = zero
               wrk = one/wt
               if (km2 > 0) erkm2 = sum(((phi(:, km1) + (yp - phi(:, 1)))*wrk)**2)
               if (km2 >= 0) erkm1 = sum(((phi(:, k) + (yp - phi(:, 1)))*wrk)**2)
               erk = sum(((yp - phi(:, 1))*wrk)**2)
               if (km2 > 0) erkm2 = absh*sig(km1)*gstr(km2)*sqrt(erkm2)
               if (km2 >= 0) erkm1 = absh*sig(k)*gstr(km1)*sqrt(erkm1)
               total = absh*sqrt(erk)
               err = total*(g(k) - g(kp1))
               erk = total*sig(kp1)*gstr(k)
               knew = k

               ! Test if order should be lowered
               if (km2 > 0) then
                  if (max(erkm1, erkm2) <= erk) knew = km1
               else if (km2 == 0) then
                  if (erkm1 <= erk/2) knew = km1
               end if

               ! Correct and evaluate, if the step is successful. The solution is only
               ! updated if the derivative can be evaluated at the corrected point.
               if (err <= tol) then
                  wrk = h*g(kp1)*(yp - phi(:, 1))
                  if (self%nornd) then
                     ynew = p + wrk
                  else
                     wrk = wrk - phi(:, 16)
                     ynew = p + wrk
                  end if
                  call system%derivative(t, ynew, yp, status)
                  undefined = is_avoidable(status)
                  if (status /= HOMPACK_NONE .and. .not. undefined) then
                     t = self%told
                     return
                  end if
                  if (.not. undefined) exit
               end if

            end if

            ! The step is unsuccessful. Restore 't', 'phi' and 'psi'.
            self%phase1 = .false.
            t = self%told
            do i = 1, k
               phi(:, i) = (one/beta(i))*(phi(:, i) - phi(:, i + 1))
            end do
            do i = 2, k
               psi(i - 1) = psi(i) - h
            end do

            if (undefined) then
               ! Without an error estimate: halve the step, and give up if it cannot be
               if (abs(h)/2 <= fouru*(one + abs(t))) return
               status = HOMPACK_NONE
               knew = k
               erk = zero
            end if

            ! On the third failure, set the order to one. Thereafter, use the optimal step
            ! size.
            ifail = ifail + 1
            total = 0.5_dp
            if (ifail > 3) then
               if (half_tol < erk/4) total = sqrt(half_tol/erk)
            end if
            if (ifail >= 3) knew = 1
            h = total*h
            self%order = knew
            self%ns = 0
            if (abs(h) < fouru*abs(t)) then
               crash = .true.
               h = sign(fouru*abs(t), h)
               tol = tol + tol
               return
            end if
         end do

         ! The step is successful: accept the corrected solution, and keep the previous one
         ! for interpolation
         if (.not. self%nornd) phi(:, 15) = (ynew - p) - wrk
         p = y
         y = ynew
         self%order_old = k
         self%hold = h

         ! Update differences for next step
         phi(:, kp1) = yp - phi(:, 1)
         phi(:, kp2) = phi(:, kp1) - phi(:, kp2)
         do i = 1, k
            phi(:, i) = phi(:, i) + phi(:, kp1)
         end do

         ! Estimate error at order k+1 unless: in first phase when always raise order,
         ! already decided to lower order, or step size not constant so estimate unreliable.
         ! Then determine the order for the next step.
         erkp1 = zero
         if (knew == km1 .or. k == MAX_ORDER) self%phase1 = .false.
         if (self%phase1) then
            self%order = kp1
            erk = erkp1
         else if (knew == km1) then
            self%order = km1
            erk = erkm1
         else if (kp1 <= self%ns) then
            erkp1 = absh*gstr(kp1)*sqrt(sum((phi(:, kp2)/wt)**2))
            if (k == 1) then
               if (erkp1 < erk/2) then
                  self%order = kp1
                  erk = erkp1
               end if
            else if (erkm1 <= min(erk, erkp1)) then
               self%order = km1
               erk = erkm1
            else if (erkp1 < erk .and. k /= MAX_ORDER) then
               ! Here erkp1 < erk < max(erkm1, erkm2), else the order would already have
               ! been lowered
               self%order = kp1
               erk = erkp1
            end if
         end if

         ! With the new order, determine the step size for the next step
         if (self%phase1 .or. half_tol >= erk*2.0_dp**(self%order + 1)) then
            h = h + h
         else if (half_tol < erk) then
            total = (half_tol/erk)**(one/real(self%order + 1, dp))
            total = absh*max(0.5_dp, min(0.9_dp, total))
            h = sign(max(total, fouru*abs(t)), h)
         end if

      end associate

   end subroutine adams_integrator_step

   subroutine adams_integrator_coefficients(self)
   !! Compute the coefficients of the formulas for the step about to be attempted. Those
   !! that do not change when the step size is unchanged are not recomputed.

      class(adams_integrator), intent(inout) :: self
         !! Integrator.

      real(dp) :: psi_next, psi_old, temp
      integer :: i, iq, j, jv, k, limit1, limit2, ns, nsp1, nsp2

      k = self%order

      associate (h => self%h, psi => self%psi, alpha => self%alpha, beta => self%beta, &
                 sig => self%sig, v => self%v, w => self%w, g => self%g, gi => self%gi, &
                 iv => self%iv)

         ! 'ns' is the number of steps taken with size 'h', including the current one. When
         ! k < ns, no coefficients change.
         if (h /= self%hold) self%ns = 0
         if (self%ns <= self%order_old) self%ns = self%ns + 1
         ns = self%ns
         nsp1 = ns + 1
         if (k < ns) return

         ! Components of alpha, beta, psi and sig which are changed
         beta(ns) = one
         alpha(ns) = one/real(ns, dp)
         psi_next = h*real(ns, dp)
         sig(nsp1) = one
         do i = nsp1, k
            psi_old = psi(i - 1)
            psi(i - 1) = psi_next
            beta(i) = beta(i - 1)*psi(i - 1)/psi_old
            psi_next = psi_old + h
            alpha(i) = h/psi_next
            sig(i + 1) = real(i, dp)*alpha(i)*sig(i)
         end do
         psi(k) = psi_next

         ! Coefficients g
         if (ns <= 1) then
            do iq = 1, k
               v(iq) = one/real(iq*(iq + 1), dp)
               w(iq) = v(iq)
            end do
            self%ivc = 0
            self%kgi = 0
            if (k /= 1) then
               self%kgi = 1
               gi(1) = w(2)
            end if
         else
            ! If order was raised, update diagonal part of v
            if (k > self%order_prev) then
               if (self%ivc == 0) then
                  jv = 1
                  v(k) = one/real(k*(k + 1), dp)
                  w(k) = v(k)
                  if (k == 2) then
                     self%kgi = 1
                     gi(1) = w(2)
                  end if
               else
                  jv = k + 1 - iv(self%ivc)
                  self%ivc = self%ivc - 1
               end if
               if (ns - 2 >= jv) then
                  do j = jv, ns - 2
                     i = k - j
                     v(i) = v(i) - alpha(j + 1)*v(i + 1)
                     w(i) = v(i)
                  end do
                  if (i == 2) then
                     self%kgi = ns - 1
                     gi(self%kgi) = w(2)
                  end if
               end if
            end if

            ! Update v and set w
            limit1 = k + 1 - ns
            temp = alpha(ns)
            do iq = 1, limit1
               v(iq) = v(iq) - temp*v(iq + 1)
               w(iq) = v(iq)
            end do
            g(nsp1) = w(1)
            if (limit1 /= 1) then
               self%kgi = ns
               gi(self%kgi) = w(2)
            end if
            w(limit1 + 1) = v(limit1 + 1)
            if (k < self%order_old) then
               self%ivc = self%ivc + 1
               iv(self%ivc) = limit1 + 2
            end if
         end if

         ! Compute g in the work vector w
         nsp2 = ns + 2
         self%order_prev = k
         do i = nsp2, k + 1
            limit2 = k + 2 - i
            temp = alpha(i - 1)
            do iq = 1, limit2
               w(iq) = w(iq) - temp*w(iq + 1)
            end do
            g(i) = w(1)
         end do

      end associate

   end subroutine adams_integrator_coefficients

   pure subroutine adams_integrator_interpolate(self, tout, y, yout, ypout)
   !! Approximate the solution and its derivative at `tout`, by evaluating the polynomial
   !! of the last successful step. It does not change the state of the integration.

      class(adams_integrator), intent(in) :: self
         !! Integrator, after a successful step.
      real(dp), intent(in) :: tout
         !! Point at which the solution is wanted, normally within the last step.
      real(dp), intent(in), contiguous :: y(:)
         !! Solution at `t`, as returned by the last step.
      real(dp), intent(out), contiguous :: yout(:)
         !! Solution at `tout`.
      real(dp), intent(out), contiguous :: ypout(:)
         !! Derivative of the solution at `tout`.

      real(dp) :: c(MAX_ORDER + 1), gtemp(MAX_ORDER + 1), wtemp(MAX_ORDER + 1)
      real(dp) :: alp, gamma, gdi, gdif, h, hi, hmu, rmu, sigma, temp1, temp2, temp3, xi, &
                  xim1, xiq
      integer :: i, iq, iw, j, jq, kold, kp1, kp2, l, m

      kold = self%order_old
      kp1 = kold + 1
      kp2 = kold + 2

      associate (g => self%g, alpha => self%alpha, phi => self%phi, p => self%p)

         hi = tout - self%told
         h = self%t - self%told
         xi = hi/h
         xim1 = xi - one

         ! Initialize 'wtemp' for computing 'gtemp'
         wtemp = zero
         xiq = xi
         temp1 = one ! set by the loop; this only silences a spurious compiler warning
         do iq = 1, kp1
            xiq = xi*xiq
            temp1 = real(iq*(iq + 1), dp)
            wtemp(iq) = xiq/temp1
         end do

         ! Compute the double integral term 'gdi'
         if (kold <= self%kgi) then
            gdi = self%gi(kold)
         else
            if (self%ivc > 0) then
               iw = self%iv(self%ivc)
               gdi = self%w(iw)
               m = kold - iw + 3
            else
               gdi = one/temp1
               m = 2
            end if
            do i = m, kold
               gdi = self%w(kp2 - i) - alpha(i)*gdi
            end do
         end if

         ! Compute 'gtemp' and 'c'
         gtemp(1) = xi
         gtemp(2) = xi*xi/2
         c(1) = one
         c(2) = xi
         do i = 2, kold
            alp = alpha(i)
            gamma = one + xim1*alp
            l = kp2 - i
            do jq = 1, l
               wtemp(jq) = gamma*wtemp(jq) - alp*wtemp(jq + 1)
            end do
            gtemp(i + 1) = wtemp(1)
            c(i + 1) = gamma*c(i)
         end do

         ! Define interpolation parameters
         sigma = (wtemp(2) - xim1*wtemp(1))/gdi
         rmu = xim1*c(kp1)/gdi
         hmu = rmu/h

         ! Interpolate for the solution and for its derivative
         yout = zero
         ypout = zero
         do j = 1, kold
            i = kp2 - j
            gdif = g(i) - g(i - 1)
            temp2 = (gtemp(i) - gtemp(i - 1)) - sigma*gdif
            temp3 = (c(i) - c(i - 1)) + rmu*gdif
            yout = yout + temp2*phi(:, i)
            ypout = ypout + temp3*phi(:, i)
         end do

         yout = ((one - sigma)*p + sigma*y) + h*(yout + (gtemp(1) - sigma*g(1))*phi(:, 1))
         ypout = hmu*(p - y) + (ypout + (c(1) + rmu*g(1))*phi(:, 1))

      end associate

   end subroutine adams_integrator_interpolate

   pure logical function is_avoidable(status)
   !! Whether a smaller step may avoid an error of the derivative.
      integer, intent(in) :: status

      is_avoidable = status == HOMPACK_NONFINITE .or. status == HOMPACK_LINEAR_FAILED

   end function is_avoidable

end module hompack_ode
