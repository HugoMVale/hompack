module hompack_nf
!! The normal-flow solver: a predictor-corrector algorithm whose corrector returns to the
!! zero curve along the flow normal to the Davidenko flow (which consists of the integral
!! curves of \( d \rho/ d s \)). The problem formulations and the parts shared with other
!! predictor-corrector solvers are in [[hompack_predictor_corrector]].

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_core, only: xf_callbacks, hompack_status, HOMPACK_STATUS_TABLE, &
                           homotopy_jacobian, factor_jacobian, kernel_tangent, qofs
   use hompack_core, only: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, HOMPACK_PROBLEM_CURVE_TRACK
   use hompack_core, only: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, &
                           HOMPACK_ITER_LIMIT, HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, &
                           HOMPACK_NEWTON_FAILED, HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, &
                           HOMPACK_CALLBACK_ERROR, HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, &
                           HOMPACK_NONFINITE, HOMPACK_INACCURATE
   use hompack_solver, only: hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: step_bounds, pc_config, pc_state, &
                                          check_pc_config, check_step_bounds, &
                                          resolve_pc_config, resolve_step_bounds, track_curve
   implicit none
   private

   public :: nf_state, nf_step_bounds, nf_config, nf_solver

   ! Shared entities, re-exported so that users of this solver need no other module
   public :: xf_callbacks, hompack_status, hompack_result, HOMPACK_STATUS_TABLE
   public :: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
             HOMPACK_PROBLEM_CURVE_TRACK
   public :: HOMPACK_NONE, HOMPACK_SUCCESS, HOMPACK_TOL_INCREASED, HOMPACK_ITER_LIMIT, &
             HOMPACK_RANK_LOSS, HOMPACK_LOST_CURVE, HOMPACK_NEWTON_FAILED, &
             HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, HOMPACK_CALLBACK_ERROR, &
             HOMPACK_INTERNAL_ERROR, HOMPACK_STOPPED, HOMPACK_NONFINITE, HOMPACK_INACCURATE

   type :: nf_workspace
   !! Linear-algebra workspace for [[nf_solver]].
      real(dp), allocatable :: alpha(:)
         !! Array used during interpolation and Newton-step calculations.
      real(dp), allocatable :: qr(:, :)
         !! Matrix for QR factorizations used in Newton-step calculations.
      real(dp), allocatable :: tz(:)
         !! Array used in QR-factorization and Newton-step computations.
      real(dp), allocatable :: w(:)
         !! Array used during interpolation and Newton-step calculations.
      real(dp), allocatable :: wp(:)
         !! Array used during interpolation and Newton-step calculations.
      real(dp), allocatable :: z0(:)
         !! Array used for estimating the optimal next step size.
      real(dp), allocatable :: z1(:)
         !! Array used for estimating the optimal next step size.
      integer, allocatable :: pivot(:)
         !! Pivot indices used by the QR factorization.
   contains
      procedure :: alloc => nf_workspace_alloc
   end type

   type, extends(step_bounds) :: nf_step_bounds
   !! Step-size control parameters for [[nf_solver]].
      real(dp) :: lideal = zero
         !! Ideal contraction factor of the Newton iteration.
      real(dp) :: rideal = zero
         !! Ideal residual reduction factor.
      real(dp) :: dideal = zero
         !! Ideal distance factor.
      real(dp) :: p = zero
         !! Assumed operating order of the step-size estimate.
   end type

   type, extends(pc_config) :: nf_config
   !! Container to hold the configuration for a call to [[nf_solver]].
      real(dp) :: cursw = 10.0_dp
         !! Curvature switch. If the curvature of any component of `y` exceeds this value, the
         !! tolerances for the normal-flow iteration are switched from `arcre` and `arcae` to
         !! the finer tolerances `ansre` and `ansae`, respectively.
      type(nf_step_bounds) :: sspar = nf_step_bounds()
         !! Step-size control parameters. Nonpositive components are replaced by defaults.
   end type

   type, extends(pc_state) :: nf_state
   !! State variables for [[nf_solver]].
      real(dp) :: cursw = zero
         !! Curvature switch in effect, see [[nf_config]].
      type(nf_step_bounds) :: sspar
         !! Step-size control parameters in effect.
      type(nf_workspace) :: workspace
         !! Linear-algebra workspace.
   contains
      procedure :: alloc => nf_state_alloc
      procedure :: take_step => nf_state_take_step
      procedure :: correct => nf_state_correct
   end type

   type, extends(hompack_solver_base) :: nf_solver
   !! Container to hold the state variables and user-supplied callbacks of the solver.
      type(nf_state) :: state
      type(nf_config) :: config
   contains
      procedure :: initialize => nf_solver_initialize
      procedure :: solve => nf_solver_solve
      procedure :: restart => nf_solver_restart
   end type

contains

   type(hompack_status) function nf_solver_initialize( &
      self, problem_type, callbacks, n, dima, config) result(status)
   !! This function initializes a [[nf_solver]] object for a specified problem type,
   !! user-supplied callbacks, and configuration parameters.
   !! It validates the inputs, allocates necessary state variables (deallocation included),
   !! and binds the callbacks to the solver object.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      integer, intent(in) :: problem_type
         !! Problem type. Must be one of the following:
         !! * `HOMPACK_PROBLEM_FIX_POINT` : solve \( F(x) = x \).
         !! * `HOMPACK_PROBLEM_ZERO_FIND` : solve \( F(x) = 0 \).
         !! * `HOMPACK_PROBLEM_CURVE_TRACK` : track a zero curve of \( \rho(a,\lambda,x) = 0 \).
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines. Required callbacks
         !! depend on `problem_type` as follows:
         !! * For `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`, callback `f`
         !!   must be provided. Callback `fjac` is optional.
         !! * For `HOMPACK_PROBLEM_CURVE_TRACK`, callback `rho` must be provided. Callback
         !!   `rhojac` is optional.
         !!
         !! If the Jacobian callback is not provided, the Jacobian is approximated by forward
         !! finite differences, which costs `n` (or `n+1`) additional evaluations of `f` (or
         !! `rho`) per Jacobian and limits its relative accuracy to about `sqrt(epsilon)`.
         !! In this case, rank loss of the Jacobian may not be detected, and may instead be
         !! reported as a lost curve or a Newton failure.
      integer, intent(in) :: n
         !! Problem dimension, i.e., the dimension of the independent variable \(x\).
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector \(a\). Required if `problem_type` is
         !! `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(nf_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.

      integer :: dima_, ierr
      type(nf_config) :: config_

      status%source = "nf_solver.initialize"
      self%initialized = .false.

      call self%check_problem(problem_type, callbacks, n, dima, dima_, status)
      if (status%code /= HOMPACK_NONE) return

      if (present(config)) config_ = config

      ! Validate configuration parameters
      call check_pc_config(config_, status)
      if (status%code /= HOMPACK_NONE) return

      ! Check finiteness first: comparisons with NaN are always false
      if (.not. all(ieee_is_finite( &
                    [config_%cursw, config_%sspar%lideal, config_%sspar%rideal, &
                     config_%sspar%dideal, config_%sspar%hmin, config_%sspar%hmax, &
                     config_%sspar%bmin, config_%sspar%bmax, config_%sspar%p]))) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.cursw` and `sspar` must be finite."
         return
      end if
      if (config_%cursw < zero) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "`config.cursw` must be greater or equal than zero."
         return
      end if

      ! Substitute the defaults of the optional parameters, so that the configuration stored
      ! in the solver is the one in effect, and check the consistency of the result
      call resolve_config(config_, n)
      call check_step_bounds(config_%sspar, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. The scalar
      ! fields are reset at the start of each solve.
      self%state%last_code = HOMPACK_NONE
      call self%state%alloc(n, dima_, stat=ierr)
      if (ierr /= 0) then
         status%code = HOMPACK_MEMORY_ERROR
         return
      end if

      ! Update object fields now that initialization is successful
      self%problem_type = problem_type
      self%n = n
      self%dima = dima_
      self%callbacks = callbacks ! copy is intentional
      self%config = config_
      self%initialized = .true.

      ! Finalize
      status%code = HOMPACK_SUCCESS
      status%text = "Initialization successful."

   end function nf_solver_initialize

   function nf_solver_solve(self, x0, a) result(result)
   !! Solve an initialized problem from the supplied initial point. It can be called only once
   !! after [[nf_solver_initialize]]; use [[nf_solver_restart]] to continue.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point for the solver. For fixed-point and zero-finding problems, this is
         !! the initial guess \(a\). For curve-tracking problems, this is the initial solution
         !! \(x_0\) at \(\lambda=0\).
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector \(a\) for curve-tracking problems. Required if the solver was
         !! initialized with `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(hompack_result) :: result

      integer :: code

      result%status%source = "nf_solver.solve"
      call self%check_solve(self%state%last_code, x0, a, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Set the start conditions and call the solver
      call self%state%reset_pc(self%problem_type, x0, a)
      self%state%limit = self%config%max_steps
      call run(self, code)

      call self%state%result(code, result)

   end function nf_solver_solve

   function nf_solver_restart(self) result(result)
   !! Continue a solve whose previous status permits restart.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      type(hompack_result) :: result

      integer :: code

      result%status%source = "nf_solver.restart"
      call self%check_restart(self%state%last_code, result%status)
      if (result%status%code /= HOMPACK_NONE) return

      ! Call the solver. After an iteration limit, a full budget of steps is granted; after a
      ! tolerance increase, the remaining steps of the interrupted call are used.
      code = self%state%last_code
      if (code == HOMPACK_ITER_LIMIT) self%state%limit = self%config%max_steps
      call run(self, code)

      call self%state%result(code, result)

   end function nf_solver_restart

   subroutine run(self, code)
   !! Track the zero curve from the current state of the solver.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      integer, intent(out) :: code
         !! Status code, see [[track_curve]].

      self%state%cursw = self%config%cursw
      self%state%sspar = self%config%sspar
      call track_curve(self%state, self%callbacks, self%config, code)

   end subroutine run

   pure subroutine resolve_config(config, n)
   !! Substitute the default values of the optional (nonpositive) parameters of a
   !! configuration.

      type(nf_config), intent(inout) :: config
         !! Configuration.
      integer, intent(in) :: n
         !! Problem dimension, on which the default `hmin` depends.

      call resolve_pc_config(config)

      ! Set optimal step size estimation parameters
      ! 'z[k]' denote the Newton iterates along the flow normal to the Davidenko flow
      ! and 'y' their limit
      call resolve_step_bounds(config%sspar, n, bmax=3.0_dp)

      associate (sspar => config%sspar)
         ! Ideal contraction factor: ||z[2] - z[1]|| / ||z[1] - z[0]||
         if (sspar%lideal <= zero) sspar%lideal = 0.5_dp
         ! Ideal residual factor: ||rho(A, z[1])|| / ||rho(a, z[0])||
         if (sspar%rideal <= zero) sspar%rideal = 0.01_dp
         ! Ideal distance factor: ||z[1] - y|| / ||z[0] - y||
         if (sspar%dideal <= zero) sspar%dideal = 0.5_dp
         ! Assumed operating order 'p'
         if (sspar%p <= zero) sspar%p = 2.0_dp
      end associate

   end subroutine resolve_config

   subroutine nf_state_take_step(self, callbacks, config)
   !! Take one step along the zero curve with [[stepnf]].

      class(nf_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      class(pc_config), intent(in) :: config
         !! Configuration, from which the tolerances of the step are taken.

      ! Set different error tolerance if the trajectory y(s) has any high curvature
      ! components
      self%relerr = config%arcre
      self%abserr = config%arcae
      if (any(abs(self%yp - self%ypold) > self%cursw*self%hold)) then
         self%relerr = config%ansre
         self%abserr = config%ansae
      end if

      call stepnf(self, callbacks, self%sspar)

   end subroutine nf_state_take_step

   subroutine nf_state_correct(self, callbacks, z, dz)
   !! Compute the Newton step at `z`, used to find the point at \(\lambda=1\).

      class(nf_state), intent(inout) :: self
         !! State object.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      real(dp), intent(in), contiguous :: z(:)
         !! Current estimate. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Newton step. `Shape: (n+1)`.

      associate (ws => self%workspace)

         call tangnf(callbacks, self%problem_type, self%n, z, ws%wp, self%ypold, self%a, &
                     self%nfe, self%status, ws%qr, ws%alpha, dz, ws%pivot)

         ! The tangent at 'z' orients the next one
         if (self%status == HOMPACK_NONE) self%ypold = ws%wp

      end associate

   end subroutine nf_state_correct

   subroutine stepnf(state, callbacks, sspar)
   !! This subroutine takes one step along the zero curve of the homotopy map using a
   !! predictor-corrector algorithm. The predictor uses a Hermite cubic interpolant, and
   !! the corrector returns to the zero curve along the flow normal to the Davidenko flow.
   !! [[stepnf]] also estimates a step size `h` for the next step along the zero curve.

      type(nf_state), intent(inout) :: state
         !! State variables of the solver.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      type(nf_step_bounds), intent(in) :: sspar
         !! Step-size control parameters.

      real(dp), parameter :: twou = 2*eps64, fouru = 4*eps64
      real(dp) :: dcalc, hfail, ht, lcalc, rcalc, rholen, temp
      integer :: itnum, j, judy, np1
      logical :: fail, nonfinite

      ! Newton iterations allowed before reducing the step size 'h'
      integer, parameter:: max_newton = 4

      np1 = state%n + 1
      state%status = HOMPACK_NONE
      state%crash = .true.
      nonfinite = .false.

      associate (ws => state%workspace)

         ! The arclength 's' must be nonnegative
         if (state%s < zero) return

         ! If step size is too small, determine an acceptable one
         if (state%h < fouru*(one + state%s)) then
            state%h = fouru*(one + state%s)
            return
         end if

         ! If error tolerances are too small, increase them to acceptable values
         temp = norm2(state%y) + one
         if (0.5_dp*(state%relerr*temp + state%abserr) < twou*temp) then
            if (state%relerr /= zero) then
               state%relerr = fouru*(one + fouru)
               state%abserr = max(state%abserr, zero)
            else
               state%abserr = fouru*temp
            end if
            return
         end if

         ! STARTUP SECTION (FIRST STEP ALONG ZERO CURVE)

         state%crash = .false.
         if (state%start) then
            fail = .false.
            state%start = .false.

            ! Determine suitable initial step size
            state%h = min(state%h, 0.1_dp, sqrt(sqrt(state%relerr*temp + state%abserr)))

            ! Use linear predictor along tangent direction to start Newton iteration
            state%ypold(1) = one
            state%ypold(2:np1) = zero
            call tangnf(callbacks, state%problem_type, state%n, state%y, state%yp, &
                        state%ypold, state%a, state%nfe, state%status, &
                        ws%qr, ws%alpha, ws%tz, ws%pivot)
            if (state%status /= HOMPACK_NONE) return

            do

               ws%w = state%y + state%h*state%yp
               ws%z0 = ws%w

               do judy = 1, max_newton

                  ! Calculate the Newton step 'tz' at the current point 'w'. A non-finite
                  ! value is treated as a failure to converge, so that 'h' is reduced.
                  call tangnf(callbacks, state%problem_type, &
                              state%n, ws%w, ws%wp, state%ypold, state%a, &
                              state%nfe, state%status, &
                              ws%qr, ws%alpha, ws%tz, ws%pivot, rholen)
                  nonfinite = (state%status == HOMPACK_NONFINITE)
                  if (nonfinite) state%status = HOMPACK_NONE
                  if (nonfinite) exit
                  if (state%status /= HOMPACK_NONE) return

                  ! Take Newton step and check convergence
                  ws%w = ws%w + ws%tz
                  itnum = judy

                  ! Compute quantities used for optimal step size estimation
                  if (judy == 1) then
                     lcalc = norm2(ws%tz)
                     rcalc = rholen
                     ws%z1 = ws%w
                  else if (judy == 2) then
                     lcalc = norm2(ws%tz)/lcalc
                     rcalc = rholen/rcalc
                  end if

                  ! Go to mop-up section after convergence
                  if (norm2(ws%tz) <= state%relerr*norm2(ws%w) + state%abserr) then
                     go to 600
                  end if

               end do

               ! No convergence in 'max_newton' iterations. Reduce h and try again.
               if (state%h <= fouru*(one + state%s)) then
                  state%status = merge(HOMPACK_NONFINITE, HOMPACK_NEWTON_FAILED, nonfinite)
                  return
               end if
               state%h = state%h/2

            end do

         end if

         ! PREDICTOR SECTION

         fail = .false.

         do

            ! Compute point predicted by Hermite interpolant. Use step size 'h' computed on
            ! last call to 'stepnf'.
            do j = 1, np1
               ws%w(j) = qofs(state%yold(j), state%ypold(j), state%y(j), state%yp(j), &
                              state%hold, state%hold + state%h)
            end do

            ws%z0 = ws%w

            ! CORRECTOR SECTION
            do judy = 1, max_newton

               ! Calculate the Newton step 'tz' at the current point 'w'. A non-finite
               ! value is treated as a failure to converge, so that 'h' is reduced.
               call tangnf(callbacks, state%problem_type, &
                           state%n, ws%w, ws%wp, state%yp, state%a, state%nfe, &
                           state%status, ws%qr, ws%alpha, ws%tz, ws%pivot, rholen)
               nonfinite = (state%status == HOMPACK_NONFINITE)
               if (nonfinite) state%status = HOMPACK_NONE
               if (nonfinite) exit
               if (state%status /= HOMPACK_NONE) return

               ! Take Newton step and check convergence
               ws%w = ws%w + ws%tz
               itnum = judy

               ! Compute quantities used for optimal step size estimation.
               if (judy == 1) then
                  lcalc = norm2(ws%tz)
                  rcalc = rholen
                  ws%z1 = ws%w
               else if (judy == 2) then
                  lcalc = norm2(ws%tz)/lcalc
                  rcalc = rholen/rcalc
               end if

               ! Go to mop-up section after convergence
               if (norm2(ws%tz) <= state%relerr*norm2(ws%w) + state%abserr) then
                  go to 600
               end if

            end do

            ! No convergence in 'max_newton' iterations. Record failure at calculated 'h'
            ! Save this step size, reduce 'h' and try again.

            fail = .true.
            hfail = state%h

            if (state%h <= fouru*(one + state%s)) then
               state%status = merge(HOMPACK_NONFINITE, HOMPACK_NEWTON_FAILED, nonfinite)
               return
            end if

            state%h = state%h/2

         end do

         ! MOP-UP SECTION

         ! 'yold'  and  'y'  always contain the last two points found on the zero curve of
         ! the homotopy map. 'ypold' and 'yp' contain the tangent vectors to the zero curve
         ! at  'yold'  and  'y' , respectively.
600      state%ypold = state%yp
         state%yold = state%y
         state%y = ws%w
         state%yp = ws%wp
         ws%w = state%y - state%yold

         ! Update arc length
         state%hold = norm2(ws%w)
         state%s = state%s + state%hold

         ! OPTIMAL STEP SIZE ESTIMATION SECTION

         ! Calculate the distance factor 'dcalc'
         ws%tz = ws%z0 - state%y
         ws%w = ws%z1 - state%y
         dcalc = norm2(ws%tz)
         if (dcalc /= zero) dcalc = norm2(ws%w)/dcalc

         ! The optimal step size hbar is defined by
         !
         !   ht = hold * [min(lideal/lcalc, rideal/rcalc, dideal/dcalc)]**(1/p)
         !
         !   hbar = min [ max(ht, bmin*hold, hmin), bmax*hold, hmax ]

         ! If convergence had occurred after 1 iteration, set the contraction factor 'lcalc'
         ! to zero.
         if (itnum == 1) lcalc = zero

         ! Formula for optimal step size
         if (lcalc + rcalc + dcalc == zero) then
            ht = sspar%bmax*state%hold
         else
            ht = (one/max(lcalc/sspar%lideal, rcalc/sspar%rideal, &
                          dcalc/sspar%dideal))**(one/sspar%p)*state%hold
         end if

         ! 'ht' contains the estimated optimal step size. Put it within reasonable bounds
         state%h = min( &
                   max(ht, sspar%bmin*state%hold, sspar%hmin), &
                   sspar%bmax*state%hold, &
                   sspar%hmax &
                   )

         if (itnum == 1) then
            ! If convergence had occurred after 1 iteration, don't decrease 'h'.
            state%h = max(state%h, state%hold)
         else if (itnum == max_newton) then
            ! If convergence required the maximum 'max_newton' iterations, don't increase 'h'.
            state%h = min(state%h, state%hold)
         end if

         ! If convergence did not occur in 'max_newton' iterations for a particular
         ! 'h = hfail', don't choose the new step size larger than 'hfail'.
         if (fail) state%h = min(state%h, hfail)

      end associate

   end subroutine stepnf

   subroutine tangnf( &
      callbacks, problem_type, n, y, yp, ypold, a, nfe, status, qr, alpha, tz, pivot, rholen)
   !! This subroutine builds the Jacobian matrix of the homotopy map, computes a QR
   !! decomposition of that matrix, and then calculates the (unit) tangent vector and the
   !! Newton step.

      use lapack_interfaces, only: dormqr

      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      integer, intent(in) :: problem_type
         !! Problem type: `HOMPACK_PROBLEM_FIX_POINT`, `HOMPACK_PROBLEM_ZERO_FIND` or
         !! `HOMPACK_PROBLEM_CURVE_TRACK`.
      integer, intent(in) :: n
         !! Problem dimension.
      real(dp), intent(in), contiguous :: y(:)
         !! Current point on the homotopy zero curve. `Shape: (n+1)`.
         !! Contains `(lambda, x)`.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector to the zero curve at `y`. `Shape: (n+1)`.
         !! Represents `dy/ds`, where `s` is arc length along the zero curve.
      real(dp), intent(in), contiguous :: ypold(:)
         !! Unit tangent vector at the previous point on the zero curve. `Shape: (n+1)`.
         !! Used to determine a consistent orientation for the newly computed tangent
         !! vector.
      real(dp), intent(in), contiguous :: a(:)
         !! Parameter vector used in the homotopy map.
      integer, intent(inout) :: nfe
         !! Number of homotopy/Jacobian evaluations performed. Incremented by one on every
         !! call, including those that fail.
      integer, intent(out) :: status
         !! Status:
         !!
         !! * `HOMPACK_NONE` : normal return.
         !! * `HOMPACK_CALLBACK_ERROR` : a user callback returned a nonzero error flag.
         !! * `HOMPACK_NONFINITE` : the homotopy map or its Jacobian is not finite at `y`.
         !! * `HOMPACK_INTERNAL_ERROR` : a BLAS or LAPACK routine rejected an argument.
         !! * `HOMPACK_RANK_LOSS` : Jacobian matrix lost full rank (`rank < n`); iteration
         !!   not completed.
      real(dp), intent(inout), contiguous :: qr(:, :)
         !! Workspace containing the Jacobian matrix and its QR factorization.
         !! `Shape: (n, n+2)`.
      real(dp), intent(inout), contiguous :: alpha(:)
         !! Workspace array used during QR factorization and related linear algebra
         !! operations. `Shape: (3*n+3)`.
      real(dp), intent(out), contiguous :: tz(:)
         !! Newton correction vector. `Shape: (n+1)`.
         !! Equal to the negative pseudoinverse of the homotopy Jacobian applied to the
         !! homotopy residual.
      integer, intent(inout), contiguous :: pivot(:)
         !! Pivot indices produced by the QR factorization. `Shape: (n+1)`.
      real(dp), intent(out), optional :: rholen
         !! Norm of the homotopy map at `y`, `||rho(a, lambda, x)||`, if present.

      real(dp) :: sigma
      integer :: i, j, np1, np2, info

      np1 = n + 1
      np2 = n + 2
      nfe = nfe + 1

      ! QR = [ d rho/d lambda , d rho/dx , rho ]
      call homotopy_jacobian(callbacks, problem_type, n, a, y(1), y(2:np1), qr(:, 1:np1), &
                             status, rho=qr(:, np2))
      if (status /= HOMPACK_NONE) return

      ! Compute the norm of the homotopy map if it was requested
      if (present(rholen)) rholen = norm2(qr(:, np2))

      ! Reduce the Jacobian matrix to upper triangular form
      call factor_jacobian(n, qr(:, 1:np1), pivot, yp, alpha, status)
      if (status /= HOMPACK_NONE) return

      call dormqr('L', 'T', n, 1, n, qr, n, yp, qr(:, np2), n, alpha, 3*n + 3, info)
      if (info /= 0) then
         status = HOMPACK_INTERNAL_ERROR
         return
      end if

      ! Compute kernel of Jacobian, which specifies yp=dy/ds.
      call kernel_tangent(n, qr(:, 1:np1), pivot, ypold, tz, yp)

      ! 'yp' is the unit tangent vector in the correct direction
      !
      ! Compute the minimum norm solution of [d rho(y(s))] v = -rho(y(s)).
      ! 'v' is given by 'p - (p,q)q', where 'p' is any solution of [d rho] v = -rho
      ! and 'q' is a unit vector in the kernel of [d rho].
      alpha(np1) = one
      do i = n, 1, -1
         j = i + 1
         alpha(i) = -(dot_product(qr(i, j:np1), alpha(j:np1)) + qr(i, np2))/qr(i, i)
      end do
      tz(pivot) = alpha(1:np1)

      ! 'tz' now contains a particular solution 'p', and 'yp' contains a vector 'q'
      ! in the kernel (the tangent)
      sigma = dot_product(tz, yp)

      ! 'tz' is the Newton step from the current point y(s) = (lambda(s), x(s)).
      tz = tz - sigma*yp

   end subroutine tangnf

   pure subroutine nf_workspace_alloc(self, n, stat)
   !! Initializes [[nf_workspace]], i.e., (re)allocates all allocatable arrays and sets them
   !! to zero.

      class(nf_workspace), intent(inout) :: self
         !! Workspace object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(8)

      ! Deallocate any previously allocated arrays
      if (allocated(self%alpha)) deallocate (self%alpha)
      if (allocated(self%qr)) deallocate (self%qr)
      if (allocated(self%tz)) deallocate (self%tz)
      if (allocated(self%w)) deallocate (self%w)
      if (allocated(self%wp)) deallocate (self%wp)
      if (allocated(self%z0)) deallocate (self%z0)
      if (allocated(self%z1)) deallocate (self%z1)
      if (allocated(self%pivot)) deallocate (self%pivot)

      ! Allocate/initialize workspace arrays
      allocate (self%alpha(3*n + 3), source=zero, stat=ierr(1))
      allocate (self%qr(n, n + 2), source=zero, stat=ierr(2))
      allocate (self%tz(n + 1), source=zero, stat=ierr(3))
      allocate (self%w(n + 1), source=zero, stat=ierr(4))
      allocate (self%wp(n + 1), source=zero, stat=ierr(5))
      allocate (self%z0(n + 1), source=zero, stat=ierr(6))
      allocate (self%z1(n + 1), source=zero, stat=ierr(7))
      allocate (self%pivot(n + 1), source=0, stat=ierr(8))

      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         return
      else
         stat = 0
      end if

   end subroutine nf_workspace_alloc

   pure subroutine nf_state_alloc(self, n, dima, stat)
   !! Initializes [[nf_state]], i.e., (re)allocates all allocatable arrays and sets them to
   !! zero.

      class(nf_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      integer :: ierr(2)

      call self%alloc_curve(n, dima, stat=ierr(1))
      call self%workspace%alloc(n, stat=ierr(2))

      if (any(ierr /= 0)) then
         stat = ierr(findloc(ierr /= 0, .true., dim=1))
         self%n = 0
         return
      end if
      stat = 0

   end subroutine nf_state_alloc

end module hompack_nf
