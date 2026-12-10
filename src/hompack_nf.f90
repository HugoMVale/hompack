module hompack_nf
!! Specific routines for the [[fixpnf]] solver.

   use ieee_arithmetic, only: ieee_is_finite
   use iso_c_binding, only: c_ptr, c_null_ptr
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_core, only: hompack_xf_callbacks, fdjac_f, fdjac_rho
   use hompack_core, only: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, &
                           HOMPACK_PROBLEM_ZERO_FIND, HOMPACK_PROBLEM_CURVE_TRACK
   implicit none
   private

   public :: nf_status, nf_state, sspar_t, nf_config, nf_result, nf_solver, nf_status_row
   public :: hompack_xf_callbacks
   public :: HOMPACK_PROBLEM_NONE, HOMPACK_PROBLEM_FIX_POINT, HOMPACK_PROBLEM_ZERO_FIND, &
             HOMPACK_PROBLEM_CURVE_TRACK

   integer, parameter, public :: HOMPACK_NF_NONE = 0
   integer, parameter, public :: HOMPACK_NF_SUCCESS = 1
   integer, parameter, public :: HOMPACK_NF_TOL_INCREASED = 2
   integer, parameter, public :: HOMPACK_NF_ITER_LIMIT = 3
   integer, parameter, public :: HOMPACK_NF_RANK_LOSS = 4
   integer, parameter, public :: HOMPACK_NF_LOST_CURVE = 5
   integer, parameter, public :: HOMPACK_NF_NEWTON_FAILED = 6
   integer, parameter, public :: HOMPACK_NF_INPUT_ERROR = 7
   integer, parameter, public :: HOMPACK_NF_MEMORY_ERROR = 8
   integer, parameter, public :: HOMPACK_NF_CALLBACK_ERROR = 9
   integer, parameter, public :: HOMPACK_NF_INTERNAL_ERROR = 10
   integer, parameter, public :: HOMPACK_NF_STOPPED = 11
   integer, parameter, public :: HOMPACK_NF_NONFINITE = 12
   integer, parameter         :: HOMPACK_NF_STATUS_UNKNOWN = -1
      !! Code of the row of [[NF_STATUS_TABLE]] that describes all unrecognized codes.

   integer, parameter, public :: NF_STATUS_TEXT_LEN = 160
   integer, parameter, public :: NF_MESSAGE_LEN = 512

   type, public :: nf_status_info
   !! Log level and generic description of a status code.
      integer :: code
         !! Status code.
      character(len=7) :: level
         !! Log level: `INFO`, `WARNING` or `ERROR`.
      character(len=NF_STATUS_TEXT_LEN) :: text
         !! Generic description.
   end type

   type(nf_status_info), parameter, public :: NF_STATUS_TABLE(*) = [ &
      nf_status_info(HOMPACK_NF_NONE, "INFO", &
         "No operation has been performed."), &
      nf_status_info(HOMPACK_NF_SUCCESS, "INFO", &
         "Successful completion."), &
      nf_status_info(HOMPACK_NF_TOL_INCREASED, "WARNING", &
         "Requested tolerances cannot be achieved; tolerances have been increased and the &
         &routine may be called again."), &
      nf_status_info(HOMPACK_NF_ITER_LIMIT, "WARNING", &
         "Iteration limit reached; call again to continue."), &
      nf_status_info(HOMPACK_NF_RANK_LOSS, "ERROR", &
         "Jacobian matrix lost full rank."), &
      nf_status_info(HOMPACK_NF_LOST_CURVE, "ERROR", &
         "Tracking algorithm lost the zero curve and is not making progress; the tolerances &
         &`arc?e` and `ans?e` were too lenient. Retry with smaller tolerances."), &
      nf_status_info(HOMPACK_NF_NEWTON_FAILED, "ERROR", &
         "Normal flow Newton iteration failed to converge; tolerances `ans?e` may be too &
         &stringent."), &
      nf_status_info(HOMPACK_NF_INPUT_ERROR, "ERROR", &
         "Invalid input parameters."), &
      nf_status_info(HOMPACK_NF_MEMORY_ERROR, "ERROR", &
         "Memory allocation failed."), &
      nf_status_info(HOMPACK_NF_CALLBACK_ERROR, "ERROR", &
         "A user callback returned a nonzero error flag."), &
      nf_status_info(HOMPACK_NF_INTERNAL_ERROR, "ERROR", &
         "Internal error: a BLAS or LAPACK routine rejected an argument. This is a bug in &
         &HOMPACK."), &
      nf_status_info(HOMPACK_NF_STOPPED, "WARNING", &
         "Stopped by the user: the `monitor` callback returned a nonzero flag."), &
      nf_status_info(HOMPACK_NF_NONFINITE, "ERROR", &
         "A callback returned a non-finite value (NaN or Inf), at the initial point or at &
         &points that could not be avoided by reducing the step size."), &
      nf_status_info(HOMPACK_NF_STATUS_UNKNOWN, "ERROR", &
         "Unknown status.") &
      ]
      !! Description of each status code. Rows are found by their `code` (see
      !! [[nf_status_row]]), so neither their order nor the values of the codes matter.

   type :: nf_status
   !! Status information for [[nf_solver]] operations.
      integer :: code = HOMPACK_NF_NONE
         !! Status code indicating the result of the operation.
      character(len=128) :: source = ""
         !! Source of the status message, typically the name of the routine that generated it.
      character(len=256) :: text = ""
         !! Detailed status message.
   contains
      procedure :: ok => nf_status_ok
      procedure :: message => nf_status_message
   end type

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

   type :: nf_state
   !! State variables for [[nf_solver]].
      real(dp) :: abserr
         !! Absolute error tolerance.
      real(dp) :: relerr
         !! Relative error tolerance.
      real(dp) :: curtol
         !! Curvature-based error tolerance.
      real(dp) :: h
         !! Optimal step size for the next step to be attempted by [[stepnf]].
      real(dp) :: hold
         !! ||yp - ypold|| at the previous step.
      real(dp) :: s
         !! Total arc length of the solution path followed by the algorithm.
      integer :: problem_type
         !! Problem type, set at the start of a solve.
      integer :: status
         !! Status of the last call to [[stepnf]], [[rootnf]] or [[tangnf]]:
         !! `HOMPACK_NF_NONE` if no error occurred, otherwise an error code.
      integer :: last_code = HOMPACK_NF_NONE
         !! Last solver status flag returned by [[fixpnf]].
      integer :: limit = 0
         !! Number of steps still allowed in the main loop of [[fixpnf]].
      integer :: n = 0
         !! Problem dimension.
      integer :: steps
         !! Cumulative number of steps taken along the zero curve, across restarts.
      integer :: nfe
         !! Number of homotopy/Jacobian evaluations performed.
         !! This counter is incremented once for each call to `tangnf`, where the
         !! homotopy map and its Jacobian are assembled and used to compute a tangent
         !! vector and Newton correction.
         !! If the Jacobian is approximated by finite differences, each count also
         !! involves `n` (or `n+1`) extra evaluations of `f` (or `rho`).
      logical :: start
         !! Flag to indicate the first call to [[stepnf]].
      logical :: crash
         !! Flag to indicate that the return state of [[stepnf]] is a crash.
      real(dp), allocatable :: a(:)
         !! Parameter vector \(a\) for curve-tracking problems, or initial point for the
         !! fixed-point and zero-finding problems.
      real(dp), allocatable :: y(:)
         !! Current point on the zero curve.
      real(dp), allocatable :: yold(:)
         !! Previous point found on the zero curve.
      real(dp), allocatable :: yp(:)
         !! Unit tangent vector to the zero curve at `y`.
      real(dp), allocatable :: ypold(:)
         !! Unit tangent vector to the zero curve at `yold`.
      type(nf_workspace) :: workspace
         !! Linear-algebra workspace.
   contains
      procedure :: alloc => nf_state_alloc
      procedure :: reset => nf_state_reset
   end type

   type :: sspar_t
   !! Step-size control parameters for [[nf_solver]].
      real(dp) :: lideal = zero
         !! Ideal contraction factor of the Newton iteration.
      real(dp) :: rideal = zero
         !! Ideal residual reduction factor.
      real(dp) :: dideal = zero
         !! Ideal distance factor.
      real(dp) :: hmin = zero
         !! Minimum step size.
      real(dp) :: hmax = zero
         !! Maximum step size.
      real(dp) :: bmin = zero
         !! Minimum step-size reduction factor.
      real(dp) :: bmax = zero
         !! Maximum step-size expansion factor.
      real(dp) :: p = zero
         !! Assumed operating order of the step-size estimate.
   end type

   type :: nf_config
   !! Container to hold the configuration for a call to [[nf_solver]].
      real(dp) :: arcre = zero
         !! Relative error tolerance for the normal-flow iteration used while tracking the
         !! zero curve. If nonpositive, the default value `arcre=0.5*sqrt(ansre)` is used.
      real(dp) :: arcae = zero
         !! Absolute error tolerance for the normal-flow iteration used while tracking the
         !! zero curve. If nonpositive, the default value `arcae=0.5*sqrt(ansae)` is used.
      real(dp) :: ansre = 1e-10_dp
         !! Relative error tolerance required of the final solution at `lambda=1`.
      real(dp) :: ansae = 1e-10_dp
         !! Absolute error tolerance required of the final solution at `lambda=1`.
      real(dp) :: cursw = 10.0_dp
         !! Curvature switch. If the curvature of any component of `y` exceeds this value, the
         !! tolerances for the normal-flow iteration are switched from `arcre` and `arcae` to
         !! the finer tolerances `ansre` and `ansae`, respectively.
      type(sspar_t) :: sspar = sspar_t()
         !! Step-size control parameters. Nonpositive components are replaced by defaults.
      integer :: max_steps = 1000
         !! Maximum number of steps allowed in the main loop.
   end type

   type :: nf_solver
   !! Container to hold the state variables and user-supplied callbacks for [[fixpnf]].
      integer :: problem_type = HOMPACK_PROBLEM_NONE
      logical :: initialized = .false.
      type(nf_state) :: state
      type(nf_config) :: config
      type(hompack_xf_callbacks) :: callbacks
   contains
      procedure :: initialize => nf_solver_initialize
      procedure :: solve => nf_solver_solve
      procedure :: restart => nf_solver_restart
   end type

   type :: nf_result
   !! Container to hold the results of a call to [[nf_solver]].
      real(dp) :: arc_length = zero
         !! Arc length of the zero curve until the solution was found.
      real(dp) :: lambda = zero
         !! Final value of the homotopy parameter \(\lambda\) at the solution.
      real(dp), allocatable :: x(:)
         !! Final value of the independent variable \(x\) at the solution.
      integer :: nfe = 0
         !! Number of homotopy/Jacobian evaluations.
      integer :: steps = 0
         !! Cumulative number of steps taken along the zero curve, across restarts.
      type(nf_status) :: status
         !! Status.
   end type

contains

   type(nf_status) function nf_solver_initialize( &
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
      type(hompack_xf_callbacks), intent(in) :: callbacks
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
         !! Dimension of the parameter vector \(a\) for curve-tracking problems. Required if
         !! `problem_type` is `HOMPACK_PROBLEM_CURVE_TRACK`.
      type(nf_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.

      integer :: dima_, ierr
      type(nf_config) :: config_

      status%source = "nf_solver.initialize"
      self%initialized = .false.

      ! Validate 'problem_type'
      if (problem_type /= HOMPACK_PROBLEM_FIX_POINT .and. &
          problem_type /= HOMPACK_PROBLEM_ZERO_FIND .and. &
          problem_type /= HOMPACK_PROBLEM_CURVE_TRACK) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`problem_type` must be `HOMPACK_PROBLEM_FIX_POINT`, &
         &`HOMPACK_PROBLEM_ZERO_FIND`, or `HOMPACK_PROBLEM_CURVE_TRACK`."
         return
      end if

      ! Validate 'n'
      if (n <= 0) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`n` must be greater or equal than one."
         return
      end if

      ! Validate callbacks and parameter vector 'a'
      if (problem_type == HOMPACK_PROBLEM_FIX_POINT .or. problem_type == HOMPACK_PROBLEM_ZERO_FIND) then
         if (.not. associated(callbacks%f)) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Callback `f` must be provided for fixed-point and zero-finding problems."
            return
         end if
         dima_ = n
      else if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         if (.not. associated(callbacks%rho)) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Callback `rho` must be provided for curve-tracking problems."
            return
         end if
         if (.not. present(dima)) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Parameter vector dimension `dima` must be provided for curve-tracking problems."
            return
         end if
         if (dima <= 0) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Parameter vector dimension `dima` must be greater than zero."
            return
         end if
         dima_ = dima
      end if

      if (present(config)) config_ = config

      ! Validate configuration parameters
      if (config_%max_steps < 1) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.max_steps` must be greater than zero."
         return
      end if

      ! Check finiteness first: comparisons with NaN are always false
      if (.not. all(ieee_is_finite( &
                    [config_%arcre, config_%arcae, config_%ansre, config_%ansae, &
                     config_%cursw, config_%sspar%lideal, config_%sspar%rideal, &
                     config_%sspar%dideal, config_%sspar%hmin, config_%sspar%hmax, &
                     config_%sspar%bmin, config_%sspar%bmax, config_%sspar%p]))) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.arcre`, `arcae`, `ansre`, `ansae`, `cursw` and `sspar` must be finite."
         return
      end if
      if (config_%ansre <= zero) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.ansre` must be greater than zero."
         return
      end if
      if (config_%ansae < zero) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.ansae` must be greater or equal than zero."
         return
      end if
      if (config_%cursw < zero) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.cursw` must be greater or equal than zero."
         return
      end if

      ! Substitute the defaults of the optional parameters, so that the configuration stored
      ! in the solver is the one in effect, and check the consistency of the result
      call resolve_config(config_, n)
      if (config_%sspar%hmin > config_%sspar%hmax) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.sspar.hmin` must not exceed `config.sspar.hmax`."
         return
      end if
      if (config_%sspar%bmin > one .or. config_%sspar%bmax < one) then
         status%code = HOMPACK_NF_INPUT_ERROR
         status%text = "`config.sspar.bmin` must not exceed one, and `config.sspar.bmax` &
         &must not be less than one."
         return
      end if

      ! Allocate the state in place, to avoid a second, unchecked allocation. The scalar
      ! fields are reset at the start of each solve.
      self%state%last_code = HOMPACK_NF_NONE
      call self%state%alloc(n, dima_, stat=ierr)
      if (ierr /= 0) then
         status%code = HOMPACK_NF_MEMORY_ERROR
         return
      end if

      ! Update object fields now that initialization is successful
      self%problem_type = problem_type
      self%callbacks = callbacks ! copy is intentional
      self%config = config_
      self%initialized = .true.

      ! Finalize
      status%code = HOMPACK_NF_SUCCESS
      status%text = "Initialization successful."

   end function nf_solver_initialize

   type(nf_result) function nf_solver_solve(self, x0, a) result(result)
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

      integer :: code, n

      n = self%state%n

      result%status%source = "nf_solver.solve"

      associate (status => result%status)

         ! Validate that the solver has been initialized
         if (.not. self%initialized) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Solver has not been initialized. Call `initialize` before `solve`."
            return
         end if

         ! Validate that 'solve' has not been called since the last initialization. The
         ! tolerances and step-size parameters in 'config' may have been modified by the
         ! previous run, so they are only meant to be reused by 'restart'.
         if (self%state%last_code /= HOMPACK_NF_NONE) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "`solve` can only be called once after `initialize`. Use `restart`, &
            &or call `initialize` again."
            return
         end if

         ! Validate the initial point 'x0'
         if (size(x0) /= n) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Length of `x0` must be equal to `n` specified during initialization."
            return
         end if
         if (.not. all(ieee_is_finite(x0))) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "All elements of `x0` must be finite."
            return
         end if

         ! Validate the parameter vector 'a' for curve-tracking problems
         if (self%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
            if (.not. present(a)) then
               status%code = HOMPACK_NF_INPUT_ERROR
               status%text = "Parameter vector `a` must be provided for curve-tracking problems."
               return
            end if
            if (size(a) /= size(self%state%a)) then
               status%code = HOMPACK_NF_INPUT_ERROR
               status%text = "Length of parameter vector `a` must match the dimension specified during initialization."
               return
            end if
            if (.not. all(ieee_is_finite(a))) then
               status%code = HOMPACK_NF_INPUT_ERROR
               status%text = "All elements of parameter vector `a` must be finite."
               return
            end if
         else if (present(a)) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Parameter vector `a` must not be provided for fixed-point and &
            &zero-finding problems."
            return
         end if

      end associate

      ! Set the start conditions and call the solver
      if (self%problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then
         call self%state%reset(self%problem_type, x0, a)
      else
         call self%state%reset(self%problem_type, x0, x0)
      end if
      self%state%limit = self%config%max_steps
      call fixpnf(self%state, self%callbacks, self%config, code)

      ! Persist the last solver status flag in the state object
      self%state%last_code = code

      ! Populate the result object
      result%arc_length = self%state%s
      result%lambda = self%state%y(1)
      result%x = self%state%y(2:n + 1)
      result%nfe = self%state%nfe
      result%steps = self%state%steps
      result%status%code = code

   end function nf_solver_solve

   type(nf_result) function nf_solver_restart(self) result(result)
   !! Continue a solve whose previous status permits restart.

      class(nf_solver), intent(inout) :: self
         !! Solver object.

      integer :: code, n

      n = self%state%n

      result%status%source = "nf_solver.restart"

      associate (status => result%status)

         ! Validate that the solver has been initialized
         if (.not. self%initialized) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Solver has not been initialized. Call `initialize`, then `solve`."
            return
         end if

         ! Validate the flag to restart
         code = self%state%last_code
         if (code /= HOMPACK_NF_TOL_INCREASED .and. code /= HOMPACK_NF_ITER_LIMIT) then
            status%code = HOMPACK_NF_INPUT_ERROR
            status%text = "Restart is only allowed if previous `solve` or `restart` ended &
            &with status code `HOMPACK_NF_TOL_INCREASED` or `HOMPACK_NF_ITER_LIMIT`."
            return
         end if

      end associate

      ! Call the solver. After an iteration limit, a full budget of steps is granted; after a
      ! tolerance increase, the remaining steps of the interrupted call are used.
      if (code == HOMPACK_NF_ITER_LIMIT) self%state%limit = self%config%max_steps
      call fixpnf(self%state, self%callbacks, self%config, code)

      ! Persist the last solver status flag in the state object
      self%state%last_code = code

      ! Populate the result object
      result%arc_length = self%state%s
      result%lambda = self%state%y(1)
      result%x = self%state%y(2:n + 1)
      result%nfe = self%state%nfe
      result%steps = self%state%steps
      result%status%code = code

   end function nf_solver_restart

   pure subroutine resolve_config(config, n)
   !! Substitute the default values of the optional (nonpositive) parameters of a
   !! configuration. The arc tolerances default to `0.5*sqrt(ans?e)`.

      type(nf_config), intent(inout) :: config
         !! Configuration.
      integer, intent(in) :: n
         !! Problem dimension, on which the default `hmin` depends.

      ! Default arc tolerances
      if (config%arcre <= zero) config%arcre = sqrt(config%ansre)/2
      if (config%arcae <= zero) config%arcae = sqrt(config%ansae)/2

      ! Set optimal step size estimation parameters
      ! 'z[k]' denote the Newton iterates along the flow normal to the Davidenko flow
      ! and 'y' their limit

      associate (sspar => config%sspar)
         ! Ideal contraction factor: ||z[2] - z[1]|| / ||z[1] - z[0]||
         if (sspar%lideal <= zero) sspar%lideal = 0.5_dp
         ! Ideal residual factor: ||rho(A, z[1])|| / ||rho(a, z[0])||
         if (sspar%rideal <= zero) sspar%rideal = 0.01_dp
         ! Ideal distance factor: ||z[1] - y|| / ||z[0] - y||
         if (sspar%dideal <= zero) sspar%dideal = 0.5_dp
         ! Minimum step size 'hmin'
         if (sspar%hmin <= zero) sspar%hmin = (sqrt(real(n + 1, dp)) + 4.0_dp)*eps64
         ! Maximum step size 'hmax'
         if (sspar%hmax <= zero) sspar%hmax = one
         ! Minimum step size reduction factor 'bmin'
         if (sspar%bmin <= zero) sspar%bmin = 0.1_dp
         ! Maximum step size expansion factor 'bmax'
         if (sspar%bmax <= zero) sspar%bmax = 3.0_dp
         ! Assumed operating order 'p'
         if (sspar%p <= zero) sspar%p = 2.0_dp
      end associate

   end subroutine resolve_config

   subroutine fixpnf(state, callbacks, config, code)
   !! This subroutine finds a fixed point or zero of the N-dimensional vector function
   !! \( F(x) \), or tracks a zero curve of a general homotopy map \( \rho(a,\lambda,x) \).
   !!
   !! For the fixed-point problem, \( F(x) \) is assumed to be a \(C^2\) map of some ball
   !! into itself. The equation \( x = F(x) \) is solved by following the zero curve of
   !! the homotopy map
   !!
   !! $$ \rho_a(\lambda, x) = \lambda (x - F(x)) + (1 - \lambda) (x - a) $$
   !!
   !! starting from \( \lambda=0, x=a \). The curve is parameterized by arc length \(s\),
   !! and is followed by solving the ordinary differential equation \( d \rho/ d s = 0 \)
   !! for \( y(s) = (\lambda(s), x(s)) \) using a Hermite cubic predictor and a corrector
   !! which returns to the zero curve along the flow normal to the Davidenko flow (which
   !! consists of the integral curves of \( d \rho/ d s \)).
   !!
   !! For the zero-finding problem, \( F(x) \) is assumed to be a \(C^2\) map such that
   !! for some \(r > 0\),  \(x F(x) \ge 0\) whenever \( ||x|| = r \). The equation
   !! \( F(x) = 0 \) is solved by following the zero curve of the homotopy map
   !!
   !! $$ \rho_a(\lambda, x) = \lambda F(x) + (1 - \lambda) (x - a) $$
   !!
   !! emanating from \( \lambda = 0 \), \(x = a \). Parameter \(a\)  must be an interior
   !! point of the above mentioned balls.
   !!
   !! For the curve tracking problem, \( \rho(a,\lambda,x) \) is assumed to be a \(C^2\)
   !! map from \( E^m \times [0,1) \times E^n \) into \( E^n \), which for almost all
   !! parameter vectors \( a \) in some nonempty open subset of \( E^m \) satisfies
   !!
   !!  $$\operatorname{rank} \left[ \frac{\partial \rho(a,\lambda,x)}{\partial \lambda}, \frac{\partial \rho(a,\lambda,x)}{\partial x} \right] = N$$
   !!
   !! for all points \( (\lambda,x) \) such that \( \rho(a,\lambda,x)=0 \). It is further
   !! assumed that
   !!
   !! $$\operatorname{rank} \left[ \frac{\partial \rho(a,0,x_0)}{\partial x} \right] = N $$
   !!
   !! With \(a\) fixed, the zero curve of \( \rho(a,\lambda,x) \) emanating from
   !! \( \lambda=0 \), \( x=x_0 \) is tracked until \( \lambda=1 \) by solving the
   !! ordinary differential equation \( d\rho(a,\lambda(s),x(s))/ds = 0 \) for
   !! \( y(s) = (\lambda(s), x(s)) \), where \(s\) is the arc length along the zero curve.
   !! Also the homotopy map \( \rho(a,\lambda,x) \) is assumed to be constructed such that
   !! \( d\lambda(0) / ds > 0 \).
   !!
   !! For the fixed point and zero finding problems, the user must supply a subroutine
   !! `f(x,v)` which evaluates \(F(x)\) at \(x\) and returns the vector \(F(x)\) in `v`,
   !! and, optionally, a subroutine `fjac(x,jac)` which returns in `jac` the full
   !! \( N \times N \) Jacobian matrix of \(F(x)\) evaluated at \(x\). If `fjac` is not
   !! supplied, the Jacobian is approximated by forward finite differences.
   !!
   !! For the curve tracking problem, the user must supply a subroutine `rho(a,lambda,x,v)`
   !! which evaluates the homotopy map \(\rho\) at \( (a,\lambda,x) \) and returns the
   !! corresponding vector in `v`, and, optionally, a subroutine `rhojac(a,lambda,x,jac)` which
   !! returns in `jac` the full \( N \times (N+1) \) Jacobian matrix
   !! \( [\partial \rho/\partial \lambda, \partial \rho/\partial x] \) evaluated
   !! at \( (a,\lambda,x) \). If `rhojac` is not supplied, the Jacobian is approximated by
   !! forward finite differences.

      type(nf_state), intent(inout) :: state
         !! State for [[fixpnf]], set to the start conditions by [[nf_state_reset]]. On a restart
         !! (after `HOMPACK_NF_TOL_INCREASED` or `HOMPACK_NF_ITER_LIMIT`), the state left by
         !! the previous call. `state%limit` is the number of steps allowed in this call.
      type(hompack_xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      type(nf_config), intent(inout) :: config
         !! Configuration parameters for the solver, with defaults already substituted (see
         !! [[resolve_config]]). The tolerances are increased on output if `code` is
         !! `HOMPACK_NF_TOL_INCREASED`.
      integer, intent(out) :: code
         !! Status flag:
         !!
         !! * `HOMPACK_NF_SUCCESS` : normal return.
         !! * `HOMPACK_NF_TOL_INCREASED` : requested tolerances cannot be achieved; tolerances
         !!   have been increased and the routine may be called again.
         !! * `HOMPACK_NF_ITER_LIMIT` : iteration limit reached; call again to continue.
         !! * `HOMPACK_NF_RANK_LOSS` : Jacobian matrix lost full rank.
         !! * `HOMPACK_NF_LOST_CURVE` : tracking algorithm lost the zero curve and is not
         !!   making progress; the tolerances `arc?e` and `ans?e` were too lenient. Retry with
         !!   smaller tolerances.
         !! * `HOMPACK_NF_NEWTON_FAILED` : normal flow Newton iteration failed to converge;
         !!   tolerances `ans?e` may be too stringent.
         !! * `HOMPACK_NF_CALLBACK_ERROR` : a user callback returned a nonzero error flag.
         !! * `HOMPACK_NF_NONFINITE` : a callback returned a non-finite value that could not
         !!   be avoided by reducing the step size.
         !! * `HOMPACK_NF_STOPPED` : the `monitor` callback returned a nonzero flag; the solve
         !!   was stopped at the current point, and cannot be restarted.
         !! * `HOMPACK_NF_INTERNAL_ERROR` : a BLAS or LAPACK routine rejected an argument;
         !!   this indicates a bug in the library.

      integer :: iter, n, np1, ierr

      n = state%n
      np1 = n + 1

      ! Main loop
      do iter = 1, state%limit

         ! Tracking algorithm lost the zero curve
         if (state%y(1) < zero) then
            code = HOMPACK_NF_LOST_CURVE
            return
         end if

         ! Set different error tolerance if the trajectory y(s) has any high curvature
         ! components
         state%curtol = config%cursw*state%hold
         state%relerr = config%arcre
         state%abserr = config%arcae
         if (any(abs(state%yp - state%ypold) > state%curtol)) then
            state%relerr = config%ansre
            state%abserr = config%ansae
         end if

         ! Take a step along the curve
         call stepnf(state, callbacks, config%sspar)

         ! Check if the step failed
         if (state%status /= HOMPACK_NF_NONE) then
            code = state%status
            return
         end if

         ! No step was taken, because the step size or the error tolerances were too small
         if (state%crash) then
            ! Return code for error tolerance too small
            code = HOMPACK_NF_TOL_INCREASED
            ! Change error tolerances
            if (config%arcre < state%relerr) config%arcre = state%relerr
            if (config%ansre < state%relerr) config%ansre = state%relerr
            if (config%arcae < state%abserr) config%arcae = state%abserr
            if (config%ansae < state%abserr) config%ansae = state%abserr
            ! Change limit on number of iterations
            state%limit = state%limit - iter
            return
         end if

         ! Report the new point on the curve to the user, if requested
         state%steps = state%steps + 1
         if (associated(callbacks%monitor)) then
            call callbacks%monitor(n, state%steps, state%nfe, state%s, state%y(1), &
                                   state%y(2:np1), ierr, callbacks%data)
            ! The user asked to stop; the current point is returned as is
            if (ierr /= 0) then
               code = HOMPACK_NF_STOPPED
               return
            end if
         end if

         ! Use Hermite cubic interpolation and Newton iteration to get the answer at lambda=1
         if (state%y(1) >= one) then

            associate (ws => state%workspace)

               ! Save 'yold' for arc length calculation later
               ws%z0 = state%yold
               call rootnf(state, callbacks, config%ansre, config%ansae)
               code = HOMPACK_NF_SUCCESS

               ! Set error flag if 'rootnf' could not get the point on the zero curve at
               ! lambda=1
               if (state%status /= HOMPACK_NF_NONE) code = state%status

               ! Calculate final arc length
               ws%w = state%y - ws%z0
               state%s = state%s - state%hold + norm2(ws%w)
               return

            end associate

         end if

      end do

      ! Lambda has not reached 1 in 'state%limit' steps
      state%limit = 0
      code = HOMPACK_NF_ITER_LIMIT

   end subroutine fixpnf

   subroutine rootnf(state, callbacks, relerr, abserr)
   !! This subroutine finds the point `ybar = (1, xbar)` on the zero curve of the homotopy
   !! map. It starts with two points `yold = (lambdaold, xold)` and `y = (lambda, x)` such
   !! that `lambdaold < 1 <= lambda` , and alternates between secant estimates of `ybar`
   !! and Newton iteration until convergence.

      use hompack_core, only: root, root_state, qofs

      type(nf_state), intent(inout) :: state
         !! State variables for [[fixpnf]].
      type(hompack_xf_callbacks) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      real(dp), intent(in) :: relerr
         !! Relative convergence tolerance.
         !! Iteration is considered converged when `|y(1) - 1| <= relerr + abserr` and the
         !! Newton correction satisfies `||z|| <= relerr*||x|| + abserr`.
      real(dp), intent(in) :: abserr
         !! Absolute convergence tolerance.
         !! Used together with `relerr` in the convergence criteria.

      real(dp) :: dels, qsout, aerr, rerr, sa, sb, sout
      integer :: judy, jw, limit, np1, iflag_root
      logical :: bracket
      type(root_state) :: state_root

      rerr = max(relerr, eps64)
      aerr = max(abserr, zero)
      np1 = state%n + 1
      state%status = HOMPACK_NF_NONE

      ! The limit on the number of iterations allowed may be changed by changing the
      ! following parameter statement
      limit = 2*(int(abs(log10(aerr + rerr))) + 1)

      associate (ws => state%workspace)

         ws%tz = state%y - state%yold
         dels = norm2(ws%tz)

         ! Using two points and tangents on the homotopy zero curve, construct the Hermite
         ! cubic interpolant q(s). Then use 'root' to find the 's' corresponding to
         ! 'lambda=1'. The two points on the zero curve are always chosen to bracket
         ! 'lambda=1', with the bracketing interval always being [0, dels].
         sa = zero
         sb = dels
         iflag_root = 1 ! forces initialization of 'root'
         do
            call root(sout, qsout, sa, sb, rerr, aerr, iflag_root, state_root)
            if (iflag_root > 0) exit
            qsout = qofs(state%yold(1), state%ypold(1), state%y(1), state%yp(1), dels, sout) - one
         end do

         ! If lambda=1 were bracketed, root cannot fail
         if (iflag_root > 2) then
            state%status = HOMPACK_NF_NEWTON_FAILED
            return
         end if

         ! Calculate 'q(sa)' as the initial point for a Newton iteration
         do jw = 1, np1
            ws%w(jw) = qofs(state%yold(jw), state%ypold(jw), state%y(jw), state%yp(jw), dels, sa)
         end do

         ! Tangent information 'yp' is no longer needed. Hereafter, 'yp' represents the most
         ! recent point which is on the opposite side of the hyperplane 'lambda=1' from 'y'

         ! Prepare for main loop
         state%yp = state%yold

         ! Initialize bracket to indicate that the points 'y' and 'yold' bracket 'lambda=1',
         ! thus 'yold = yp'
         bracket = .true.

         ! Main loop
         do judy = 1, limit

            ! Calculate Newton step at current estimate 'w'
            call tangnf(callbacks, state%problem_type, &
                        state%n, ws%w, ws%wp, state%ypold, state%a, state%nfe, state%status, &
                        ws%qr, ws%alpha, ws%tz, ws%pivot)
            if (state%status /= HOMPACK_NF_NONE) return

            ! Next point = current point + Newton step
            ws%w = ws%w + ws%tz

            ! Check for convergence
            if ((abs(ws%w(1) - one) <= rerr + aerr) .and. &
                (norm2(ws%tz) <= rerr*norm2(ws%w(2:np1)) + aerr)) then
               state%y = ws%w
               return
            end if

            ! Prepare for next iteration
            if (abs(ws%w(1) - one) <= rerr + aerr) then
               state%ypold = ws%wp
               cycle
            end if

            ! Update 'y' and 'yold'
            state%yold = state%y
            state%y = ws%w

            ! Update 'yp' such that 'yp' is the most recent point opposite of 'lambda=1'
            ! from 'y'. Set bracket=.true. iff 'y' and 'yold' bracket 'lambda=1' so that
            ! yp = yold .
            if ((state%y(1) - one)*(state%yold(1) - one) > 0) then
               bracket = .false.
            else
               bracket = .true.
               state%yp = state%yold
            end if

            ! Compute dels=||y-yp||
            ws%tz = state%y - state%yp
            dels = norm2(ws%tz)

            ! Compute tz for the linear predictor w = y + tz, where tz = sa*(yold-y).
            sa = (one - state%y(1))/(state%yold(1) - state%y(1))
            ws%tz = sa*(state%yold - state%y)

            ! To insure stability, the linear prediction must be no farther from y than
            ! yp is. This is guaranteed if bracket=true. If linear prediction is too far
            ! away, use bracketing points to compute linear prediction.
            if (.not. bracket) then
               if (norm2(ws%tz) > dels) then
                  ! Compute tz = sa*(yp-y)
                  sa = (one - state%y(1))/(state%yp(1) - state%y(1))
                  ws%tz = sa*(state%yp - state%y)
               end if
            end if

            ! Compute estimate w = y + tz  and save old tangent vector.
            ws%w = ws%w + ws%tz
            state%ypold = ws%wp

         end do

         ! The alternating secant estimation and Newton iteration has not converged in
         ! 'limit' iterations
         state%status = HOMPACK_NF_NEWTON_FAILED

      end associate

   end subroutine rootnf

   subroutine stepnf(state, callbacks, sspar)
   !! This subroutine takes one step along the zero curve of the homotopy map using a
   !! predictor-corrector algorithm. The predictor uses a Hermite cubic interpolant, and
   !! the corrector returns to the zero curve along the flow normal to the Davidenko flow.
   !! [[stepnf]] also estimates a step size `h` for the next step along the zero curve.
   !! Normally, [[stepnf]] is used indirectly through [[fixpnf]], and should be called
   !! directly only if it is necessary to modify the stepping algorithm's parameters.

      use hompack_core, only: qofs

      type(nf_state), intent(inout) :: state
         !! State variables for [[fixpnf]].
      type(hompack_xf_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines.
      type(sspar_t), intent(in) :: sspar
         !! Step-size control parameters.

      real(dp), parameter :: twou = 2*eps64, fouru = 4*eps64
      real(dp) :: dcalc, hfail, ht, lcalc, rcalc, rholen, temp
      integer :: itnum, j, judy, np1
      logical :: fail, nonfinite

      ! Newton iterations allowed before reducing the step size 'h'
      integer, parameter:: max_newton = 4

      np1 = state%n + 1
      state%status = HOMPACK_NF_NONE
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
            if (state%status /= HOMPACK_NF_NONE) return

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
                  nonfinite = (state%status == HOMPACK_NF_NONFINITE)
                  if (nonfinite) state%status = HOMPACK_NF_NONE
                  if (nonfinite) exit
                  if (state%status /= HOMPACK_NF_NONE) return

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
                  state%status = merge(HOMPACK_NF_NONFINITE, HOMPACK_NF_NEWTON_FAILED, nonfinite)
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
               nonfinite = (state%status == HOMPACK_NF_NONFINITE)
               if (nonfinite) state%status = HOMPACK_NF_NONE
               if (nonfinite) exit
               if (state%status /= HOMPACK_NF_NONE) return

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
               state%status = merge(HOMPACK_NF_NONFINITE, HOMPACK_NF_NEWTON_FAILED, nonfinite)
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

      use lapack_interfaces, only: dgeqpf, dormqr

      type(hompack_xf_callbacks), intent(in) :: callbacks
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
         !! Number of homotopy/Jacobian evaluations performed.
         !! Incremented by one on every successful call.
      integer, intent(out) :: status
         !! Status:
         !!
         !! * `HOMPACK_NF_NONE` : normal return.
         !! * `HOMPACK_NF_CALLBACK_ERROR` : a user callback returned a nonzero error flag.
         !! * `HOMPACK_NF_NONFINITE` : the homotopy map or its Jacobian is not finite at `y`.
         !! * `HOMPACK_NF_INTERNAL_ERROR` : a BLAS or LAPACK routine rejected an argument.
         !! * `HOMPACK_NF_RANK_LOSS` : Jacobian matrix lost full rank (`rank < n`); iteration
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

      real(dp) :: lambda, sigma, ypnorm
      integer :: i, j, k, np1, np2, info, ierr

      lambda = y(1)
      np1 = n + 1
      np2 = n + 2
      nfe = nfe + 1
      status = HOMPACK_NF_NONE

      ! Compute the jacobian matrix, store it and homotopy map in QR. If the user did not
      ! supply the jacobian callback, it is approximated by forward finite differences.
      if (problem_type == HOMPACK_PROBLEM_CURVE_TRACK) then

         ! QR = [ d rho(a,lambda,x)/d lambda , d rho(a,lambda,x)/dx , rho(a,lambda,x) ]
         call callbacks%rho(n, size(a), a, lambda, y(2:np1), qr(:, np2), ierr, callbacks%data)
         if (ierr /= 0) then
            status = HOMPACK_NF_CALLBACK_ERROR
            return
         end if

         if (associated(callbacks%rhojac)) then
            call callbacks%rhojac(n, size(a), a, lambda, y(2:np1), qr(:, 1:np1), ierr, &
                                  callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_NF_CALLBACK_ERROR
               return
            end if
         else
            call fdjac_rho(callbacks%rho, n, size(a), a, lambda, y(2:np1), qr(:, np2), &
                           qr(:, 1:np1), ierr, callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_NF_CALLBACK_ERROR
               return
            end if
         end if

      else

         call callbacks%f(n, y(2:np1), tz(1:n), ierr, callbacks%data)
         if (ierr /= 0) then
            status = HOMPACK_NF_CALLBACK_ERROR
            return
         end if

         ! First and last columns of QR
         if (problem_type == HOMPACK_PROBLEM_FIX_POINT) then
            ! QR = [ a - f(x), ... , x - a + lambda(a - f(x)) ]
            qr(:, 1) = a - tz(1:n)
         else
            ! QR = [ f(x) - x + a, ... , x - a + lambda(f(x) - x + a) ]
            qr(:, 1) = tz(1:n) - y(2:np1) + a
         end if
         qr(:, np2) = y(2:np1) - a + lambda*qr(:, 1)

         ! Columns 2 to n+1 of QR: first df(x)/dx, then the homotopy jacobian
         if (associated(callbacks%fjac)) then
            call callbacks%fjac(n, y(2:np1), qr(:, 2:np1), ierr, callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_NF_CALLBACK_ERROR
               return
            end if
         else
            call fdjac_f(callbacks%f, n, y(2:np1), tz(1:n), qr(:, 2:np1), ierr, callbacks%data)
            if (ierr /= 0) then
               status = HOMPACK_NF_CALLBACK_ERROR
               return
            end if
         end if

         if (problem_type == HOMPACK_PROBLEM_FIX_POINT) then
            ! i - lambda*df(x)
            qr(:, 2:np1) = -lambda*qr(:, 2:np1)
            do k = 1, n
               qr(k, k + 1) = one + qr(k, k + 1)
            end do
         else
            ! lambda*df(x) + (1 - lambda)*i
            qr(:, 2:np1) = lambda*qr(:, 2:np1)
            do k = 1, n
               qr(k, k + 1) = one - lambda + qr(k, k + 1)
            end do
         end if

      end if

      ! A non-finite homotopy map or Jacobian would propagate silently through the QR
      ! factorization, and only surface later as a misleading Newton failure
      if (.not. all(ieee_is_finite(qr))) then
         status = HOMPACK_NF_NONFINITE
         return
      end if

      ! Compute the norm of the homotopy map if it was requested
      if (present(rholen)) rholen = norm2(qr(:, np2))

      ! Reduce the Jacobian matrix to upper triangular form
      pivot = 0
      call dgeqpf(n, np1, qr, n, pivot, yp, alpha, info)
      if (info /= 0) then
         ! Illegal argument; not possible with the dimensions used here
         status = HOMPACK_NF_INTERNAL_ERROR
         return
      end if

      if (abs(qr(n, n)) <= abs(qr(1, 1))*eps64) then
         status = HOMPACK_NF_RANK_LOSS
         return
      end if

      call dormqr('L', 'T', n, 1, n, qr, n, yp, qr(:, np2), n, alpha, 3*n + 3, info)
      if (info /= 0) then
         status = HOMPACK_NF_INTERNAL_ERROR
         return
      end if

      do i = 1, n
         alpha(i) = qr(i, i)
      end do

      ! Compute kernel of Jacobian, which specifies yp=dy/ds.
      tz(np1) = one
      do i = n, 1, -1
         j = i + 1
         tz(i) = -dot_product(qr(i, j:np1), tz(j:np1))/alpha(i)
      end do
      ypnorm = norm2(tz)
      yp(pivot) = tz/ypnorm
      if (dot_product(yp, ypold) < zero) yp = -yp

      ! 'yp' is the unit tangent vector in the correct direction
      !
      ! Compute the minimum norm solution of [d rho(y(s))] v = -rho(y(s)).
      ! 'v' is given by 'p - (p,q)q', where 'p' is any solution of [d rho] v = -rho
      ! and 'q' is a unit vector in the kernel of [d rho].
      alpha(np1) = one
      do i = n, 1, -1
         j = i + 1
         alpha(i) = -(dot_product(qr(i, j:np1), alpha(j:np1)) + qr(i, np2))/alpha(i)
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
      integer, intent(out), optional :: stat
         !! Error status of the allocation.

      integer :: ierr(8)

      if (n <= 0) then
         error stop "Error, `nf_workspace.alloc`: `n` must be positive."
      end if

      if (present(stat)) stat = 0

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
         if (present(stat)) then
            stat = ierr(findloc(ierr /= 0, .true., dim=1))
         else
            error stop "Error, `nf_workspace.alloc`: Allocation failed."
         end if
      end if

   end subroutine nf_workspace_alloc

   pure subroutine nf_state_alloc(self, n, dima, stat)
   !! Initializes [[nf_state]], i.e., (re)allocates all allocatable arrays and sets them to
   !! zero.

      class(nf_state), intent(inout) :: self
         !! State object.
      integer, intent(in)  :: n
         !! Problem dimension.
      integer, intent(in)  :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out), optional   :: stat
         !! Error status of the allocation.

      integer :: ierr(6)

      if (n <= 0) then
         error stop "Error, `nf_state.alloc`: `n` must be positive."
      end if

      if (dima <= 0) then
         error stop "Error, `nf_state.alloc`: `dima` must be positive."
      end if

      if (present(stat)) stat = 0

      ! Deallocate any previously allocated arrays
      self%n = 0
      if (allocated(self%y)) deallocate (self%y)
      if (allocated(self%yold)) deallocate (self%yold)
      if (allocated(self%yp)) deallocate (self%yp)
      if (allocated(self%ypold)) deallocate (self%ypold)
      if (allocated(self%a)) deallocate (self%a)

      ! Allocate/initialize state arrays
      allocate (self%y(n + 1), source=zero, stat=ierr(1))
      allocate (self%yold(n + 1), source=zero, stat=ierr(2))
      allocate (self%yp(n + 1), source=zero, stat=ierr(3))
      allocate (self%ypold(n + 1), source=zero, stat=ierr(4))
      allocate (self%a(dima), source=zero, stat=ierr(5))

      ! Initialize workspace
      call self%workspace%alloc(n, stat=ierr(6))

      if (any(ierr /= 0)) then
         if (present(stat)) then
            stat = ierr(findloc(ierr /= 0, .true., dim=1))
         else
            error stop "Error, `nf_state.alloc`: Allocation failed."
         end if
         return
      end if

      ! Set problem dimension now that allocation is successful
      self%n = n

   end subroutine nf_state_alloc

   pure subroutine nf_state_reset(self, problem_type, x0, a)
   !! Reset the scalar and vector fields of [[nf_state]] to the start conditions of a new
   !! solve. The arrays must have been allocated with `alloc`.

      class(nf_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: problem_type
         !! Problem type.
      real(dp), intent(in) :: x0(:)
         !! Initial point at \(\lambda=0\), of size `self%n`.
      real(dp), intent(in) :: a(:)
         !! Parameter vector of the homotopy, of size `size(self%a)`. For fixed-point and
         !! zero-finding problems, it is the initial point `x0`.

      self%problem_type = problem_type
      self%status = HOMPACK_NF_NONE
      self%abserr = zero
      self%relerr = zero
      self%curtol = zero
      self%h = 0.1_dp
      self%hold = one
      self%s = zero
      self%nfe = 0
      self%steps = 0
      self%start = .true.
      self%crash = .false.

      self%y = zero
      self%yold = zero
      self%yp = zero
      self%ypold = zero
      self%y(2:) = x0
      self%yp(1) = one
      self%ypold(1) = one
      self%a(:) = a

   end subroutine nf_state_reset

   logical pure function nf_status_ok(self) result(result)
   !! This function checks if the status code indicates success.

      class(nf_status), intent(in) :: self
         !! Status object.

      result = (self%code == HOMPACK_NF_SUCCESS)

   end function nf_status_ok

   pure integer function nf_status_row(code) result(row)
   !! This function returns the row of [[NF_STATUS_TABLE]] that describes a status code.
   !! Unrecognized codes map to the row of unknown status.

      integer, intent(in) :: code
         !! Status code.

      row = findloc(NF_STATUS_TABLE%code, code, dim=1)
      if (row == 0) row = findloc(NF_STATUS_TABLE%code, HOMPACK_NF_STATUS_UNKNOWN, dim=1)

   end function nf_status_row

   pure function nf_status_message(self) result(result)
   !! This function returns the message associated with the status object.

      class(nf_status), intent(in) :: self
         !! Status object.
      character(len=NF_MESSAGE_LEN) :: result

      type(nf_status_info) :: info
      character(len=:), allocatable :: text

      info = NF_STATUS_TABLE(nf_status_row(self%code))

      text = trim(info%text)
      if (len_trim(self%text) > 0) then
         text = text//" "//trim(self%text)
      end if

      result = "["//trim(info%level)//", `"//trim(self%source)//"`] "//text

   end function nf_status_message

end module hompack_nf
