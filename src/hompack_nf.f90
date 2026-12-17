module hompack_nf
!! The [[nf_solver]] solver: the normal-flow algorithm of [[hompack_normal_flow]] with a dense
!! Jacobian.

   use hompack_kinds, only: dp
   use hompack_problem, only: problem_callbacks, xf_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS
   use hompack_linearization, only: new_dense_linearization
   use hompack_solver, only: TYPE_NAME_LEN, hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: track_curve
   use hompack_normal_flow, only: nf_config, resolve_nf_config, normal_flow_state
   implicit none
   private

   public :: nf_solver

   type, extends(hompack_solver_base) :: nf_solver
   !! Container to hold the state variables and user-supplied callbacks of the solver.
      type(normal_flow_state) :: state
      type(nf_config) :: config
   contains
      procedure :: initialize => nf_solver_initialize
      procedure :: type_name => nf_solver_type_name
      procedure :: reset_state => nf_solver_reset_state
      procedure :: track => nf_solver_track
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

      integer :: stat
      type(nf_config) :: config_

      call self%begin_initialize(problem_type, callbacks%problem_callbacks, n, dima, status)
      if (status%code /= HOMPACK_NONE) return

      if (present(config)) config_ = config
      call resolve_nf_config(config_, n, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. Its other
      ! fields are set at the start of each solve.
      call new_dense_linearization(self%state%linearization, callbacks, n, stat)
      if (stat == 0) call self%state%alloc(n, self%dima, stat=stat)
      call self%end_initialize(stat, status)
      if (status%code == HOMPACK_SUCCESS) self%config = config_

   end function nf_solver_initialize

   pure function nf_solver_type_name(self) result(name)
   !! Name of the solver type.

      class(nf_solver), intent(in) :: self
         !! Solver object.
      character(len=TYPE_NAME_LEN) :: name

      name = "nf_solver"

   end function nf_solver_type_name

   pure subroutine nf_solver_reset_state(self, x0, a)
   !! Set the start conditions of a new solve.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector.

      call self%state%reset(self%problem_type, x0, a)

   end subroutine nf_solver_reset_state

   subroutine nf_solver_track(self, callbacks, new_budget, result)
   !! Track the zero curve from the current state of the solver.

      class(nf_solver), intent(inout) :: self
         !! Solver object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(in) :: new_budget
         !! Whether `config%max_steps` steps are allowed, instead of those left over.
      type(hompack_result), intent(inout) :: result
         !! Result of the call.

      integer :: code

      if (new_budget) self%state%limit = self%config%max_steps
      call track_curve(self%state, callbacks, self%config, code)
      call self%state%result(code, result)

   end subroutine nf_solver_track

end module hompack_nf
