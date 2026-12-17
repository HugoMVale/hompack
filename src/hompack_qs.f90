module hompack_qs
!! The [[qs_solver]] solver: the algorithm of [[hompack_augmented]] with a sparse Jacobian and
!! a Newton corrector.

   use hompack_kinds, only: dp, zero
   use hompack_problem, only: problem_callbacks, xs_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR, &
                                   HOMPACK_RANK_LOSS, HOMPACK_LINEAR_FAILED
   use hompack_solver, only: TYPE_NAME_LEN, hompack_result, hompack_solver_base
   use hompack_predictor_corrector, only: track_curve
   use hompack_augmented, only: qf_config, resolve_qf_config, augmented_state
   use hompack_sparse_linearization, only: sparse_linearization, check_linear_solver
   use hompack_sparse_matrix, only: check_csr_pattern
   implicit none
   private

   public :: qs_solver

   integer, parameter :: MAX_NEWTON = 4
      !! Newton iterations allowed in a step before the step size is reduced.
   integer, parameter :: MIN_LINEAR_ITERATIONS = 100
      !! Lower bound of `linear_limit`.
   integer, parameter :: LINEAR_LIMIT_FACTOR = 5
      !! Ratio of `linear_limit` and the iterations needed at the last point of the curve.

   type, extends(augmented_state) :: qs_state
   !! State variables for [[qs_solver]].
      type(sparse_linearization) :: linearization
         !! Linear algebra of the method, with the callbacks that evaluate the Jacobian.
      real(dp), allocatable :: rho(:)
         !! Workspace for the homotopy map. `Shape: (n)`.
      integer :: newton_iterations = 0
         !! Iterations of the linear solver for the last Newton step that converged.
      integer :: linear_limit = 0
         !! Iterations allowed to the linear solver for a Newton step of the corrector.
   contains
      procedure :: alloc => qs_state_alloc
      procedure :: tangent => qs_state_tangent
      procedure :: correct_prediction => qs_state_correct_prediction
      procedure :: correct => qs_state_correct
   end type

   type, extends(hompack_solver_base) :: qs_solver
   !! Container to hold the state variables and user-supplied callbacks of the solver.
      type(qs_state) :: state
      type(qf_config) :: config
   contains
      procedure :: initialize => qs_solver_initialize
      procedure :: type_name => qs_solver_type_name
      procedure :: reset_state => qs_solver_reset_state
      procedure :: track => qs_solver_track
   end type

contains

   type(hompack_status) function qs_solver_initialize( &
      self, problem_type, callbacks, n, row_ptr, col_ind, dima, config, &
      linear_solver) result(status)
   !! This function initializes a [[qs_solver]] object for a specified problem type,
   !! user-supplied callbacks, and configuration parameters.
   !! It validates the inputs, allocates necessary state variables (deallocation included),
   !! and binds the callbacks to the solver object.

      class(qs_solver), intent(inout) :: self
         !! Solver object.
      integer, intent(in) :: problem_type
         !! Problem type. Must be one of the following:
         !! * `HOMPACK_PROBLEM_FIX_POINT` : solve \( F(x) = x \).
         !! * `HOMPACK_PROBLEM_ZERO_FIND` : solve \( F(x) = 0 \).
         !! * `HOMPACK_PROBLEM_CURVE_TRACK` : track a zero curve of \( \rho(a,\lambda,x) = 0 \).
      type(xs_callbacks), intent(in) :: callbacks
         !! User-supplied function and Jacobian evaluation subroutines. Required callbacks
         !! depend on `problem_type` as follows:
         !! * For `HOMPACK_PROBLEM_FIX_POINT` or `HOMPACK_PROBLEM_ZERO_FIND`, callback `f`
         !!   must be provided. Callback `fjacs` is optional.
         !! * For `HOMPACK_PROBLEM_CURVE_TRACK`, callback `rho` must be provided. Callback
         !!   `rhojacs` is optional.
         !!
         !! If the Jacobian callback is not provided, the Jacobian is approximated by forward
         !! finite differences. Columns without nonzeros in common rows are perturbed
         !! together, so this usually costs much fewer than `n` additional evaluations of `f`
         !! (or `rho`) per Jacobian, and limits its relative accuracy to about
         !! `sqrt(epsilon)`.
      integer, intent(in) :: n
         !! Problem dimension, i.e., the dimension of the independent variable \(x\).
      integer, intent(in), contiguous :: row_ptr(:)
         !! Sparsity pattern of the Jacobian with respect to \(x\) of \(F\), or of \(\rho\) if
         !! `problem_type` is `HOMPACK_PROBLEM_CURVE_TRACK`, in compressed sparse row format:
         !! the nonzeros of row `i` are those from `row_ptr(i)` to `row_ptr(i+1) - 1`. The
         !! pattern must include all the elements that are not always zero. The diagonal has no
         !! special role. `Shape: (n+1)`.
      integer, intent(in), contiguous :: col_ind(:)
         !! Column of each nonzero, in any order within a row. `Shape: (row_ptr(n+1)-1)`.
      integer, intent(in), optional :: dima
         !! Dimension of the parameter vector \(a\). Required if `problem_type` is
         !! `HOMPACK_PROBLEM_CURVE_TRACK`, and must be absent otherwise.
      type(qf_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.
      integer, intent(in), optional :: linear_solver
         !! Method that solves the linear systems:
         !! * `HOMPACK_LINEAR_DIRECT` (default): a sparse LU factorization.
         !! * `HOMPACK_LINEAR_ITERATIVE`: the GMRES method with an ILU(0) preconditioner. It is
         !!   only meant for systems whose factors do not fit in memory. It may not detect a
         !!   rank loss of the Jacobian, and instead report a lost curve, a Newton failure, or a
         !!   failure of the linear solver.

      integer :: stat
      type(qf_config) :: config_
      character(len=:), allocatable :: message

      call self%begin_initialize(problem_type, callbacks%problem_callbacks, n, dima, status)
      if (status%code /= HOMPACK_NONE) return

      call check_csr_pattern(n, n, row_ptr, col_ind, message, stat)
      if (stat /= 0) then
         status%code = HOMPACK_MEMORY_ERROR
         return
      end if
      if (allocated(message)) then
         status%code = HOMPACK_INPUT_ERROR
         status%text = "Invalid sparsity pattern: "//message//"."
         return
      end if

      if (present(linear_solver)) then
         if (.not. check_linear_solver(linear_solver)) then
            status%code = HOMPACK_INPUT_ERROR
            status%text = "`linear_solver` must be `HOMPACK_LINEAR_DIRECT` or &
                          &`HOMPACK_LINEAR_ITERATIVE`."
            return
         end if
      end if

      if (present(config)) config_ = config
      call resolve_qf_config(config_, n, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. Its other
      ! fields are set at the start of each solve.
      call self%state%linearization%initialize(callbacks, n, row_ptr, col_ind, stat, &
                                                 linear_solver)
      if (stat == 0) call self%state%alloc(n, self%dima, stat=stat)
      call self%end_initialize(stat, status)
      if (status%code == HOMPACK_SUCCESS) self%config = config_

   end function qs_solver_initialize

   pure function qs_solver_type_name(self) result(name)
   !! Name of the solver type.

      class(qs_solver), intent(in) :: self
         !! Solver object.
      character(len=TYPE_NAME_LEN) :: name

      name = "qs_solver"

   end function qs_solver_type_name

   pure subroutine qs_solver_reset_state(self, x0, a)
   !! Set the start conditions of a new solve.

      class(qs_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector.

      call self%state%reset(self%problem_type, x0, a)
      self%state%newton_iterations = 0

   end subroutine qs_solver_reset_state

   subroutine qs_solver_track(self, callbacks, new_budget, result)
   !! Track the zero curve from the current state of the solver.

      class(qs_solver), intent(inout) :: self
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

   end subroutine qs_solver_track

   subroutine qs_state_tangent(self, callbacks, z, ypold, yp)
   !! Compute the unit tangent vector to the zero curve at `z`, from a new Jacobian.

      class(qs_state), intent(inout) :: self
         !! State object. `status` is set.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the linearization holds its own.
      real(dp), intent(in), contiguous :: z(:)
         !! Point `(lambda, x)`.
      real(dp), intent(in), contiguous :: ypold(:)
         !! Tangent vector at the previous point, which orients the new one.
      real(dp), intent(out), contiguous :: yp(:)
         !! Unit tangent vector.

      ! The section 'a(:)' avoids an array temporary of the allocatable component
      call self%linearization%evaluate(self%problem_type, self%a(:), z, self%nfev, self%njev, &
                                       self%status)
      if (self%status /= HOMPACK_NONE) return
      call self%linearization%tangent(ypold, yp, self%status)

   end subroutine qs_state_tangent

   subroutine qs_state_correct(self, callbacks, z, dz)
   !! Compute the Newton step at `z`, used to find the point at \(\lambda=1\). A failure of
   !! the linear solver ends the search, so its iterations are not limited.

      class(qs_state), intent(inout) :: self
         !! State object. `status` is set.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the linearization holds its own.
      real(dp), intent(in), contiguous :: z(:)
         !! Current estimate. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Newton step. `Shape: (n+1)`.

      call newton_step(self, z, dz)

   end subroutine qs_state_correct

   subroutine newton_step(state, z, dz, max_iterations)
   !! Compute the Newton step at `z` in the hyperplane normal to the tangent `yp`.

      class(qs_state), intent(inout) :: state
         !! State object. `status` is set.
      real(dp), intent(in), contiguous :: z(:)
         !! Current estimate. `Shape: (n+1)`.
      real(dp), intent(out), contiguous :: dz(:)
         !! Newton step. `Shape: (n+1)`.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations of the iterative linear solver.

      call state%linearization%evaluate(state%problem_type, state%a(:), z, state%nfev, &
                                        state%njev, state%status, state%rho)
      if (state%status /= HOMPACK_NONE) return
      call state%linearization%hyperplane_step(state%rho(:), state%yp(:), dz, state%status, &
                                               max_iterations)

   end subroutine newton_step

   subroutine qs_state_correct_prediction(self, callbacks, rebuild, z, converged)
   !! Return the predicted point `z` to the zero curve with the Newton iteration.
   !! `self%status` is set if an evaluation fails; otherwise, `converged` tells whether
   !! the tolerances were reached.
   !!
   !! If the predictor goes too far, the Jacobian there can be strongly indefinite, e.g. if it
   !! is positive definite along the curve but \(\lambda\) is well above one. The iterative
   !! linear solver would then take thousands of iterations, while a shorter step needs about
   !! as many as the last point of the curve. Therefore, the solver is only allowed a few
   !! times this number, and the step size is reduced if it fails. The limit is relative, and
   !! doubled after each failure, so that it adapts to problems that always need many
   !! iterations.

      class(qs_state), intent(inout) :: self
         !! State object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks. Not used: the linearization holds its own.
      logical, intent(in) :: rebuild
         !! Whether a previous attempt of the same step failed. If not, the last system solved
         !! was the one for the tangent at the current point.
      real(dp), intent(inout), contiguous :: z(:)
         !! Predicted point on input, corrected point on output.
      logical, intent(out) :: converged
         !! Whether the iteration converged.

      real(dp) :: dz(self%n + 1)
      integer :: iter

      converged = .false.

      ! The tangent can take few iterations only because the previous one is a good initial
      ! approximation, so it is not enough to estimate those of the Newton step
      if (.not. rebuild) &
         self%linear_limit = max(MIN_LINEAR_ITERATIONS, LINEAR_LIMIT_FACTOR* &
                                 max(self%newton_iterations, self%linearization%iterations))

      do iter = 1, MAX_NEWTON

         call newton_step(self, z, dz, self%linear_limit)
         if (self%status /= HOMPACK_NONE) exit

         z = z + dz
         if (norm2(dz) <= self%relerr*norm2(z) + self%abserr) then
            converged = .true.
            self%newton_iterations = self%linearization%iterations
            return
         end if

      end do

      if (self%status == HOMPACK_LINEAR_FAILED .and. self%linear_limit < huge(1)/2) &
         self%linear_limit = 2*self%linear_limit

      ! The system is also singular if the curve has turned by 90 degrees, so this is only a
      ! failure to converge, unless the step size cannot be reduced further
      if (self%status == HOMPACK_RANK_LOSS .and. self%h > self%min_step()) &
         self%status = HOMPACK_NONE

   end subroutine qs_state_correct_prediction

   pure subroutine qs_state_alloc(self, n, dima, stat)
   !! (Re)allocate all the arrays of the state, except those of the linearization, and set
   !! them to zero.

      class(qs_state), intent(inout) :: self
         !! State object.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(in) :: dima
         !! Dimension of the parameter vector `a`.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      if (allocated(self%rho)) deallocate (self%rho)

      call self%curve_state%alloc(n, dima, stat)
      if (stat == 0) allocate (self%rho(n), source=zero, stat=stat)
      if (stat /= 0) self%n = 0

   end subroutine qs_state_alloc

end module hompack_qs
