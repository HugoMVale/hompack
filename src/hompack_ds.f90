module hompack_ds
!! The [[ds_solver]] solver: the algorithm of [[hompack_ode_tracker]] with a sparse Jacobian.

   use hompack_kinds, only: dp
   use hompack_problem, only: problem_callbacks, xs_callbacks
   use hompack_status_codes, only: hompack_status, HOMPACK_NONE, HOMPACK_SUCCESS, &
                                   HOMPACK_INPUT_ERROR, HOMPACK_MEMORY_ERROR
   use hompack_sparse_linearization, only: new_sparse_linearization, check_linear_solver
   use hompack_sparse_matrix, only: check_csr_pattern
   use hompack_solver, only: TYPE_NAME_LEN, hompack_result, hompack_solver_base
   use hompack_ode_tracker, only: df_config, resolve_df_config, ode_tracker_state, &
                                  track_curve_ode
   implicit none
   private

   public :: ds_solver

   type, extends(hompack_solver_base) :: ds_solver
   !! Container to hold the state variables and user-supplied callbacks for the solver.
      type(ode_tracker_state) :: state
      type(df_config) :: config
   contains
      procedure :: initialize => ds_solver_initialize
      procedure :: type_name => ds_solver_type_name
      procedure :: reset_state => ds_solver_reset_state
      procedure :: track => ds_solver_track
   end type

contains

   type(hompack_status) function ds_solver_initialize( &
      self, problem_type, callbacks, n, row_ptr, col_ind, dima, config, &
      linear_solver) result(status)
   !! This function initializes a [[ds_solver]] object for a specified problem type,
   !! user-supplied callbacks, and configuration parameters.

      class(ds_solver), intent(inout) :: self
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
         !! * For `HOMPACK_PROBLEM_CURVE_TRACK`, callback `rho` must be provided. Callbacks
         !!   `rhojacs` and `rhoa` are optional. Without `rhoa`, the parameter vector `a`
         !!   stays fixed; with it, `a` is recomputed when the curve is restarted, which
         !!   removes the integration error accumulated until then, provided that the
         !!   solutions of \( \rho(a,1,x) = 0 \) do not depend on \(a\). Providing `rhoa`
         !!   is recommended if such a function can be written.
         !!
         !! If the Jacobian callback is not provided, the Jacobian is approximated by forward
         !! finite differences. Columns without nonzeros in common rows are perturbed
         !! together, so this usually costs much fewer than `n` additional evaluations of `f`
         !! (or `rho`) per Jacobian. Since this solver has no Newton correction, the accuracy of
         !! the solution is then limited by that of the approximation.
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
      type(df_config), intent(in), optional :: config
         !! Configuration parameters. If not provided, default values are used.
      integer, intent(in), optional :: linear_solver
         !! Method that solves the linear systems:
         !! * `HOMPACK_LINEAR_DIRECT` (default): a sparse LU factorization.
         !! * `HOMPACK_LINEAR_ITERATIVE`: the GMRES method with an ILU(0) preconditioner. It is
         !!   only meant for systems whose factors do not fit in memory. It may not detect a
         !!   rank loss of the Jacobian, and instead report a lost curve, a Newton failure, or a
         !!   failure of the linear solver.

      integer :: stat
      type(df_config) :: config_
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
      call resolve_df_config(config_, problem_type, callbacks%problem_callbacks, status)
      if (status%code /= HOMPACK_NONE) return

      ! Allocate the state in place, to avoid a second, unchecked allocation. Its other
      ! fields are set at the start of each solve.
      call new_sparse_linearization(self%state%linearization, callbacks, n, row_ptr, &
                                    col_ind, stat, linear_solver)
      if (stat == 0) call self%state%alloc(n, self%dima, stat=stat)
      call self%end_initialize(stat, status)
      if (status%code == HOMPACK_SUCCESS) self%config = config_

   end function ds_solver_initialize

   pure function ds_solver_type_name(self) result(name)
   !! Name of the solver type.

      class(ds_solver), intent(in) :: self
         !! Solver object.
      character(len=TYPE_NAME_LEN) :: name

      name = "ds_solver"

   end function ds_solver_type_name

   pure subroutine ds_solver_reset_state(self, x0, a)
   !! Set the start conditions of a new solve.

      class(ds_solver), intent(inout) :: self
         !! Solver object.
      real(dp), intent(in) :: x0(:)
         !! Initial point.
      real(dp), intent(in), optional :: a(:)
         !! Parameter vector.

      call self%state%reset(self%problem_type, x0, a)

   end subroutine ds_solver_reset_state

   subroutine ds_solver_track(self, callbacks, new_budget, result)
   !! Track the zero curve from the current state of the solver.

      class(ds_solver), intent(inout) :: self
         !! Solver object.
      type(problem_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      logical, intent(in) :: new_budget
         !! Whether `config%max_steps` steps are allowed, instead of those left over.
      type(hompack_result), intent(inout) :: result
         !! Result of the call.

      integer :: code

      if (new_budget) self%state%limit = self%config%max_steps
      call track_curve_ode(self%state, callbacks, self%config, code)
      call self%state%result(code, result)

   end subroutine ds_solver_track

end module hompack_ds
