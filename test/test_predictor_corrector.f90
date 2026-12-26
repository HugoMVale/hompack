module test_pc_stub
!! Predictor-corrector state with a prescribed step and a prescribed sequence of corrections.

   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks
   use hompack_predictor_corrector, only: pc_state, pc_config
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_NEWTON_FAILED
   implicit none
   private

   public :: stub_state, line_state

   type, extends(pc_state) :: stub_state
      integer :: corrections = 0
         !! Number of corrections computed.
   contains
      procedure :: take_step => stub_state_take_step
      procedure :: correct => stub_state_correct
   end type

   type, extends(pc_state) :: line_state
   !! Straight curve along the `lambda` axis, on which the search for the point at `lambda = 1`
   !! fails the first times.
      integer :: failures = 0
         !! Number of corrections that will fail.
      integer :: failure_code = HOMPACK_NEWTON_FAILED
         !! Status set by the corrections that fail.
   contains
      procedure :: take_step => line_state_take_step
      procedure :: correct => line_state_correct
   end type

contains

   subroutine line_state_take_step(self, callbacks, config)
      !! Move by `h`.
      class(line_state), intent(inout) :: self
      type(problem_callbacks), intent(in) :: callbacks
      class(pc_config), intent(in) :: config

      self%status = HOMPACK_NONE
      self%start = .false.
      self%retry = .false.
      call self%accept_point(self%y + self%h*self%yp, self%yp)
   end subroutine line_state_take_step

   subroutine line_state_correct(self, callbacks, z, dz)
      !! Fail, or confirm that `z` is on the curve. A failure moves `y`, as real ones can.
      class(line_state), intent(inout) :: self
      type(problem_callbacks), intent(in) :: callbacks
      real(dp), intent(in), contiguous :: z(:)
      real(dp), intent(out), contiguous :: dz(:)

      self%status = HOMPACK_NONE
      dz = zero
      if (self%failures == 0) return
      self%failures = self%failures - 1
      self%status = self%failure_code
      self%y = 7.0_dp
      self%ypold = 7.0_dp
   end subroutine line_state_correct

   subroutine stub_state_take_step(self, callbacks, config)
      !! Step from `lambda = 0.5` to `lambda = 1.5`, along a straight line.
      class(stub_state), intent(inout) :: self
      type(problem_callbacks), intent(in) :: callbacks
      class(pc_config), intent(in) :: config

      self%status = HOMPACK_NONE
      self%yold = [0.5_dp, zero]
      self%y = [1.5_dp, zero]
      self%ypold = [one, zero]
      self%yp = [one, zero]
      self%hold = one
   end subroutine stub_state_take_step

   subroutine stub_state_correct(self, callbacks, z, dz)
      !! The first correction returns to the value of `lambda` of the last point of the curve;
      !! the next ones are zero.
      class(stub_state), intent(inout) :: self
      type(problem_callbacks), intent(in) :: callbacks
      real(dp), intent(in), contiguous :: z(:)
      real(dp), intent(out), contiguous :: dz(:)

      self%status = HOMPACK_NONE
      self%corrections = self%corrections + 1
      dz = zero
      if (self%corrections == 1) dz(1) = 1.5_dp - z(1)
   end subroutine stub_state_correct

end module test_pc_stub

program test_predictor_corrector
!! Test suite for what the predictor-corrector solvers have in common
!! [[hompack_predictor_corrector]].

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_augmented, only: qf_config
   use hompack_predictor_corrector, only: pc_state, resolve_pc_config, track_curve
   use hompack_problem, only: problem_callbacks, HOMPACK_PROBLEM_ZERO_FIND
   use hompack_status_codes, only: HOMPACK_SUCCESS, HOMPACK_NEWTON_FAILED, &
                                   HOMPACK_CALLBACK_ERROR
   use test_assertions
   use test_pc_stub
   implicit none

   call test_begin_step()
   call test_equal_lambda()
   call test_failed_search()

   write (*, "(a)") "All predictor-corrector tests passed."

contains

   subroutine test_begin_step()
      !! Only tolerances that are too small are a reason not to take a step.
      type(stub_state) :: state

      call start_state(state)

      ! A step size that is too small is raised, and the tolerances are not touched
      call state%set_tolerances(1.0e-5_dp, 1.0e-6_dp)
      state%s = 10.0_dp
      state%h = 0.1_dp*state%min_step()
      call state%begin_step()
      call assert_true(.not. state%crash, "small step size does not prevent the step")
      call assert_real_close(state%h, state%min_step(), zero, zero, "step size is raised")
      call assert_real_close(state%relerr, 1.0e-5_dp, zero, zero, "relerr is not changed")
      call assert_real_close(state%abserr, 1.0e-6_dp, zero, zero, "abserr is not changed")

      ! An acceptable step size is not changed
      state%h = 0.1_dp
      call state%begin_step()
      call assert_true(.not. state%crash, "acceptable step")
      call assert_real_close(state%h, 0.1_dp, zero, zero, "step size is kept")

      ! Tolerances that are too small are raised, whatever the step size
      call state%set_tolerances(0.1_dp*eps64, zero)
      state%h = 0.1_dp*state%min_step()
      call state%begin_step()
      call assert_true(state%crash, "small tolerances prevent the step")
      call assert_true(state%relerr > eps64, "relerr is raised")
   end subroutine test_begin_step

   subroutine test_equal_lambda()
      !! The search for the point at `lambda = 1` cannot extrapolate from two points with the
      !! same `lambda`, and must use the one on the other side of `lambda = 1`.
      type(stub_state) :: state
      type(problem_callbacks) :: callbacks
      type(qf_config) :: config
      integer :: code

      call start_state(state)
      call resolve_pc_config(config)
      state%limit = 1
      call track_curve(state, callbacks, config, code)

      call assert_integer_equal(code, HOMPACK_SUCCESS, "equal lambda status")
      call assert_vector_close(state%y, [one, zero], 1.0e-9_dp, zero, "equal lambda point")
      call assert_integer_equal(state%corrections, 2, "equal lambda corrections")
   end subroutine test_equal_lambda

   subroutine test_failed_search()
      !! If the search for the point at `lambda = 1` fails, the last step is repeated with half
      !! the size. If that is not possible, the last point of the curve is returned.
      type(line_state) :: state
      type(problem_callbacks) :: callbacks
      type(qf_config) :: config
      integer :: code

      call resolve_pc_config(config)

      call start_state(state)
      state%h = 1.5_dp
      state%failures = 1
      state%limit = 5
      call track_curve(state, callbacks, config, code)
      call assert_integer_equal(code, HOMPACK_SUCCESS, "repeated step status")
      call assert_vector_close(state%y, [one, zero], 1.0e-9_dp, zero, "repeated step point")
      call assert_integer_equal(state%steps, 2, "the step undone is not counted")
      call assert_real_close(state%s, one, 1.0e-9_dp, zero, "arc length without the step undone")

      ! Failures that a smaller step cannot avoid
      call start_state(state)
      state%h = 1.5_dp
      state%failures = 1
      state%failure_code = HOMPACK_CALLBACK_ERROR
      state%limit = 5
      call track_curve(state, callbacks, config, code)
      call assert_integer_equal(code, HOMPACK_CALLBACK_ERROR, "callback error status")
      call assert_vector_close(state%y, [zero, zero], zero, zero, "callback error point")
      call assert_real_close(state%s, zero, zero, zero, "callback error arc length")

      ! Failures that do not end
      call start_state(state)
      state%h = 1.5_dp
      state%failures = huge(1)
      state%failure_code = HOMPACK_NEWTON_FAILED
      state%limit = 1000
      call track_curve(state, callbacks, config, code)
      call assert_integer_equal(code, HOMPACK_NEWTON_FAILED, "permanent failure status")
      call assert_vector_close(state%y, [one, zero], 1.0e-12_dp, zero, "permanent failure point")
      call assert_true(state%y(1) < one, "permanent failure side")
   end subroutine test_failed_search

   subroutine start_state(state)
      !! Set the start conditions of a scalar problem.
      class(pc_state), intent(inout) :: state

      integer :: stat

      call state%alloc(1, 1, stat)
      call assert_integer_equal(stat, 0, "allocation")
      call state%reset(HOMPACK_PROBLEM_ZERO_FIND, [zero])
   end subroutine start_state

end program test_predictor_corrector
