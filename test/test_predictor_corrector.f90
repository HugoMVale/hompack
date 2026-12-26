module test_pc_stub
!! Predictor-corrector state with a prescribed step and a prescribed sequence of corrections.

   use hompack_kinds, only: dp, zero, one
   use hompack_problem, only: problem_callbacks
   use hompack_predictor_corrector, only: pc_state, pc_config
   use hompack_status_codes, only: HOMPACK_NONE
   implicit none
   private

   public :: stub_state

   type, extends(pc_state) :: stub_state
      integer :: corrections = 0
         !! Number of corrections computed.
   contains
      procedure :: take_step => stub_state_take_step
      procedure :: correct => stub_state_correct
   end type

contains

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
   use hompack_predictor_corrector, only: resolve_pc_config, track_curve
   use hompack_problem, only: problem_callbacks, HOMPACK_PROBLEM_ZERO_FIND
   use hompack_status_codes, only: HOMPACK_SUCCESS
   use test_assertions
   use test_pc_stub
   implicit none

   call test_begin_step()
   call test_equal_lambda()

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

   subroutine start_state(state)
      !! Set the start conditions of a scalar problem.
      type(stub_state), intent(out) :: state

      integer :: stat

      call state%alloc(1, 1, stat)
      call assert_integer_equal(stat, 0, "allocation")
      call state%reset(HOMPACK_PROBLEM_ZERO_FIND, [zero])
   end subroutine start_state

end program test_predictor_corrector
