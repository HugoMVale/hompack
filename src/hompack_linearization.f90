module hompack_linearization
!! The linear algebra of the methods that need the kernel of the homotopy Jacobian: the
!! tangent to the zero curve, and the Newton step towards it.
!!
!! The algorithms that track the curve only use the abstract type
!! [[homotopy_linearization]], so they do not depend on how the Jacobian is stored and
!! factorized. Each extension holds the callbacks that evaluate the Jacobian, and its own
!! workspace.

   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_problem, only: xf_callbacks
   use hompack_homotopy, only: homotopy_jacobian
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_RANK_LOSS, HOMPACK_INTERNAL_ERROR
   use hompack_lapack_interfaces, only: dgeqpf, dormqr
   implicit none
   private

   public :: homotopy_linearization, new_dense_linearization
   public :: iteration_budget, extended_budget

   integer, parameter :: MIN_BUDGET = 100
      !! Lower bound of `iteration_budget`.
   integer, parameter :: BUDGET_FACTOR = 5
      !! Ratio of `iteration_budget` and the iterations needed at the last point of the curve.

   type, abstract :: homotopy_linearization
   !! Linear approximation of the homotopy map at a point. `evaluate` sets the point;
   !! `tangent` must be called next, and then `newton_step`, if needed.
      logical :: has_rhojac = .false.
         !! Whether the Jacobian of curve-tracking problems is supplied by the user. If so,
         !! `evaluate` does not call `rho`, unless its value is requested.
      integer :: iterations = 0
         !! Largest number of iterations needed to solve a linear system since the last call to
         !! `evaluate`. Zero if the systems are solved with a direct method.
   contains
      procedure(evaluate_i), deferred :: evaluate
      procedure(tangent_i), deferred :: tangent
      procedure(newton_step_i), deferred :: newton_step
   end type homotopy_linearization

   abstract interface
      subroutine evaluate_i(self, problem_type, a, y, nfev, njev, status, rho)
      !! Evaluate the Jacobian of the homotopy map at `y` and, optionally, the map.
         import :: dp, homotopy_linearization
         class(homotopy_linearization), intent(inout) :: self
         integer, intent(in) :: problem_type
            !! Problem type.
         real(dp), intent(in), contiguous :: a(:)
            !! Parameter vector of the homotopy.
         real(dp), intent(in), contiguous :: y(:)
            !! Point `(lambda, x)`. `Shape: (n+1)`.
         integer, intent(inout) :: nfev
            !! Number of evaluations of `f` or `rho`, see [[homotopy_jacobian]].
         integer, intent(inout) :: njev
            !! Number of evaluations of `fjac` or `rhojac`, see [[homotopy_jacobian]].
         integer, intent(out) :: status
            !! `HOMPACK_NONE`, `HOMPACK_CALLBACK_ERROR` or `HOMPACK_NONFINITE`.
         real(dp), intent(out), optional, contiguous :: rho(:)
            !! Value of the homotopy map. `Shape: (n)`.
      end subroutine evaluate_i

      subroutine tangent_i(self, ypold, yp, status, max_iterations)
      !! Compute the unit vector `yp` in the kernel of the Jacobian, i.e., the tangent `dy/ds`
      !! to the zero curve. Its sign is such that it makes an acute angle with `ypold`.
         import :: dp, homotopy_linearization
         class(homotopy_linearization), intent(inout) :: self
         real(dp), intent(in), contiguous :: ypold(:)
            !! Tangent vector that orients the new one. `Shape: (n+1)`.
         real(dp), intent(out), contiguous :: yp(:)
            !! Unit tangent vector. `Shape: (n+1)`.
         integer, intent(out) :: status
            !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS`, `HOMPACK_LINEAR_FAILED` (which a smaller
            !! step may avoid), `HOMPACK_MEMORY_ERROR` or `HOMPACK_INTERNAL_ERROR`.
         integer, intent(in), optional :: max_iterations
            !! Iterations after which an iterative method gives up on a linear system, with
            !! `HOMPACK_LINEAR_FAILED`. By default, it only does so after very many. Direct
            !! methods ignore it.
      end subroutine tangent_i

      subroutine newton_step_i(self, rho, yp, dz, status, max_iterations)
      !! Compute the Newton step: the solution of minimum norm of `[d rho] dz = -rho`.
         import :: dp, homotopy_linearization
         class(homotopy_linearization), intent(inout) :: self
         real(dp), intent(in), contiguous :: rho(:)
            !! Value of the homotopy map. `Shape: (n)`.
         real(dp), intent(in), contiguous :: yp(:)
            !! Unit tangent vector computed by `tangent`. `Shape: (n+1)`.
         real(dp), intent(out), contiguous :: dz(:)
            !! Newton step. `Shape: (n+1)`.
         integer, intent(out) :: status
            !! Same as in `tangent`.
         integer, intent(in), optional :: max_iterations
            !! Same as in `tangent`.
      end subroutine newton_step_i
   end interface

   type, extends(homotopy_linearization) :: dense_linearization
   !! Linearization with a full Jacobian, reduced to upper triangular form by a QR
   !! factorization with column pivoting.
      integer :: n = 0
         !! Problem dimension.
      type(xf_callbacks) :: callbacks
         !! User-supplied callbacks.
      real(dp), allocatable :: qr(:, :)
         !! Homotopy Jacobian and its QR factorization. `Shape: (n, n+1)`.
      real(dp), allocatable :: tau(:)
         !! Scalar factors of the elementary reflectors. `Shape: (n+1)`.
      real(dp), allocatable :: work(:)
         !! LAPACK workspace. `Shape: (3*n+3)`.
      real(dp), allocatable :: z(:)
         !! Solution of a triangular system, before the permutation. `Shape: (n+1)`.
      real(dp), allocatable :: qtr(:)
         !! Homotopy map multiplied by the transpose of the orthogonal factor. `Shape: (n)`.
      integer, allocatable :: pivot(:)
         !! Column permutation of the factorization. `Shape: (n+1)`.
   contains
      procedure :: evaluate => dense_linearization_evaluate
      procedure :: tangent => dense_linearization_tangent
      procedure :: newton_step => dense_linearization_newton_step
   end type dense_linearization

contains

   pure integer function iteration_budget(needed) result(budget)
   !! Iterations allowed to each linear system of the corrector, if the ones at the last point
   !! of the zero curve needed `needed` iterations.
   !!
   !! If the predictor goes too far, the Jacobian there can be strongly indefinite, e.g. if it
   !! is positive definite along the curve but \(\lambda\) is well above one. An iterative
   !! method would then take thousands of iterations, while a shorter step needs about as many
   !! as the last point of the curve. Therefore, the method is only allowed a few times this
   !! number, and the step size is reduced if it fails. The budget is relative, and extended
   !! after each failure (see `extended_budget`), so that it adapts to problems that always
   !! need many iterations.
      integer, intent(in) :: needed
      budget = max(MIN_BUDGET, BUDGET_FACTOR*min(needed, huge(1)/BUDGET_FACTOR))
   end function iteration_budget

   pure integer function extended_budget(budget) result(extended)
   !! Iterations allowed after a failure with `budget` iterations.
      integer, intent(in) :: budget
      extended = 2*min(budget, huge(1)/2)
   end function extended_budget

   subroutine new_dense_linearization(linearization, callbacks, n, stat)
   !! Create a linearization with a full Jacobian, after releasing the previous one.

      class(homotopy_linearization), allocatable, intent(out) :: linearization
         !! Linearization. Not allocated if `stat` is not zero.
      type(xf_callbacks), intent(in) :: callbacks
         !! User-supplied callbacks.
      integer, intent(in) :: n
         !! Problem dimension.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      type(dense_linearization), allocatable :: dense

      allocate (dense, stat=stat)
      if (stat /= 0) return
      allocate (dense%qr(n, n + 1), dense%tau(n + 1), dense%work(3*n + 3), dense%z(n + 1), &
                dense%qtr(n), source=zero, stat=stat)
      if (stat /= 0) return
      allocate (dense%pivot(n + 1), source=0, stat=stat)
      if (stat /= 0) return

      dense%n = n
      dense%callbacks = callbacks
      dense%has_rhojac = associated(callbacks%rhojac)
      call move_alloc(dense, linearization)

   end subroutine new_dense_linearization

   subroutine dense_linearization_evaluate(self, problem_type, a, y, nfev, njev, status, rho)
   !! Evaluate the full Jacobian of the homotopy map. See [[homotopy_linearization]].

      class(dense_linearization), intent(inout) :: self
      integer, intent(in) :: problem_type
      real(dp), intent(in), contiguous :: a(:)
      real(dp), intent(in), contiguous :: y(:)
      integer, intent(inout) :: nfev
      integer, intent(inout) :: njev
      integer, intent(out) :: status
      real(dp), intent(out), optional, contiguous :: rho(:)

      call homotopy_jacobian(self%callbacks, problem_type, self%n, a, y(1), y(2:self%n + 1), &
                             self%qr, nfev, njev, status, rho)

   end subroutine dense_linearization_evaluate

   subroutine dense_linearization_tangent(self, ypold, yp, status, max_iterations)
   !! Factorize the Jacobian, check that it has full rank, and compute the tangent vector.
   !! See [[homotopy_linearization]].

      class(dense_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: ypold(:)
      real(dp), intent(out), contiguous :: yp(:)
      integer, intent(out) :: status
      integer, intent(in), optional :: max_iterations

      integer :: i, info

      associate (n => self%n, qr => self%qr, z => self%z)

         status = HOMPACK_NONE

         self%pivot = 0
         call dgeqpf(n, n + 1, qr, n, self%pivot, self%tau, self%work, info)
         if (info /= 0) then
            ! Illegal argument; not possible with the dimensions used here
            status = HOMPACK_INTERNAL_ERROR
            return
         end if
         if (abs(qr(n, n)) <= abs(qr(1, 1))*eps64) then
            status = HOMPACK_RANK_LOSS
            return
         end if

         z(n + 1) = one
         do i = n, 1, -1
            z(i) = -dot_product(qr(i, i + 1:n + 1), z(i + 1:n + 1))/qr(i, i)
         end do
         yp(self%pivot) = z/norm2(z)
         if (dot_product(yp, ypold) < zero) yp = -yp

      end associate

   end subroutine dense_linearization_tangent

   subroutine dense_linearization_newton_step(self, rho, yp, dz, status, max_iterations)
   !! Compute the Newton step from the factorization. See [[homotopy_linearization]].

      class(dense_linearization), intent(inout) :: self
      real(dp), intent(in), contiguous :: rho(:)
      real(dp), intent(in), contiguous :: yp(:)
      real(dp), intent(out), contiguous :: dz(:)
      integer, intent(out) :: status
      integer, intent(in), optional :: max_iterations

      real(dp) :: sigma
      integer :: i, info

      associate (n => self%n, qr => self%qr, z => self%z, qtr => self%qtr)

         status = HOMPACK_NONE

         qtr = rho
         call dormqr('L', 'T', n, 1, n, qr, n, self%tau, qtr, n, self%work, 3*n + 3, info)
         if (info /= 0) then
            status = HOMPACK_INTERNAL_ERROR
            return
         end if

         ! The minimum norm solution is 'p - (p,q)q', where 'p' is any solution of
         ! [d rho] p = -rho and 'q' is a unit vector in the kernel of [d rho], the tangent
         z(n + 1) = one
         do i = n, 1, -1
            z(i) = -(dot_product(qr(i, i + 1:n + 1), z(i + 1:n + 1)) + qtr(i))/qr(i, i)
         end do
         dz(self%pivot) = z

         sigma = dot_product(dz, yp)
         dz = dz - sigma*yp

      end associate

   end subroutine dense_linearization_newton_step

end module hompack_linearization
