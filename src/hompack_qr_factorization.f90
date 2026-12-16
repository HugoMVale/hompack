module hompack_qr_factorization
!! QR factorization of a square matrix that can be updated after a rank-one change of the
!! matrix, at a cost of \( O(n^2) \) operations instead of the \( O(n^3) \) of a new
!! factorization. It is the basis of the quasi-Newton methods.

   use ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_RANK_LOSS, HOMPACK_INTERNAL_ERROR
   use hompack_blas_interfaces, only: dgemv, dtrsv
   use hompack_lapack_interfaces, only: dgeqrf, dorgqr
   implicit none
   private

   real(dp), parameter :: noise_level = 100*eps64
      !! Relative size below which a Broyden correction is considered to be roundoff noise.

   type, public :: qr_factorization
   !! Factorization \( A = QR \), with \(Q\) orthogonal and \(R\) upper triangular. Both
   !! factors are stored explicitly. [[qr_factorization:alloc]] must be called first.
      integer :: n = 0
         !! Order of the matrix.
      real(dp), allocatable :: q(:, :)
         !! Orthogonal factor.
      real(dp), allocatable :: r(:, :)
         !! Upper triangular factor. The elements below the diagonal are zero.
      real(dp), allocatable, private :: tau(:)
         !! Scalar factors of the elementary reflectors.
      real(dp), allocatable, private :: work(:)
         !! LAPACK workspace.
   contains
      procedure :: alloc => qr_factorization_alloc
      procedure :: factorize => qr_factorization_factorize
      procedure :: update => qr_factorization_update
      procedure :: broyden => qr_factorization_broyden
      procedure :: solve => qr_factorization_solve
   end type qr_factorization

contains

   pure subroutine qr_factorization_alloc(self, n, stat)
   !! (Re)allocate the factorization of a matrix of order `n`.

      class(qr_factorization), intent(inout) :: self
      integer, intent(in) :: n
         !! Order of the matrix.
      integer, intent(out) :: stat
         !! Error status of the allocation.

      if (allocated(self%q)) deallocate (self%q)
      if (allocated(self%r)) deallocate (self%r)
      if (allocated(self%tau)) deallocate (self%tau)
      if (allocated(self%work)) deallocate (self%work)
      self%n = 0

      allocate (self%q(n, n), self%r(n, n), self%tau(n), self%work(n), source=zero, &
                stat=stat)
      if (stat == 0) self%n = n

   end subroutine qr_factorization_alloc

   subroutine qr_factorization_factorize(self, a, status)
   !! Compute the factorization of `a`, and check that the matrix has full rank.

      class(qr_factorization), intent(inout) :: self
      real(dp), intent(in) :: a(self%n, self%n)
         !! Matrix to be factorized. Its elements must be finite.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, `HOMPACK_RANK_LOSS` or `HOMPACK_INTERNAL_ERROR`.

      integer :: i, n, info
      real(dp) :: diag_min, diag_max

      status = HOMPACK_NONE
      n = self%n

      self%q = a
      call dgeqrf(n, n, self%q, n, self%tau, self%work, n, info)
      if (info /= 0) then
         ! Illegal argument; not possible with the dimensions used here
         status = HOMPACK_INTERNAL_ERROR
         return
      end if

      self%r = zero
      diag_min = huge(one)
      diag_max = zero
      do i = 1, n
         self%r(1:i, i) = self%q(1:i, i)
         diag_min = min(diag_min, abs(self%r(i, i)))
         diag_max = max(diag_max, abs(self%r(i, i)))
      end do

      call dorgqr(n, n, n, self%q, n, self%tau, self%work, n, info)
      if (info /= 0) then
         status = HOMPACK_INTERNAL_ERROR
         return
      end if

      if (diag_min <= diag_max*eps64) status = HOMPACK_RANK_LOSS

   end subroutine qr_factorization_factorize

   pure subroutine qr_factorization_update(self, u, v)
   !! Replace the factorization of \(A\) by that of \( A + u v^T \).
   !!
   !! The update is \( Q(R + t v^T) \), with \( t = Q^T u \). Plane rotations first reduce
   !! `t` to a multiple of the first unit vector, which turns `R` into an upper Hessenberg
   !! matrix. The rank-one term then only changes its first row, and a second sweep of
   !! rotations restores the triangular form.

      class(qr_factorization), intent(inout) :: self
      real(dp), intent(in) :: u(self%n)
         !! Column factor of the update.
      real(dp), intent(in) :: v(self%n)
         !! Row factor of the update.

      real(dp) :: t(self%n), c, s
      integer :: i, n

      n = self%n
      call dgemv('T', n, n, one, self%q, n, u, 1, zero, t, 1)

      do i = n - 1, 1, -1
         if (t(i + 1) == zero) cycle
         call givens(t(i), t(i + 1), c, s)
         call rotate(c, s, self%r(i, i:n), self%r(i + 1, i:n))
         call rotate(c, s, self%q(:, i), self%q(:, i + 1))
      end do

      self%r(1, :) = self%r(1, :) + t(1)*v

      do i = 1, n - 1
         if (self%r(i + 1, i) == zero) cycle
         call givens(self%r(i, i), self%r(i + 1, i), c, s)
         call rotate(c, s, self%r(i, i + 1:n), self%r(i + 1, i + 1:n))
         call rotate(c, s, self%q(:, i), self%q(:, i + 1))
      end do

   end subroutine qr_factorization_update

   pure subroutine qr_factorization_broyden(self, s, f0, f1)
   !! Apply Broyden's update to the factorization of an approximate Jacobian \(A\) of a
   !! function `f`, given a step `s` along which `f` changed from `f0` to `f1`:
   !!
   !! $$ A_+ = A + \frac{(f_1 - f_0 - A s)\, s^T}{s^T s} $$
   !!
   !! Components of \( f_1 - f_0 - A s \) that are not distinguishable from roundoff are
   !! discarded. A zero step leaves the factorization unchanged.

      class(qr_factorization), intent(inout) :: self
      real(dp), intent(in) :: s(self%n)
         !! Step.
      real(dp), intent(in) :: f0(self%n)
         !! Value of the function at the start of the step.
      real(dp), intent(in) :: f1(self%n)
         !! Value of the function at the end of the step.

      real(dp) :: t(self%n), w(self%n), snorm
      integer :: n

      n = self%n
      snorm = norm2(s)
      if (snorm == zero) return

      ! w = f1 - f0 - Q*(R*s)
      call dgemv('N', n, n, one, self%r, n, s, 1, zero, t, 1)
      w = f1 - f0
      call dgemv('N', n, n, -one, self%q, n, t, 1, one, w, 1)

      where (abs(w) <= noise_level*(abs(f1) + abs(f0))) w = zero
      if (all(w == zero)) return

      ! Dividing both factors by the step length avoids the underflow of s^T s
      call self%update(w/snorm, s/snorm)

   end subroutine qr_factorization_broyden

   pure subroutine qr_factorization_solve(self, b, x, status)
   !! Solve \( QRx = b \).

      class(qr_factorization), intent(in) :: self
      real(dp), intent(in) :: b(self%n)
         !! Right-hand side. Its elements must be finite.
      real(dp), intent(out) :: x(self%n)
         !! Solution.
      integer, intent(out) :: status
         !! `HOMPACK_NONE`, or `HOMPACK_RANK_LOSS` if the matrix is so close to singular
         !! that the solution is not finite.

      integer :: n

      n = self%n
      call dgemv('T', n, n, one, self%q, n, b, 1, zero, x, 1)
      call dtrsv('U', 'N', 'N', n, self%r, n, x, 1)

      status = HOMPACK_NONE
      if (.not. all(ieee_is_finite(x))) status = HOMPACK_RANK_LOSS

   end subroutine qr_factorization_solve

   pure subroutine givens(a, b, c, s)
   !! Construct the plane rotation that maps `(a, b)`, with nonzero `b`, onto `(r, 0)`.

      real(dp), intent(inout) :: a
         !! First component; `r` on output.
      real(dp), intent(inout) :: b
         !! Second component; zero on output.
      real(dp), intent(out) :: c
         !! Cosine of the rotation.
      real(dp), intent(out) :: s
         !! Sine of the rotation.

      real(dp) :: r

      r = hypot(a, b)
      c = a/r
      s = b/r
      a = r
      b = zero

   end subroutine givens

   elemental subroutine rotate(c, s, x, y)
   !! Apply a plane rotation to the pair `(x, y)`.

      real(dp), intent(in) :: c
      real(dp), intent(in) :: s
      real(dp), intent(inout) :: x
      real(dp), intent(inout) :: y

      real(dp) :: t

      t = c*x + s*y
      y = c*y - s*x
      x = t

   end subroutine rotate

end module hompack_qr_factorization
