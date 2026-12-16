program test_qr_factorization
!! Test suite for the updatable QR factorization of [[hompack_qr_factorization]].

   use hompack_kinds, only: dp, zero, one
   use hompack_status_codes, only: HOMPACK_NONE, HOMPACK_RANK_LOSS
   use hompack_qr_factorization, only: qr_factorization
   use test_assertions
   implicit none

   integer, parameter :: sizes(3) = [1, 2, 6]
   real(dp), parameter :: tol = 1.0e-12_dp

   integer :: i

   do i = 1, size(sizes)
      call test_factorize_and_solve(sizes(i))
      call test_update(sizes(i))
      call test_broyden(sizes(i))
   end do
   call test_rank_loss()
   call test_broyden_skips()

   write (*, "(a)") "All QR tests passed."

contains

   pure function test_matrix(n) result(a)
      !! A well-conditioned, non-symmetric matrix.
      integer, intent(in) :: n
      real(dp) :: a(n, n)
      integer :: j, k

      do k = 1, n
         do j = 1, n
            a(j, k) = sin(real(3*j + 7*k + j*k, dp))
         end do
         a(k, k) = a(k, k) + n
      end do
   end function test_matrix

   pure function test_vector(n, seed) result(v)
      !! A vector with no zero elements.
      integer, intent(in) :: n, seed
      real(dp) :: v(n)
      integer :: j

      do j = 1, n
         v(j) = cos(real(seed*j + 1, dp))
      end do
   end function test_vector

   function factorization_of(a) result(qr)
      !! Factorize a matrix that is expected to have full rank.
      real(dp), intent(in) :: a(:, :)
      type(qr_factorization) :: qr
      integer :: stat, status

      call qr%alloc(size(a, 1), stat)
      call assert_integer_equal(stat, 0, "allocation")
      call qr%factorize(a, status)
      call assert_integer_equal(status, HOMPACK_NONE, "factorization status")
   end function factorization_of

   subroutine check_factors(qr, a, message)
      !! Verify that `Q` is orthogonal, `R` is triangular and their product is `a`.
      type(qr_factorization), intent(in) :: qr
      real(dp), intent(in) :: a(:, :)
      character(len=*), intent(in) :: message

      real(dp) :: identity(qr%n, qr%n)
      integer :: k

      identity = zero
      do k = 1, qr%n
         identity(k, k) = one
         call assert_true(all(qr%r(k + 1:, k) == zero), message//": R triangular")
      end do
      call assert_matrix_close(matmul(transpose(qr%q), qr%q), identity, &
                               message//": Q orthogonal")
      call assert_matrix_close(matmul(qr%q, qr%r), a, message//": QR = A")
   end subroutine check_factors

   subroutine assert_matrix_close(actual, expected, message)
      real(dp), intent(in) :: actual(:, :), expected(:, :)
      character(len=*), intent(in) :: message

      call assert_vector_close(reshape(actual, [size(actual)]), &
                               reshape(expected, [size(expected)]), tol, tol, message)
   end subroutine assert_matrix_close

   subroutine test_factorize_and_solve(n)
      integer, intent(in) :: n

      type(qr_factorization) :: qr
      real(dp) :: a(n, n), expected(n), x(n)
      integer :: status

      a = test_matrix(n)
      qr = factorization_of(a)
      call check_factors(qr, a, "factorize")

      expected = test_vector(n, 2)
      call qr%solve(matmul(a, expected), x, status)
      call assert_integer_equal(status, HOMPACK_NONE, "solve status")
      call assert_vector_close(x, expected, tol, tol, "solve")
   end subroutine test_factorize_and_solve

   subroutine test_update(n)
      !! The updated factors are those of `A + u v^T`, for dense and sparse `u`.
      integer, intent(in) :: n

      type(qr_factorization) :: qr
      real(dp) :: a(n, n), u(n), v(n)
      integer :: k

      a = test_matrix(n)
      qr = factorization_of(a)

      u = test_vector(n, 3)
      v = test_vector(n, 5)
      call qr%update(u, v)
      a = a + spread(u, 2, n)*spread(v, 1, n)
      call check_factors(qr, a, "dense update")

      ! Unit vectors exercise the rotations that are skipped
      do k = 1, n
         u = zero
         u(k) = one
         call qr%update(u, v)
         a(k, :) = a(k, :) + v
         call check_factors(qr, a, "unit update")
      end do
   end subroutine test_update

   subroutine test_broyden(n)
      !! The updated matrix satisfies the secant condition, and is unchanged on the
      !! orthogonal complement of the step.
      integer, intent(in) :: n

      type(qr_factorization) :: qr
      real(dp) :: a(n, n), a_new(n, n), s(n), f0(n), f1(n), w(n)

      a = test_matrix(n)
      qr = factorization_of(a)

      s = test_vector(n, 3)
      f0 = test_vector(n, 5)
      f1 = test_vector(n, 7)
      call qr%broyden(s, f0, f1)

      w = f1 - f0 - matmul(a, s)
      a_new = a + spread(w, 2, n)*spread(s, 1, n)/dot_product(s, s)
      call check_factors(qr, a_new, "Broyden update")
      call assert_vector_close(matmul(qr%q, matmul(qr%r, s)), f1 - f0, tol, tol, &
                               "secant condition")

      ! A step so small that s^T s underflows
      s = 1.0e-200_dp*s
      call qr%broyden(s, f0, f0 + matmul(a_new, s))
      call check_factors(qr, a_new, "tiny step")
   end subroutine test_broyden

   subroutine test_broyden_skips()
      !! A zero step, or a discrepancy at the roundoff level, changes nothing.
      integer, parameter :: n = 3

      type(qr_factorization) :: qr
      real(dp) :: a(n, n), s(n), f0(n), r(n, n), q(n, n)

      a = test_matrix(n)
      qr = factorization_of(a)
      q = qr%q
      r = qr%r
      f0 = test_vector(n, 5)

      s = zero
      call qr%broyden(s, f0, 2*f0)
      call assert_true(all(qr%q == q) .and. all(qr%r == r), "zero step")

      s = 1.0e-3_dp*test_vector(n, 3)
      call qr%broyden(s, f0, f0 + matmul(a, s))
      call assert_true(all(qr%q == q) .and. all(qr%r == r), "roundoff discrepancy")
   end subroutine test_broyden_skips

   subroutine test_rank_loss()
      !! Singular matrices are detected, including through the last diagonal element.
      integer, parameter :: n = 3

      type(qr_factorization) :: qr
      real(dp) :: a(n, n), x(n)
      integer :: stat, status, k

      call qr%alloc(n, stat)

      do k = 1, n
         a = zero
         a(1, 1) = one
         a(2, 2) = one
         a(3, 3) = one
         a(k, k) = zero

         call qr%factorize(a, status)
         call assert_integer_equal(status, HOMPACK_RANK_LOSS, "singular matrix")

         call qr%solve([one, one, one], x, status)
         call assert_integer_equal(status, HOMPACK_RANK_LOSS, "singular solve")
      end do
   end subroutine test_rank_loss

end program test_qr_factorization
