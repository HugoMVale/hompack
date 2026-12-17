module hompack_gmres
!! Iterative solution of sparse linear systems with the preconditioned GMRES method.

   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use, intrinsic :: iso_fortran_env, only: int64
   use hompack_kinds, only: dp, zero, one, eps64
   use hompack_sparse_matrix, only: csr_matrix
   use hompack_ilu, only: ilu_factorization
   use hompack_blas_interfaces, only: daxpy, ddot, dnrm2, dtrsv
   use hompack_lapack_interfaces, only: dlaic1, dlapy2, dlarfg
   implicit none
   private

   public :: new_gmres_solver

   integer, parameter, public :: GMRES_CONVERGED = 0
      !! The requested accuracy, or the best attainable one, was reached.
   integer, parameter, public :: GMRES_ITER_LIMIT = 1
      !! Too many iterations.
   integer, parameter, public :: GMRES_SINGULAR = 2
      !! The matrix, or its product with the preconditioner, is singular, or nearly so.
   integer, parameter, public :: GMRES_STAGNATED = 3
      !! The residual stopped decreasing.
   integer, parameter, public :: GMRES_NONFINITE = 4
      !! A non-finite value (NaN or Inf) was found.
   integer, parameter, public :: GMRES_MEMORY_ERROR = 5
      !! The Krylov basis could not be allocated.

   type, public :: gmres_solver
   !! GMRES method (Saad and Schultz, 1986), with right preconditioning and restarts.
   !!
   !! The Krylov basis is orthogonalized with Householder reflections, and its maximum
   !! dimension increases when the convergence is too slow. The conditioning of the
   !! least-squares problem is monitored, to detect singular matrices (Brown and Walker, 1997).
      integer :: restart = 0
         !! Dimension of the Krylov subspace at which the method restarts.
      integer :: restart_max = 0
         !! Largest dimension to which `restart` can be increased during a solution.
      integer :: max_iterations = 0
         !! Maximum number of iterations of a solution.
      integer, private :: n = 0
         !! Number of equations.
      real(dp), allocatable, private :: basis(:, :)
         !! Vectors that define the reflections. Columns are added when needed.
      real(dp), allocatable, private :: tau(:)
         !! Scalar factors of the reflections.
      real(dp), allocatable, private :: r(:, :)
         !! Triangular factor of the least-squares problem.
      real(dp), allocatable, private :: c(:), s(:)
         !! Givens rotations of the least-squares problem.
      real(dp), allocatable, private :: w(:)
         !! Right-hand side, and then solution, of the least-squares problem.
      real(dp), allocatable, private :: v_max(:), v_min(:)
         !! Approximate singular vectors of `r`.
      real(dp), allocatable, private :: t(:), u(:)
         !! Work vectors of size `n`.
   contains
      procedure :: solve => gmres_solver_solve
      procedure, private :: reserve => gmres_solver_reserve
   end type gmres_solver

contains

   pure subroutine new_gmres_solver(solver, n, stat, restart)
   !! Create a solver of systems with `n` equations.
      type(gmres_solver), intent(out) :: solver
         !! Solver.
      integer, intent(in) :: n
         !! Number of equations.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.
      integer, intent(in), optional :: restart
         !! Dimension of the Krylov subspace at which the method restarts. Default: 50.

      solver%n = n
      solver%restart = 50
      if (present(restart)) solver%restart = restart
      solver%restart = max(1, min(solver%restart, n))
      solver%restart_max = min(max(200, int(sqrt(real(n, dp))), solver%restart), n)
      solver%max_iterations = int(min(15_int64*n, int(huge(n), int64)))

      associate (k => solver%restart_max)
         allocate (solver%tau(k + 1), solver%r(k, k), solver%c(k), solver%s(k), &
                   solver%w(k + 1), solver%v_max(k), solver%v_min(k), solver%t(n), &
                   solver%u(n), stat=stat)
      end associate
      if (stat == 0) call solver%reserve(solver%restart, stat)

   end subroutine new_gmres_solver

   pure subroutine gmres_solver_reserve(self, k, stat)
   !! Make room for a Krylov subspace of dimension `k`, keeping the current basis.
      class(gmres_solver), intent(inout) :: self
      integer, intent(in) :: k
         !! Dimension.
      integer, intent(out) :: stat
         !! Allocation status: zero on success.

      real(dp), allocatable :: basis(:, :)
      integer :: ncol

      stat = 0
      ncol = 0
      if (allocated(self%basis)) ncol = size(self%basis, 2)
      if (ncol >= k + 1) return

      allocate (basis(self%n, min(max(k, 2*ncol), self%restart_max) + 1), stat=stat)
      if (stat /= 0) return
      if (ncol > 0) basis(:, 1:ncol) = self%basis
      call move_alloc(basis, self%basis)

   end subroutine gmres_solver_reserve

   subroutine gmres_solver_solve(self, matrix, preconditioner, b, x, iterations, status, &
                                 reduction, max_iterations)
   !! Solve `A*x = b`.
   !!
   !! The aim is to reduce the residual to about 10 units of roundoff, relative to the largest
   !! of `b` and the initial residual, or to the rounding error of `A*x`, if that is larger. If
   !! the residual stops decreasing before that, a somewhat larger one is also accepted.
      class(gmres_solver), intent(inout) :: self
      type(csr_matrix), intent(in) :: matrix
         !! Matrix `A`.
      type(ilu_factorization), intent(in) :: preconditioner
         !! Incomplete factorization of `A`.
      real(dp), intent(in), contiguous :: b(:)
         !! Right-hand side. `Shape: (n)`.
      real(dp), intent(inout), contiguous :: x(:)
         !! On input, an approximate solution. On output, the solution, or the best
         !! approximation found. `Shape: (n)`.
      integer, intent(out) :: iterations
         !! Number of iterations, each with one product with `A`.
      integer, intent(out) :: status
         !! `GMRES_CONVERGED` or one of the error codes `GMRES_*`.
      real(dp), intent(in), optional :: reduction
         !! Largest acceptable ratio of the norms of the residual and of `b`, if the solution
         !! does not need to be accurate to rounding level.
      integer, intent(in), optional :: max_iterations
         !! Maximum number of iterations, if lower than the one of the solver.

      integer, parameter :: increment = 4
      real(dp), parameter :: cond_max = one/(50*eps64)

      real(dp) :: anorm, rtol, scale, tol, tol_loose, rnorm, rnorm_old, &
                  sigma_max, sigma_min
      integer :: i, k, limit, restart, stat
      logical :: singular

      iterations = 0
      restart = self%restart
      limit = self%max_iterations
      if (present(max_iterations)) limit = min(limit, max_iterations)

      associate (n => self%n)

         call residual(rnorm)
         scale = max(rnorm, dnrm2(n, b, 1))
         rtol = max(10.0_dp, 1.01_dp*real(size(matrix%values), dp)/n)*eps64
         if (present(reduction)) rtol = max(rtol, reduction)
         tol_loose = max(rtol, 100*eps64)**(2.0_dp/3.0_dp)*scale
         anorm = zero
         do i = 1, n
            associate (first => matrix%row_ptr(i), last => matrix%row_ptr(i + 1) - 1)
               anorm = max(anorm, sum(abs(matrix%values(first:last))))
            end associate
         end do
         tol = tolerance()

         cycles: do

            if (.not. ieee_is_finite(rnorm)) then
               status = GMRES_NONFINITE
               return
            else if (rnorm <= tol) then
               status = GMRES_CONVERGED
               return
            else if (iterations >= limit) then
               status = GMRES_ITER_LIMIT
               return
            end if

            rnorm_old = rnorm
            singular = .false.
            self%basis(:, 1) = self%t
            call new_reflection(1, self%w(1))

            k = 0
            arnoldi: do
               k = k + 1
               iterations = iterations + 1
               call add_column(k)
               if (.not. all(ieee_is_finite(self%r(1:k, k)))) then
                  status = GMRES_NONFINITE
                  return
               end if
               call update_condition(k)
               if (sigma_max >= sigma_min*cond_max) then
                  ! Leave out the column that makes the problem singular
                  singular = .true.
                  k = k - 1
                  exit arnoldi
               end if

               self%w(k + 1) = -self%s(k)*self%w(k)
               self%w(k) = self%c(k)*self%w(k)
               rnorm = abs(self%w(k + 1))
               if (rnorm <= tol .or. iterations >= limit .or. k == n) exit arnoldi

               if (k == restart) then
                  ! Continue this cycle if restarting would take too many iterations
                  if (restart == self%restart_max) exit arnoldi
                  if (iterations_left(k, rnorm) < 40.0_dp*(limit - iterations)) exit arnoldi
                  restart = min(restart + increment, self%restart_max)
                  call self%reserve(restart, stat)
                  if (stat /= 0) then
                     status = GMRES_MEMORY_ERROR
                     return
                  end if
               end if
            end do arnoldi

            call add_correction(k)
            call residual(rnorm)
            tol = tolerance()

            if (rnorm <= tol .or. .not. ieee_is_finite(rnorm)) then
               cycle cycles
            else if (singular .or. rnorm >= rnorm_old) then
               ! The residual cannot be reduced further
               if (rnorm <= tol_loose) then
                  status = GMRES_CONVERGED
               else if (singular) then
                  status = GMRES_SINGULAR
               else
                  status = GMRES_STAGNATED
               end if
               return
            else if (iterations_left(k, rnorm) >= 70.0_dp*(limit - iterations)) then
               if (restart < self%restart_max) then
                  restart = min(restart + increment, self%restart_max)
                  call self%reserve(restart, stat)
                  if (stat /= 0) then
                     status = GMRES_MEMORY_ERROR
                     return
                  end if
               else if (iterations_left(k, rnorm) >= 1.0e3_dp*(limit - iterations)) then
                  status = merge(GMRES_CONVERGED, GMRES_STAGNATED, rnorm <= tol_loose)
                  return
               end if
            end if

         end do cycles

      end associate

   contains

      pure real(dp) function tolerance()
      !! Residual at which the solution is accepted. Without the upper limit, the huge
      !! solutions of nearly singular systems would be accepted as well.
         tolerance = min(max(rtol*scale, eps64*anorm*dnrm2(self%n, x, 1)), tol_loose)
      end function tolerance

      subroutine residual(norm)
      !! Compute the residual in `t`, and its norm.
         real(dp), intent(out) :: norm

         call matrix%multiply(x, self%t)
         self%t = b - self%t
         norm = dnrm2(self%n, self%t, 1)
      end subroutine residual

      pure real(dp) function iterations_left(k, norm)
      !! Iterations needed to reach `tol`, if each cycle of `k` iterations reduces the residual
      !! as much as the present one, from `rnorm_old` to `norm`.
         integer, intent(in) :: k
         real(dp), intent(in) :: norm

         iterations_left = k*log(tol/norm)/log(norm/((one + 10*eps64)*rnorm_old))
         if (iterations_left < zero) iterations_left = huge(one)
      end function iterations_left

      subroutine new_reflection(k, beta)
      !! Replace column `k` of the basis by the reflection that zeroes its elements after `k`.
         integer, intent(in) :: k
         real(dp), intent(out) :: beta
            !! Value of element `k` after the reflection.

         beta = self%basis(k, k)
         call dlarfg(self%n - k + 1, beta, self%basis(min(k + 1, self%n):, k), 1, self%tau(k))
         self%basis(k, k) = one
      end subroutine new_reflection

      subroutine reflect(k, z)
      !! Apply reflection `k` to `z`.
         integer, intent(in) :: k
         real(dp), intent(inout), contiguous :: z(:)

         integer :: m

         m = self%n - k + 1
         call daxpy(m, -self%tau(k)*ddot(m, self%basis(k:, k), 1, z(k:), 1), &
                    self%basis(k:, k), 1, z(k:), 1)
      end subroutine reflect

      subroutine add_column(k)
      !! Add the basis vector `k+1` and the column `k` of the least-squares problem.
         integer, intent(in) :: k

         real(dp) :: temp, below
         integer :: i

         associate (t => self%t, c => self%c, s => self%s)

            ! Basis vector `k`, multiplied by the preconditioned matrix
            t = zero
            t(k) = one
            do i = k, 1, -1
               call reflect(i, t)
            end do
            call preconditioner%solve(matrix, t)
            call matrix%multiply(t, self%u)
            t = self%u

            do i = 1, k
               call reflect(i, t)
            end do
            below = zero
            if (k < self%n) then
               self%basis(k + 1:, k + 1) = t(k + 1:)
               call new_reflection(k + 1, below)
            end if

            do i = 1, k - 1
               temp = t(i)
               t(i) = c(i)*temp + s(i)*t(i + 1)
               t(i + 1) = -s(i)*temp + c(i)*t(i + 1)
            end do
            c(k) = one
            s(k) = zero
            if (.not. abs(below) <= zero) then
               temp = dlapy2(t(k), below)
               c(k) = t(k)/temp
               s(k) = below/temp
               t(k) = temp
            end if
            self%r(1:k, k) = t(1:k)

         end associate
      end subroutine add_column

      subroutine update_condition(k)
      !! Update the estimates of the extreme singular values of `r`.
         integer, intent(in) :: k

         real(dp) :: sigma, sn, cs

         associate (r => self%r, v_max => self%v_max, v_min => self%v_min)
            if (k == 1) then
               sigma_max = abs(r(1, 1))
               sigma_min = sigma_max
               v_max(1) = one
               v_min(1) = one
            else
               call dlaic1(1, k - 1, v_max, sigma_max, r(:, k), r(k, k), sigma, sn, cs)
               sigma_max = sigma
               v_max(1:k - 1) = sn*v_max(1:k - 1)
               v_max(k) = cs
               call dlaic1(2, k - 1, v_min, sigma_min, r(:, k), r(k, k), sigma, sn, cs)
               sigma_min = sigma
               v_min(1:k - 1) = sn*v_min(1:k - 1)
               v_min(k) = cs
            end if
         end associate
      end subroutine update_condition

      subroutine add_correction(k)
      !! Add to `x` the correction that minimizes the residual over the Krylov subspace.
         integer, intent(in) :: k

         integer :: i

         if (k == 0) return
         call dtrsv("U", "N", "N", k, self%r, size(self%r, 1), self%w, 1)
         self%t = zero
         self%t(1:k) = self%w(1:k)
         do i = k, 1, -1
            call reflect(i, self%t)
         end do
         call preconditioner%solve(matrix, self%t)
         x = x + self%t
      end subroutine add_correction

   end subroutine gmres_solver_solve

end module hompack_gmres
