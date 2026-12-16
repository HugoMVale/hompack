!! Generator of the reference data in `test/common/test_sparse_problems.f90`: it solves the
!! problems of that module with the untouched original code, in sparse row format (`MODE = 2`).
!!
!! Not part of the build. To run it, from the root of the repository:
!!
!!    gfortran -std=legacy -w -O2 -J<tmp> -o <tmp>/reference \
!!       original/src/HOMPACK90.f legacy/test/reference_sparse.f90 original/src/LAPACK.f
!!    <tmp>/reference

module reference_problem
   implicit none
   integer, parameter :: dp = selected_real_kind(13)
   logical :: fold = .false.
      !! Whether the external routines evaluate the fold problem, or the 8-equation one.
   real(dp) :: fold_a(2) = 0
      !! Coefficients of the fold problem, for `rhoa`.
end module reference_problem

program reference_sparse
   use reference_problem
   implicit none

   integer, parameter :: ZERO_FIND = -1, CURVE_TRACK = -2

   write (*, "(a)") "8-equation problem, zero finding"
   call run(8, ZERO_FIND, spread(0.5_dp, 1, 8), spread(0.5_dp, 1, 8), 0.5e-4_dp, 1e-12_dp)
   write (*, "(/,a)") "8-equation problem, curve tracking"
   call run(8, CURVE_TRACK, spread(0.5_dp, 1, 8), spread(0.5_dp, 1, 8), 0.5e-4_dp, 1e-12_dp)
   fold = .true.
   write (*, "(/,a)") "Fold problem, mu = 9 (no folds), n = 100"
   call run(100, CURVE_TRACK, spread(0.0_dp, 1, 100), [9.0_dp, 0.2_dp], 1e-5_dp, 1e-10_dp)
   write (*, "(/,a)") "Fold problem, mu = 12 (two folds), n = 100"
   call run(100, CURVE_TRACK, spread(0.0_dp, 1, 100), [12.0_dp, 0.2_dp], 1e-5_dp, 1e-10_dp)

contains

   subroutine run(n, problem_type, x0, a0, arctol, anstol)
      use hompack90, only: fixpds, fixpns, fixpqs
      integer, intent(in) :: n, problem_type
      real(dp), intent(in) :: x0(n), a0(:), arctol, anstol

      character(len=2), parameter :: names(3) = ["ds", "ns", "qs"]
      real(dp) :: y(n + 1), arcre, arcae, ansre, ansae, arclen, sspar(8)
      real(dp), allocatable :: a(:)
      integer :: method, iflag, nfe, m, lenqr

      if (fold) then
         m = nint(sqrt(real(n, dp)))
         lenqr = 6*n - 4*m
      else
         lenqr = merge(36, 28, problem_type == CURVE_TRACK)
      end if

      if (fold) fold_a = a0

      do method = 1, 3
         a = a0
         y = [x0, 0.0_dp]
         arcre = arctol
         arcae = arctol
         ansre = anstol
         ansae = anstol
         sspar = 0
         iflag = problem_type
         select case (method)
         case (1)
            call fixpds(n, y, iflag, arcre, ansre, 0, a, size(a), nfe, arclen, 2, lenqr)
         case (2)
            call fixpns(n, y, iflag, arcre, arcae, ansre, ansae, 0, a, nfe, arclen, 2, lenqr, sspar)
         case (3)
            call fixpqs(n, y, iflag, arcre, arcae, ansre, ansae, 0, a, nfe, arclen, 2, lenqr, sspar(1:4))
         end select
         write (*, "(a,': iflag =',i2,', njev =',i5,', arc length =',es23.15,', lambda =',es23.15)") &
            names(method), iflag, nfe, arclen, y(n + 1)
         if (fold) then
            write (*, "('   max(x) =',es23.15,', norm2(x) =',es23.15)") maxval(y(1:n)), norm2(y(1:n))
         else
            write (*, "(4es24.15)") y(1:n)
         end if
      end do
   end subroutine run

end program reference_sparse

subroutine f(x, v)
   use reference_problem
   implicit none
   real(dp), intent(in) :: x(:)
   real(dp), intent(out) :: v(:)

   v(1) = x(1)**3 + 6*x(2)*x(3) - 1 + 2*x(1)
   v(2) = 6*x(1)*x(3) + x(2)**4*x(5) - 1 + 3*x(2)
   v(3) = 6*x(1)*x(2) + x(3)*x(5) - 1 + 4*x(3)
   v(4) = x(4)**3*x(8) - 1 + 2*x(4)
   v(5) = x(2)**5/5 + x(3)**2/2 + x(8)*x(5) - 1 + 3*x(5)
   v(6) = x(6)*x(8) - 1 + 4*x(6)
   v(7) = x(7)**2*x(8)**3 - 1 + 2*x(7)
   v(8) = x(4)**4/4 + x(5)**2/2 + x(6)**2/2 + x(7)**3*x(8)**2 - 1 + 3*x(8)
end subroutine f

subroutine fjacs(x)
   !! Structural zeros are stored on rows 4 and 5, as in the original driver.
   use reference_problem
   use hompack90_global, only: qrsparse, rowpos, colpos
   implicit none
   real(dp), intent(in) :: x(:)

   rowpos(1:9) = [1, 4, 8, 12, 15, 20, 22, 24, 29]
   colpos = [1, 2, 3, 1, 2, 3, 5, 1, 2, 3, 5, 4, 5, 8, 2, 3, 4, 5, 8, 6, 8, 7, 8, 4, 5, 6, 7, 8]
   qrsparse = [3*x(1)**2 + 2, 6*x(3), 6*x(2), &
               6*x(3), 4*x(2)**3*x(5) + 3, 6*x(1), x(2)**4, &
               6*x(2), 6*x(1), x(5) + 4, x(3), &
               3*x(4)**2*x(8) + 2, 0.0_dp, x(4)**3, &
               x(2)**4, x(3), 0.0_dp, x(8) + 3, x(5), &
               x(8) + 4, x(6), &
               2*x(7)*x(8)**3 + 2, 3*x(7)**2*x(8)**2, &
               x(4)**3, x(5), x(6), 3*x(7)**2*x(8)**2, 2*x(7)**3*x(8) + 3]
end subroutine fjacs

subroutine rho(a, lambda, x, v)
   use reference_problem
   use homotopy, only: f
   implicit none
   real(dp), intent(in) :: a(:), x(:)
   real(dp), intent(in out) :: lambda
   real(dp), intent(out) :: v(:)
   integer :: m, n, k

   if (.not. fold) then
      call f(x, v)
      v = lambda*v + (1 - lambda)*(x - a)
      return
   end if
   n = size(x)
   m = nint(sqrt(real(n, dp)))
   v = 4*x - lambda*a(1)/(m + 1)**2*exp(x/(1 + a(2)*x))
   do k = 1, n
      if (mod(k - 1, m) > 0) v(k) = v(k) - x(k - 1)
      if (mod(k, m) > 0) v(k) = v(k) - x(k + 1)
      if (k > m) v(k) = v(k) - x(k - m)
      if (k <= n - m) v(k) = v(k) - x(k + m)
   end do
end subroutine rho

subroutine rhoa(a, lambda, x)
   !! Only used by `FIXPDS`. For the fold problem, `a` holds coefficients that stay fixed; the
   !! argument is `intent(out)` in the interface, so they are set again.
   use reference_problem
   use homotopy, only: f
   implicit none
   real(dp), intent(out) :: a(:)
   real(dp), intent(in) :: lambda, x(:)

   if (fold) then
      a = fold_a
      return
   end if
   call f(x, a)
   a = lambda*a/(1 - lambda) + x
end subroutine rhoa

subroutine rhojs(a, lambda, x)
   use reference_problem
   use hompack90_global, only: qrsparse, rowpos, colpos
   use homotopy, only: f
   implicit none
   real(dp), intent(in) :: a(:), lambda, x(:)
   real(dp) :: v(8), c
   integer :: k, m, n, p

   n = size(x)
   p = 0
   if (fold) then
      m = nint(sqrt(real(n, dp)))
      c = a(1)/(m + 1)**2
      do k = 1, n
         rowpos(k) = p + 1
         if (k > m) call put(k - m, -1.0_dp)
         if (mod(k - 1, m) > 0) call put(k - 1, -1.0_dp)
         call put(k, 4 - lambda*c*exp(x(k)/(1 + a(2)*x(k)))/(1 + a(2)*x(k))**2)
         if (mod(k, m) > 0) call put(k + 1, -1.0_dp)
         if (k <= n - m) call put(k + m, -1.0_dp)
         call put(n + 1, -c*exp(x(k)/(1 + a(2)*x(k))))
      end do
   else
      call f(x, v)
      v = v - x + a
      call put_row(1, [1, 2, 3], [3*x(1)**2 + 2, 6*x(3), 6*x(2)])
      call put_row(2, [1, 2, 3, 5], [6*x(3), 4*x(2)**3*x(5) + 3, 6*x(1), x(2)**4])
      call put_row(3, [1, 2, 3, 5], [6*x(2), 6*x(1), x(5) + 4, x(3)])
      call put_row(4, [4, 5, 8], [3*x(4)**2*x(8) + 2, 0.0_dp, x(4)**3])
      call put_row(5, [2, 3, 4, 5, 8], [x(2)**4, x(3), 0.0_dp, x(8) + 3, x(5)])
      call put_row(6, [6, 8], [x(8) + 4, x(6)])
      call put_row(7, [7, 8], [2*x(7)*x(8)**3 + 2, 3*x(7)**2*x(8)**2])
      call put_row(8, [4, 5, 6, 7, 8], [x(4)**3, x(5), x(6), 3*x(7)**2*x(8)**2, 2*x(7)**3*x(8) + 3])
   end if

contains

   subroutine put(column, value)
      integer, intent(in) :: column
      real(dp), intent(in) :: value
      p = p + 1
      colpos(p) = column
      qrsparse(p) = value
   end subroutine put

   subroutine put_row(row, columns, values)
      integer, intent(in) :: row, columns(:)
      real(dp), intent(in) :: values(:)
      integer :: j
      rowpos(row) = p + 1
      do j = 1, size(columns)
         call put(columns(j), lambda*values(j) + merge(1 - lambda, 0.0_dp, columns(j) == row))
      end do
      call put(n + 1, v(row))
   end subroutine put_row

end subroutine rhojs

! Not used; required by the linker.

subroutine fjac(x, v, k)
   use reference_problem
   implicit none
   real(dp), intent(in) :: x(:)
   real(dp), intent(out) :: v(:)
   integer, intent(in) :: k
   error stop "Not implemented"
end subroutine fjac

subroutine rhojac(a, lambda, x, v, k)
   use reference_problem
   implicit none
   real(dp), intent(in) :: a(:), x(:)
   real(dp), intent(in out) :: lambda
   real(dp), intent(out) :: v(:)
   integer, intent(in) :: k
   error stop "Not implemented"
end subroutine rhojac
