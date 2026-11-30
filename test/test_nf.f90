module test_f_mod
!! Module to hold the user-supplied function and Jacobian evaluation subroutines

   use iso_c_binding, only: c_ptr
   use hompack_kinds, only: dp
   implicit none

contains

   subroutine f(x, v, data)

      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      type(c_ptr), value :: data
      integer:: n

      n = size(x)
      v(1) = product(x) - 1.0_dp
      v(2:n) = sum(x) - real(n + 1, kind=dp) + x(2:n)

   end subroutine f

   subroutine fjac(x, v, k, data)

      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: v(:)
      integer, intent(in) :: k
      type(c_ptr), value :: data

      integer :: j, n
      real(dp) :: prod

      n = size(x)
      prod = 1d0
      do j = 1, k - 1
         prod = prod*x(j)
      end do
      do j = k + 1, n
         prod = prod*x(j)
      end do
      v(1) = prod
      v(2:n) = 1.0_dp
      if (k .gt. 1) v(k) = v(k) + 1.0_dp

   end subroutine fjac

end module test_f_mod

program test_nf
!! Main program to test `fixpqf`, `fixpnf`, `fixpdf`
!!
!! Brown's function, zero finding.
!!
!! The output from this routine should be as follows, with the execution times
!! corresponding to a DEC AXP 3000/600.
!!
!! ```
!!       TESTING FIXPQF
!!
!! LAMBDA = 1.00000000  FLAG = 1       6 JACOBIAN EVALUATIONS
!! EXECUTION TIME(SECS) =     0.106    ARCLEN =     2.693
!!   1.00000000E+00  1.00000000E+00  1.00000000E+00  1.00000000E+00
!!   1.00000000E+00
!!
!!
!!       TESTING FIXPNF
!!
!! LAMBDA = 1.00000000  FLAG = 1      19 JACOBIAN EVALUATIONS
!! EXECUTION TIME(SECS) =     0.005    ARCLEN =     2.676
!!   1.00000000E+00  1.00000000E+00  1.00000000E+00  1.00000000E+00
!!   1.00000000E+00
!!
!!
!!       TESTING FIXPDF
!!
!! LAMBDA = 1.00000000  FLAG = 1      71 JACOBIAN EVALUATIONS
!! EXECUTION TIME(SECS) =     0.016    ARCLEN =     2.712
!!   1.00000000E+00  1.00000000E+00  1.00000000E+00  1.00000000E+00
!!   1.00000000E+00
!!
!!
!!       TESTING STEPNX AND ROOTNX
!!
!! LAMBDA = 1.00000000  FLAG = -1      80 JACOBIAN EVALUATIONS
!! EXECUTION TIME(SECS) =     0.020    ARCLEN =     2.711
!!   1.00000000E+00  1.00000000E+00  1.00000000E+00  1.00000000E+00
!!   1.00000000E+00
!! ```

   use hompack_kinds, only: dp
   !use hompack_df, only: fixpdf
   !use hompack_qf, only: fixpqf
   use hompack_nf, only: fixpnf, nf_result, nf_config, nf_solver
   use hompack_core, only: hompack_f_callbacks, hompack_status, problem_zero_find
   use test_f_mod, only: f, fjac
   implicit none

   integer, parameter :: n = 5, ndima = 5
   real(dp) :: a(n), ansae, ansre, arcae, arcre, arclen, dtime, sspar(8), y(n + 1), x(n)
   integer :: iflag, ii, j, nfe, np1, timenew(8), timeold(8), trace
   character(len=6) :: name
   type(hompack_f_callbacks) :: callbacks
   type(nf_config) :: config
   type(nf_result) :: result
   type(nf_solver) :: solver
   type(hompack_status) :: status

   ! TEST EACH OF THE THREE ALGORITHMS
   do ii = 1, 3

      ! DEFINE ARGUMENTS FOR CALL TO HOMPACK PROCEDURE
      np1 = n + 1
      arcre = 0.5d-4
      arcae = 0.5d-4
      ansre = 1.0d-10
      ansae = 1.0d-10
      trace = 0
      sspar = 0d0
      iflag = -1
      y(2:np1) = 0d0
      x = y(2:np1)

      config%arcre = arcre
      config%arcae = arcae
      config%ansre = ansre
      config%ansae = ansae
      config%lunit = trace
      config%sspar = sspar

      ! GET CURRENT DATE AND TIME
      call date_and_time(values=timeold)

      ! CALL TO HOMPACK ROUTINE
      if (ii .eq. 1) then

         name = 'FIXPQF'
         !call fixpqf(n, y, iflag, arcre, arcae, ansre, ansae, trace, a, sspar, nfe, arclen)

      else if (ii .eq. 2) then

         name = 'FIXPNF'

         callbacks%f => f
         callbacks%fjac => fjac

         status = solver%initialize(problem_zero_find, callbacks, n, config=config)

         if (.not. status%ok()) then
            error stop status%message
         end if

         result = solver%solve(x)

         iflag = result%status%code
         nfe = result%nfe
         arclen = result%arc_length
         y = [result%lambda, result%x]

         !call state%alloc(n, size(a))
         !call fixpnf(state, callbacks, n, x, iflag, config)
         !nfe = state%nfe
         !arclen = state%s
         !y = state%y

      else

         name = 'FIXPDF'
         ! call fixpdf(n, y, iflag, arcre, ansre, trace, a, ndima, nfe, arclen)

      end if

      ! CALCULATE EXECUTION TIME
      call date_and_time(values=timenew)

      if (timenew(8) .lt. timeold(8)) then
         timenew(8) = timenew(8) + 1000
         timenew(7) = timenew(7) - 1
      end if

      if (timenew(7) .lt. timeold(7)) then
         timenew(7) = timenew(7) + 60
         timenew(6) = timenew(6) - 1
      end if

      if (timenew(6) .lt. timeold(6)) then
         timenew(6) = timenew(6) + 60
         timenew(5) = timenew(5) - 1
      end if

      if (timenew(5) .lt. timeold(5)) timenew(5) = timenew(5) + 24

      dtime = dot_product(timenew(5:8) - timeold(5:8), (/3600000, 60000, 1000, 1/))

      write (6, 45) name
45    format(//, 7x, 'TESTING', 1x, a6)
      write (6, 50) y(1), iflag, nfe, dtime, arclen, (y(j), j=2, np1)
50    format(/' LAMBDA =', f11.8, '  FLAG =', i2, i8, ' JACOBIAN ', &
              'EVALUATIONS', /, 1x, 'EXECUTION TIME(MILIS) =', e10.2, 4x, &
              'ARCLEN =', f10.3/(1x, 4es16.8))
   end do

end program test_nf
