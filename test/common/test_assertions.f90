module test_assertions

   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use hompack_kinds, only: dp
   implicit none
   private

   public :: assert_true
   public :: assert_integer_equal
   public :: assert_real_close
   public :: assert_vector_close
   public :: assert_vector_norm_close

contains

   subroutine assert_true(condition, message)
   !! Stop the test with a readable message when a condition is false.
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (.not. condition) error stop "Assertion failed: "//trim(message)
   end subroutine assert_true

   subroutine assert_integer_equal(actual, expected, message)
   !! Stop the test unless two integer values are equal.
      integer, intent(in) :: actual
      integer, intent(in) :: expected
      character(len=*), intent(in) :: message

      character(len=512) :: detail

      if (actual /= expected) then
         write (detail, "(a,': expected ',i0,', got ',i0)") &
            trim(message), expected, actual
         error stop trim(detail)
      end if
   end subroutine assert_integer_equal

   subroutine assert_real_close(actual, expected, atol, rtol, message)
   !! Stop the test unless a finite real value satisfies mixed tolerances.
      real(dp), intent(in) :: actual
      real(dp), intent(in) :: expected
      real(dp), intent(in) :: atol
      real(dp), intent(in) :: rtol
      character(len=*), intent(in) :: message

      character(len=512) :: detail

      if (.not. ieee_is_finite(actual) .or. &
          abs(actual - expected) > atol + rtol*abs(expected)) then
         write (detail, "(a,': expected ',es18.10,', got ',es18.10)") &
            trim(message), expected, actual
         error stop trim(detail)
      end if
   end subroutine assert_real_close

   subroutine assert_vector_close(actual, expected, atol, rtol, message)
   !! Stop the test unless two vectors have matching finite components.
      real(dp), intent(in) :: actual(:)
      real(dp), intent(in) :: expected(:)
      real(dp), intent(in) :: atol
      real(dp), intent(in) :: rtol
      character(len=*), intent(in) :: message

      integer :: i
      character(len=512) :: detail

      if (size(actual) /= size(expected)) then
         write (detail, "(a,': expected length ',i0,', got ',i0)") &
            trim(message), size(expected), size(actual)
         error stop trim(detail)
      end if

      do i = 1, size(expected)
         if (.not. ieee_is_finite(actual(i)) .or. &
             abs(actual(i) - expected(i)) > atol + rtol*abs(expected(i))) then
            write (detail, "(a,': component ',i0,' expected ',es18.10,', got ',es18.10)") &
               trim(message), i, expected(i), actual(i)
            error stop trim(detail)
         end if
      end do
   end subroutine assert_vector_close

   subroutine assert_vector_norm_close(actual, expected_norm, atol, rtol, message)
   !! Stop the test unless a vector norm matches its expected value.
      real(dp), intent(in) :: actual(:)
      real(dp), intent(in) :: expected_norm
      real(dp), intent(in) :: atol
      real(dp), intent(in) :: rtol
      character(len=*), intent(in) :: message

      call assert_real_close(norm2(actual), expected_norm, atol, rtol, message)
   end subroutine assert_vector_norm_close

end module test_assertions
