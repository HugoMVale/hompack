module test_status_assertions
!! Assertions on the status returned by the solvers.

   use hompack_status_codes, only: hompack_status, HOMPACK_SUCCESS, HOMPACK_INPUT_ERROR
   use test_assertions, only: assert_true, assert_integer_equal
   implicit none
   private

   public :: assert_status
   public :: assert_input_error

contains

   subroutine assert_status(status, expected_code, expected_source, message)
      !! Validate the code, source, ok flag, and diagnostic of a status.
      type(hompack_status), intent(in) :: status
      integer, intent(in) :: expected_code
      character(len=*), intent(in) :: expected_source
      character(len=*), intent(in) :: message

      call assert_integer_equal(status%code, expected_code, trim(message)//" status code")
      call assert_true(trim(status%source) == expected_source, &
                       trim(message)//" status source")
      call assert_true(status%ok() .eqv. (expected_code == HOMPACK_SUCCESS), &
                       trim(message)//" status ok()")
      call assert_true(len_trim(status%message()) > 0, trim(message)//" status message")
      call assert_true(index(status%message(), trim(expected_source)) > 0, &
                       trim(message)//" message source")
   end subroutine assert_status

   subroutine assert_input_error(status, expected_source, detail, message)
      !! Validate an input error and its detailed diagnostic.
      type(hompack_status), intent(in) :: status
      character(len=*), intent(in) :: expected_source
      character(len=*), intent(in) :: detail
      character(len=*), intent(in) :: message

      call assert_status(status, HOMPACK_INPUT_ERROR, expected_source, message)
      call assert_true(index(status%message(), "Invalid input parameters.") > 0, &
                       trim(message)//" generic diagnostic")
      if (len_trim(detail) > 0) then
         call assert_true(index(status%text, trim(detail)) > 0, &
                          trim(message)//" detailed diagnostic")
      end if
   end subroutine assert_input_error

end module test_status_assertions
