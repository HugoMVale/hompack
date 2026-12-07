module hompack_io
!! C API utilities for C-string handling.

   use iso_c_binding, only: c_char, c_null_char
   implicit none
   private

   public :: copy_string_fortran_to_c

contains

   subroutine copy_string_fortran_to_c(source, destination)
   !! Copy a Fortran character string to a C-compatible, null-terminated character array.

      character(len=*), intent(in) :: source
         !! Source Fortran character string.
      character(kind=c_char), intent(out) :: destination(:)
         !! Destination character array.

      integer :: i, length

      length = min(len_trim(source), size(destination) - 1)

      do i = 1, length
         destination(i) = source(i:i)
      end do

      destination(length + 1:size(destination)) = c_null_char

   end subroutine copy_string_fortran_to_c

end module hompack_io
