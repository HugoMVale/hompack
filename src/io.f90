module io
!! C API utilities for file I/O and C-string handling.

   use iso_c_binding, only: c_char, c_f_pointer, c_int, c_null_char, c_ptr
   implicit none
   private

   public :: open_file, close_file, copy_string_fortran_to_c, copy_string_c_to_fortran

   interface
      integer(c_int) function strlen(string) bind(C)
      !! Length of a C-string.
         import :: c_int, c_ptr
         type(c_ptr), intent(in), value :: string
      end function
   end interface

contains

   subroutine open_file(filename_cptr, lun, ierr) bind(C)
   !! Open a new file associated with a specified logical unit number.

      type(c_ptr), intent(in), value :: filename_cptr
         !! C-string containing the file name.
      integer(c_int), intent(inout) :: lun
         !! Logical unit number. If `lun > 0`, the user-supplied logical unit number is used.
         !! Otherwise, a new logical unit number is assigned.
      integer(c_int), intent(out) :: ierr
         !! Error code returned by `iostat`.

      character(kind=c_char), pointer :: filename_fptr(:)
      character(len=:), allocatable :: filename
      character(len=256) :: errmsg
      integer :: length

      length = strlen(filename_cptr)
      allocate (filename_fptr(length))
      call c_f_pointer(cptr=filename_cptr, fptr=filename_fptr, shape=[length])

      allocate (character(len=length) :: filename)
      call copy_string_c_to_fortran(filename_fptr, filename)

      if (lun > 0) then
         open (file=filename, unit=lun, status='replace', iostat=ierr, iomsg=errmsg)
      else
         open (file=filename, newunit=lun, status='replace', iostat=ierr, iomsg=errmsg)
      end if

      if (ierr /= 0) then
         print *, "I/O error: ", trim(errmsg)
      end if

   end subroutine open_file

   subroutine close_file(lun, ierr) bind(C)
   !! Close a file associated with a specified logical unit number.

      integer(c_int), intent(in) :: lun
         !! Logical unit number.
      integer(c_int), intent(out) :: ierr
         !! Error code returned by `iostat`.

      close (unit=lun, iostat=ierr)

   end subroutine close_file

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

   subroutine copy_string_c_to_fortran(source, destination)
   !! Copy a C character array to a Fortran character string.

      character(kind=c_char), intent(in) :: source(:)
         !! Source C character array.
      character(len=*), intent(out) :: destination
         !! Destination Fortran character string.

      integer :: i, length

      length = min(len(destination), size(source))
      destination = " "

      do i = 1, length
         if (source(i) == c_null_char) then
            exit
         end if
         destination(i:i) = source(i)
      end do

   end subroutine copy_string_c_to_fortran

end module io
