module hompack_io
!! C API utilities for file I/O and C-string handling.

   use iso_c_binding, only: c_char, c_f_pointer, c_int, c_null_char, c_ptr, c_size_t
   implicit none
   private

   public :: hompack_open_file, hompack_close_file
   public ::copy_string_fortran_to_c, copy_string_c_to_fortran

   interface
      integer(c_size_t) function strlen(string) bind(C)
      !! Length of a C-string.
         import :: c_ptr, c_size_t
         type(c_ptr), intent(in), value :: string
      end function
   end interface

contains

   subroutine hompack_open_file(filename_cptr, lun, ierr) bind(C)
   !! Create or replace a file and connect it to a newly assigned logical unit number.

      type(c_ptr), intent(in), value :: filename_cptr
         !! C-string containing the file name.
      integer(c_int), intent(out) :: lun
         !! Newly assigned logical unit number, or `0` if the file could not be opened.
      integer(c_int), intent(out) :: ierr
         !! Error code returned by `iostat`.

      character(kind=c_char), pointer :: filename_fptr(:)
      character(len=:), allocatable :: filename
      character(len=256) :: errmsg
      integer :: length, newlun

      length = int(strlen(filename_cptr))
      call c_f_pointer(cptr=filename_cptr, fptr=filename_fptr, shape=[length])

      allocate (character(len=length) :: filename)
      call copy_string_c_to_fortran(filename_fptr, filename)

      open (file=filename, newunit=newlun, status='replace', iostat=ierr, iomsg=errmsg)

      if (ierr == 0) then
         lun = newlun
      else
         lun = 0
         print *, "I/O error: ", trim(errmsg)
      end if

   end subroutine hompack_open_file

   subroutine hompack_close_file(lun, ierr) bind(C)
   !! Close a file associated with a specified logical unit number.

      integer(c_int), intent(in) :: lun
         !! Logical unit number.
      integer(c_int), intent(out) :: ierr
         !! Error code returned by `iostat`.

      close (unit=lun, iostat=ierr)

   end subroutine hompack_close_file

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

end module hompack_io
