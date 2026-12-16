module hompack_global_legacy
!! Global allocatable arrays used by the polynomial system solver.

   use hompack_kinds, only: dp
   implicit none

   integer, dimension(:), allocatable :: ipar
   real(dp), dimension(:), allocatable :: par

end module hompack_global_legacy
