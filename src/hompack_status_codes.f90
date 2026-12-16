module hompack_status_codes
!! Status codes of the library, their descriptions, and the status object of the solvers.
   implicit none
   private

   public :: hompack_status_row

   ! Status codes, shared by all solvers
   integer, parameter, public :: HOMPACK_NONE = 0
   integer, parameter, public :: HOMPACK_SUCCESS = 1
   integer, parameter, public :: HOMPACK_TOL_INCREASED = 2
   integer, parameter, public :: HOMPACK_ITER_LIMIT = 3
   integer, parameter, public :: HOMPACK_RANK_LOSS = 4
   integer, parameter, public :: HOMPACK_LOST_CURVE = 5
   integer, parameter, public :: HOMPACK_NEWTON_FAILED = 6
   integer, parameter, public :: HOMPACK_INPUT_ERROR = 7
   integer, parameter, public :: HOMPACK_MEMORY_ERROR = 8
   integer, parameter, public :: HOMPACK_CALLBACK_ERROR = 9
   integer, parameter, public :: HOMPACK_INTERNAL_ERROR = 10
   integer, parameter, public :: HOMPACK_STOPPED = 11
   integer, parameter, public :: HOMPACK_NONFINITE = 12
   integer, parameter, public :: HOMPACK_INACCURATE = 13
   integer, parameter, public :: HOMPACK_LINEAR_FAILED = 14
   integer, parameter         :: HOMPACK_STATUS_UNKNOWN = -1

   integer, parameter, public :: HOMPACK_STATUS_TEXT_LEN = 160
   integer, parameter, public :: HOMPACK_MESSAGE_LEN = 512

   type, public :: hompack_status_info
   !! Log level and generic description of a status code.
      integer :: code
         !! Status code.
      character(len=7) :: level
         !! Log level: `INFO`, `WARNING` or `ERROR`.
      character(len=HOMPACK_STATUS_TEXT_LEN) :: text
         !! Generic description.
   end type

   type(hompack_status_info), parameter, public :: HOMPACK_STATUS_TABLE(*) = [ &
      hompack_status_info(HOMPACK_NONE, "INFO", &
         "No operation has been performed."), &
      hompack_status_info(HOMPACK_SUCCESS, "INFO", &
         "Successful completion."), &
      hompack_status_info(HOMPACK_TOL_INCREASED, "WARNING", &
         "Requested tolerances cannot be achieved; tolerances have been increased and the &
         &routine may be called again."), &
      hompack_status_info(HOMPACK_ITER_LIMIT, "WARNING", &
         "Iteration limit reached; call again to continue."), &
      hompack_status_info(HOMPACK_RANK_LOSS, "ERROR", &
         "Jacobian matrix lost full rank."), &
      hompack_status_info(HOMPACK_LOST_CURVE, "ERROR", &
         "Tracking algorithm lost the zero curve and is not making progress; the &
         &tolerances were too lenient. Retry with smaller tolerances."), &
      hompack_status_info(HOMPACK_NEWTON_FAILED, "ERROR", &
         "Newton iteration failed to converge; tolerances may be too stringent."), &
      hompack_status_info(HOMPACK_INPUT_ERROR, "ERROR", &
         "Invalid input parameters."), &
      hompack_status_info(HOMPACK_MEMORY_ERROR, "ERROR", &
         "Memory allocation failed."), &
      hompack_status_info(HOMPACK_CALLBACK_ERROR, "ERROR", &
         "A user callback returned a nonzero error flag."), &
      hompack_status_info(HOMPACK_INTERNAL_ERROR, "ERROR", &
         "Internal error: a BLAS or LAPACK routine rejected an argument. This is a bug in &
         &HOMPACK."), &
      hompack_status_info(HOMPACK_STOPPED, "WARNING", &
         "Stopped by the user: the `monitor` callback returned a nonzero flag."), &
      hompack_status_info(HOMPACK_NONFINITE, "ERROR", &
         "A callback returned a non-finite value (NaN or Inf), at the initial point or at &
         &points that could not be avoided by reducing the step size."), &
      hompack_status_info(HOMPACK_INACCURATE, "WARNING", &
         "The point at lambda=1 could not be located accurately; the Jacobian may be &
         &nearly singular there."), &
      hompack_status_info(HOMPACK_LINEAR_FAILED, "ERROR", &
         "The iterative solution of a linear system failed, at points that could not be &
         &avoided by reducing the step size; the Jacobian may be nearly singular."), &
      hompack_status_info(HOMPACK_STATUS_UNKNOWN, "ERROR", &
         "Unknown status.") &
      ]
      !! Description of each status code. Rows are found by their `code` (see
      !! [[hompack_status_row]]), so neither their order nor the values of the codes matter.

   type, public :: hompack_status
   !! Status of a solver operation.
      integer :: code = HOMPACK_NONE
         !! Status code indicating the result of the operation.
      character(len=128) :: source = ""
         !! Source of the status message, typically the name of the routine that generated it.
      character(len=256) :: text = ""
         !! Detailed status message.
   contains
      procedure :: ok => hompack_status_ok
      procedure :: message => hompack_status_message
   end type

contains

   logical pure function hompack_status_ok(self) result(result)
   !! This function checks if the status code indicates success.

      class(hompack_status), intent(in) :: self
         !! Status object.

      result = (self%code == HOMPACK_SUCCESS)

   end function hompack_status_ok

   pure integer function hompack_status_row(code) result(row)
   !! This function returns the row of [[HOMPACK_STATUS_TABLE]] that describes a status code.
   !! Unrecognized codes map to the row of unknown status.

      integer, intent(in) :: code
         !! Status code.

      row = findloc(HOMPACK_STATUS_TABLE%code, code, dim=1)
      if (row == 0) row = findloc(HOMPACK_STATUS_TABLE%code, HOMPACK_STATUS_UNKNOWN, dim=1)

   end function hompack_status_row

   pure function hompack_status_message(self) result(result)
   !! This function returns the message associated with the status object.

      class(hompack_status), intent(in) :: self
         !! Status object.
      character(len=HOMPACK_MESSAGE_LEN) :: result

      type(hompack_status_info) :: info
      character(len=:), allocatable :: text

      info = HOMPACK_STATUS_TABLE(hompack_status_row(self%code))

      text = trim(info%text)
      if (len_trim(self%text) > 0) then
         text = text//" "//trim(self%text)
      end if

      result = "["//trim(info%level)//", `"//trim(self%source)//"`] "//text

   end function hompack_status_message

end module hompack_status_codes
