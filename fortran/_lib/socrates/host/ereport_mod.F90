! Host replacement for SOCRATES modules_core/ereport_mod.F90 (climt-fortran).
!
! Upstream's ereport writes to units 0/6 and calls STOP on a hard error,
! which would kill the Python host. This version records the error instead:
!   ErrorStatus > 0 : hard error; the first one is kept (first wins).
!   ErrorStatus < 0 : warning; counted, the last one is kept.
! ErrorStatus is always reset to 0 on return, as upstream does.
! Nothing is written to any unit. The caller (the C binder) reads the
! record and resets it with ereport_clear().
MODULE ereport_mod

  USE errormessagelength_mod, ONLY: errormessagelength

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: ereport, ereport_clear
  PUBLIC :: fatal_status, fatal_routine, fatal_message
  PUBLIC :: n_warnings, last_warning

  INTEGER :: fatal_status = 0
  CHARACTER(LEN=256) :: fatal_routine = ''
  CHARACTER(LEN=errormessagelength) :: fatal_message = ''
  INTEGER :: n_warnings = 0
  CHARACTER(LEN=errormessagelength) :: last_warning = ''

CONTAINS

  SUBROUTINE ereport(RoutineName, ErrorStatus, Cmessage)

    CHARACTER(LEN=*), INTENT(IN)    :: RoutineName
    CHARACTER(LEN=*), INTENT(IN)    :: Cmessage
    INTEGER,          INTENT(INOUT) :: ErrorStatus

!$omp critical (socrates_ereport)
    IF (ErrorStatus > 0) THEN
      IF (fatal_status == 0) THEN
        fatal_status = ErrorStatus
        fatal_routine = RoutineName
        fatal_message = Cmessage
      END IF
    ELSE IF (ErrorStatus < 0) THEN
      n_warnings = n_warnings + 1
      last_warning = Cmessage
    END IF
!$omp end critical (socrates_ereport)

    ErrorStatus = 0

  END SUBROUTINE ereport

  SUBROUTINE ereport_clear()
!$omp critical (socrates_ereport)
    fatal_status = 0
    fatal_routine = ''
    fatal_message = ''
    n_warnings = 0
    last_warning = ''
!$omp end critical (socrates_ereport)
  END SUBROUTINE ereport_clear

END MODULE ereport_mod
