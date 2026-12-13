! Fortran C-interoperable binder for SOCRATES 25.11 RUNES.
!
! Exposes spectrum handle management, metadata queries, McICA loading, and
! OpenMP thread controls via bind(c) entry points. Every routine takes
! pointer arguments (int32_t / double / char) and captures SOCRATES errors
! recorded in ereport_mod rather than allowing Fortran STOP or unit I/O.

module socrates_c_binder

  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
  use def_mcica, only: StrMcica, deallocate_mcica_data, read_mcica_data
  use def_spectrum, only: StrSpecData, deallocate_spectrum
  use ereport_mod, only: ereport_clear, fatal_message, fatal_routine, fatal_status
  use errormessagelength_mod, only: errormessagelength
  use gas_list_pcf, only: ip_air, ip_ch3ono2, npd_gases
  use socrates_set_spectrum, only: set_spectrum

  implicit none
  private

  public :: socrates_num_gas_ids
  public :: socrates_load_spectrum
  public :: socrates_load_mcica
  public :: socrates_free_spectrum
  public :: socrates_spectrum_info
  public :: socrates_set_num_threads
  public :: socrates_get_max_threads

  integer, parameter :: MAX_PATH_LEN = 254
  integer, parameter :: INITIAL_SLOTS = 8

  type :: spectrum_slot
    logical :: in_use = .false.
    logical :: has_mcica_lw = .false.
    logical :: has_mcica_sw = .false.
    type(StrSpecData) :: spec
    type(StrMcica) :: mcica
  end type spectrum_slot

  type(spectrum_slot), allocatable, save :: slots(:)

contains

  subroutine clear_message(message, message_len)
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    if (message_len > 0) message(1) = c_null_char
    message_len = 0
  end subroutine clear_message

  subroutine set_message(text, message, message_len)
    character(len=*), intent(in) :: text
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    integer :: cap, n, i

    cap = max(0, int(message_len))
    n = min(len_trim(text), cap)
    do i = 1, n
      message(i) = text(i:i)
    end do
    if (n < cap) message(n + 1) = c_null_char
    message_len = int(n, c_int32_t)
  end subroutine set_message

  logical function check_ereport(status, message, message_len)
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    character(len=256 + 2 + errormessagelength) :: full_msg

    check_ereport = .false.
    if (fatal_status /= 0) then
      status = int(fatal_status, c_int32_t)
      if (len_trim(fatal_routine) > 0) then
        full_msg = trim(fatal_routine) // ': ' // trim(fatal_message)
      else
        full_msg = trim(fatal_message)
      end if
      call set_message(full_msg, message, message_len)
      check_ereport = .true.
    end if
  end function check_ereport

  subroutine extract_path(path, path_len, f_path, ok, status, message, message_len)
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int32_t), intent(in) :: path_len
    character(len=MAX_PATH_LEN), intent(out) :: f_path
    logical, intent(out) :: ok
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    integer :: i, n

    f_path = ''
    ok = .false.
    n = int(path_len)
    if (n < 1 .or. n > MAX_PATH_LEN) then
      status = 1_c_int32_t
      call set_message('SOCRATES_C_BINDER: File path length must be 1..254 bytes', &
                       message, message_len)
      return
    end if
    do i = 1, n
      f_path(i:i) = path(i)
    end do
    ok = .true.
  end subroutine extract_path

  logical function valid_handle(handle)
    integer(c_int32_t), intent(in) :: handle
    integer :: h

    valid_handle = .false.
    if (.not. allocated(slots)) return
    h = int(handle)
    if (h < 1 .or. h > size(slots)) return
    valid_handle = slots(h)%in_use
  end function valid_handle

  pure logical function is_runes_gas(gas_id)
    integer, intent(in) :: gas_id

    is_runes_gas = (gas_id >= 1 .and. gas_id <= ip_ch3ono2 .and. gas_id /= ip_air)
  end function is_runes_gas

  integer function acquire_slot()
    type(spectrum_slot), allocatable :: new_slots(:)
    integer :: i, old_size

    if (.not. allocated(slots)) then
      allocate(slots(INITIAL_SLOTS))
    end if

    do i = 1, size(slots)
      if (.not. slots(i)%in_use) then
        slots(i)%in_use = .true.
        acquire_slot = i
        return
      end if
    end do

    old_size = size(slots)
    allocate(new_slots(2 * old_size))
    do i = 1, old_size
      new_slots(i) = slots(i)
    end do
    call move_alloc(new_slots, slots)

    slots(old_size + 1)%in_use = .true.
    acquire_slot = old_size + 1
  end function acquire_slot

  subroutine release_slot(handle)
    integer, intent(in) :: handle
    type(StrSpecData) :: empty_spec
    type(StrMcica) :: empty_mcica

    if (.not. allocated(slots)) return
    if (handle < 1 .or. handle > size(slots)) return

    call deallocate_spectrum(slots(handle)%spec)
    call deallocate_mcica_data(slots(handle)%mcica)
    slots(handle)%spec = empty_spec
    slots(handle)%mcica = empty_mcica
    slots(handle)%has_mcica_lw = .false.
    slots(handle)%has_mcica_sw = .false.
    slots(handle)%in_use = .false.
  end subroutine release_slot

  subroutine socrates_num_gas_ids(n) bind(c)
    integer(c_int32_t), intent(out) :: n

    n = int(npd_gases, c_int32_t)
  end subroutine socrates_num_gas_ids

  subroutine socrates_load_spectrum(path, path_len, handle, n_band, status, &
      message, message_len) bind(c)
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int32_t), intent(in) :: path_len
    integer(c_int32_t), intent(out) :: handle
    integer(c_int32_t), intent(out) :: n_band
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    character(len=MAX_PATH_LEN) :: f_path
    character(len=512) :: err_buf
    logical :: ok, file_exists
    integer :: h, i, gas_id

    call ereport_clear()
    handle = 0_c_int32_t
    n_band = 0_c_int32_t
    status = 0_c_int32_t

    call extract_path(path, path_len, f_path, ok, status, message, message_len)
    if (.not. ok) return

    inquire(file=f_path(1:path_len), exist=file_exists)
    if (.not. file_exists) then
      status = 1_c_int32_t
      call set_message('SET_SPECTRUM: Spectral file could not be opened: ' &
                       // f_path(1:path_len), message, message_len)
      return
    end if

    h = acquire_slot()
    call set_spectrum(spectrum=slots(h)%spec, &
                      spectral_file=f_path(1:path_len), &
                      l_all_gases=.true.)
    if (check_ereport(status, message, message_len)) then
      call release_slot(h)
      return
    end if

    if (slots(h)%spec%basic%n_band <= 0 .or. .not. slots(h)%spec%basic%l_present(0)) then
      call release_slot(h)
      status = 1_c_int32_t
      call set_message('SET_SPECTRUM: Invalid spectral file (no spectral bands): ' &
                       // f_path(1:path_len), message, message_len)
      return
    end if

    do i = 1, slots(h)%spec%gas%n_absorb
      gas_id = slots(h)%spec%gas%type_absorb(i)
      if (.not. is_runes_gas(gas_id)) then
        call release_slot(h)
        status = 1_c_int32_t
        write(err_buf, '(a,i0,a)') &
          'SET_SPECTRUM: Unsupported absorber id ', gas_id, &
          ' (not a RUNES gas argument) in ' // f_path(1:path_len)
        call set_message(err_buf, message, message_len)
        return
      end if
    end do

    handle = int(h, c_int32_t)
    n_band = int(slots(h)%spec%basic%n_band, c_int32_t)
    call clear_message(message, message_len)
  end subroutine socrates_load_spectrum

  subroutine socrates_load_mcica(path, path_len, handle, is_sw, status, &
      message, message_len) bind(c)
    character(kind=c_char), intent(in) :: path(*)
    integer(c_int32_t), intent(in) :: path_len
    integer(c_int32_t), intent(in) :: handle
    integer(c_int32_t), intent(in) :: is_sw
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    character(len=MAX_PATH_LEN) :: f_path
    type(StrMcica) :: empty_mcica
    logical :: ok, file_exists
    integer :: h

    call ereport_clear()
    status = 0_c_int32_t

    if (.not. valid_handle(handle)) then
      status = 1_c_int32_t
      call set_message('SOCRATES_LOAD_MCICA: Invalid spectrum handle', message, message_len)
      return
    end if

    call extract_path(path, path_len, f_path, ok, status, message, message_len)
    if (.not. ok) return

    inquire(file=f_path(1:path_len), exist=file_exists)
    if (.not. file_exists) then
      status = 1_c_int32_t
      call set_message('READ_MCICA_DATA: McICA data file could not be opened: ' &
                       // f_path(1:path_len), message, message_len)
      return
    end if

    h = int(handle)
    call deallocate_mcica_data(slots(h)%mcica)
    slots(h)%mcica = empty_mcica
    slots(h)%has_mcica_lw = .false.
    slots(h)%has_mcica_sw = .false.

    if (is_sw /= 0_c_int32_t) then
      call read_mcica_data(slots(h)%mcica, f_path(1:path_len), sp_sw=slots(h)%spec)
    else
      call read_mcica_data(slots(h)%mcica, f_path(1:path_len), sp_lw=slots(h)%spec)
    end if

    if (check_ereport(status, message, message_len)) then
      call deallocate_mcica_data(slots(h)%mcica)
      slots(h)%mcica = empty_mcica
      return
    end if

    if (is_sw /= 0_c_int32_t) then
      slots(h)%has_mcica_sw = .true.
    else
      slots(h)%has_mcica_lw = .true.
    end if
    call clear_message(message, message_len)
  end subroutine socrates_load_mcica

  subroutine socrates_free_spectrum(handle) bind(c)
    integer(c_int32_t), intent(in) :: handle

    call ereport_clear()
    if (valid_handle(handle)) then
      call release_slot(int(handle))
    end if
  end subroutine socrates_free_spectrum

  subroutine socrates_spectrum_info(handle, n_band, wavelength_short, &
      wavelength_long, max_gases, gas_ids, n_gases, status, message, &
      message_len) bind(c)
    integer(c_int32_t), intent(in) :: handle
    integer(c_int32_t), intent(out) :: n_band
    real(c_double), intent(out) :: wavelength_short(*)
    real(c_double), intent(out) :: wavelength_long(*)
    integer(c_int32_t), intent(in) :: max_gases
    integer(c_int32_t), intent(out) :: gas_ids(*)
    integer(c_int32_t), intent(out) :: n_gases
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    integer :: h, nb, ng, i

    call ereport_clear()
    n_band = 0_c_int32_t
    n_gases = 0_c_int32_t
    status = 0_c_int32_t

    if (.not. valid_handle(handle)) then
      status = 1_c_int32_t
      call set_message('SOCRATES_SPECTRUM_INFO: Invalid spectrum handle', &
                       message, message_len)
      return
    end if

    h = int(handle)
    nb = slots(h)%spec%basic%n_band
    ng = slots(h)%spec%gas%n_absorb

    if (ng > int(max_gases)) then
      status = 1_c_int32_t
      call set_message('SOCRATES_SPECTRUM_INFO: gas_ids buffer smaller than n_absorb', &
                       message, message_len)
      return
    end if

    n_band = int(nb, c_int32_t)
    do i = 1, nb
      wavelength_short(i) = real(slots(h)%spec%basic%wavelength_short(i), c_double)
      wavelength_long(i) = real(slots(h)%spec%basic%wavelength_long(i), c_double)
    end do

    n_gases = int(ng, c_int32_t)
    do i = 1, ng
      gas_ids(i) = int(slots(h)%spec%gas%type_absorb(i), c_int32_t)
    end do

    call clear_message(message, message_len)
  end subroutine socrates_spectrum_info

  subroutine socrates_set_num_threads(n) bind(c)
!$  use omp_lib, only: omp_set_num_threads
    integer(c_int32_t), intent(in) :: n
!$  call omp_set_num_threads(int(n))
  end subroutine socrates_set_num_threads

  subroutine socrates_get_max_threads(n) bind(c)
!$  use omp_lib, only: omp_get_max_threads
    integer(c_int32_t), intent(out) :: n
    n = 1_c_int32_t
!$  n = int(omp_get_max_threads(), c_int32_t)
  end subroutine socrates_get_max_threads

end module socrates_c_binder
