! Fortran C-interoperable binder for SOCRATES 25.11 RUNES.
!
! Exposes spectrum handle management, metadata queries, McICA loading, and
! OpenMP thread controls via bind(c) entry points. Every routine takes
! pointer arguments (int32_t / double / char) and captures SOCRATES errors
! recorded in ereport_mod rather than allowing Fortran STOP or unit I/O.
! Limitation: upstream read_spectrum / read_mcica_data still perform
! unchecked READs, so some malformed files can abort the process or (for
! McICA) loop forever.  climt_fortran._socrates pre-checks the file structure
! in Python to catch the reachable cases; other malformed inputs may still
! abort.

module socrates_c_binder

  use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int32_t, c_null_char
  use def_mcica, only: StrMcica, deallocate_mcica_data, read_mcica_data
  use def_spectrum, only: StrSpecData, deallocate_spectrum
  use ereport_mod, only: ereport_clear, fatal_message, fatal_routine, fatal_status
  use errormessagelength_mod, only: errormessagelength
  use gas_list_pcf, only: &
    ip_air, ip_ch3ono2, npd_gases, &
    ip_h2o, ip_co2, ip_o3, ip_n2o, ip_co, ip_ch4, ip_o2, ip_no, ip_so2, ip_no2, &
    ip_nh3, ip_hno3, ip_n2, ip_cfc11, ip_cfc12, ip_cfc113, ip_hcfc22, ip_hfc125, &
    ip_hfc134a, ip_cfc114, ip_tio, ip_vo, ip_h2, ip_he, ip_ocs, ip_na, ip_k, &
    ip_feh, ip_crh, ip_li, ip_rb, ip_cs, ip_ph3, ip_c2h2, ip_hcn, ip_h2s, ip_ar, &
    ip_o, ip_n, ip_no3, ip_n2o5, ip_hono, ip_ho2no2, ip_h2o2, ip_c2h6, ip_ch3, &
    ip_h2co, ip_ho2, ip_hdo, ip_hcl, ip_hf, ip_cosso, ip_tosso, ip_yosos, &
    ip_ch3cho, ip_ch3ooh, ip_ch3coch3, ip_ch3cocho, ip_chocho, ip_c2h5cho, &
    ip_hoch2cho, ip_c2h5coch3, ip_mvk, ip_macr, ip_pan
  use rad_pcf, only: &
    ip_cloud_off, ip_cloud_combine_ice_water, &
    ip_max_rand, ip_rand, ip_exponential_rand, &
    ip_homogeneous, ip_mcica, ip_re_external
  use realtype_rd, only: RealExt
  use socrates_runes, only: runes, StrDiag, ip_source_illuminate, ip_source_thermal
  use socrates_set_spectrum, only: set_spectrum

  implicit none
  private

  public :: socrates_num_gas_ids
  public :: socrates_load_spectrum
  public :: socrates_load_mcica
  public :: socrates_free_spectrum
  public :: socrates_spectrum_info
  public :: socrates_longwave
  public :: socrates_shortwave
  public :: socrates_set_num_threads
  public :: socrates_get_max_threads

  integer, parameter :: MAX_PATH_LEN = 254
  integer, parameter :: INITIAL_SLOTS = 8
  ! Columns per call of runes. Blocks of 8 to 32 are also about 1.7 times faster
  ! on one thread than 640 columns at once (TRAPPIST-1e's spectral files).
  integer, parameter :: BLOCK_COLUMNS = 32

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
    integer(c_int32_t), intent(inout) :: n_band
    real(c_double), intent(out) :: wavelength_short(*)
    real(c_double), intent(out) :: wavelength_long(*)
    integer(c_int32_t), intent(in) :: max_gases
    integer(c_int32_t), intent(out) :: gas_ids(*)
    integer(c_int32_t), intent(out) :: n_gases
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    integer :: h, nb, ng, i, capacity

    ! n_band is the caller's wavelength buffer capacity on entry and the
    ! band count on return.  capacity <= 0 is a size query: only n_band is
    ! written and the wavelength buffers are never touched.
    call ereport_clear()
    capacity = int(n_band)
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

    if (capacity <= 0) then
      n_band = int(nb, c_int32_t)
      call clear_message(message, message_len)
      return
    end if

    if (nb > capacity) then
      status = 1_c_int32_t
      call set_message('SOCRATES_SPECTRUM_INFO: wavelength buffers smaller than n_band', &
                       message, message_len)
      return
    end if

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

  subroutine invoke_runes(h, n_profile, n_layer, diag, i_source, l_rayleigh, &
      p_layer, t_layer, p_level, t_level, mass, density, layer_heat_capacity, &
      gas_mmr, n_gas_ids, albedo_dir, albedo_diff, &
      i_cloud_repr, t_ground, cos_zenith_angle, solar_irrad, &
      i_overlap, i_inhom, i_st_water, i_st_ice, i_drop_re, &
      cloud_vertical_decorr, rand_seed, cloud_frac, liq_frac, ice_frac, &
      liq_mmr, ice_mmr, liq_dim, ice_dim, mcica_data)
    integer, intent(in) :: h, n_profile, n_layer, i_source, n_gas_ids, i_cloud_repr
    logical, intent(in) :: l_rayleigh
    type(StrDiag), intent(inout) :: diag
    real(RealExt), intent(in) :: p_layer(n_profile, n_layer), t_layer(n_profile, n_layer)
    real(RealExt), intent(in) :: p_level(n_profile, n_layer + 1), t_level(n_profile, n_layer + 1)
    real(RealExt), intent(in) :: mass(n_profile, n_layer), density(n_profile, n_layer)
    real(RealExt), intent(in) :: layer_heat_capacity(n_profile, n_layer)
    real(RealExt), intent(in) :: gas_mmr(n_profile, n_layer, n_gas_ids)
    real(RealExt), intent(in) :: albedo_dir(n_profile, slots(h)%spec%basic%n_band)
    real(RealExt), intent(in) :: albedo_diff(n_profile, slots(h)%spec%basic%n_band)
    real(RealExt), intent(in), optional :: t_ground(:)
    real(RealExt), intent(in), optional :: cos_zenith_angle(:), solar_irrad(:)
    integer, intent(in), optional :: i_overlap, i_inhom, i_st_water, i_st_ice, i_drop_re
    real(RealExt), intent(in), optional :: cloud_vertical_decorr
    integer, intent(in), optional :: rand_seed(:)
    real(RealExt), intent(in), dimension(:, :), optional :: &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim
    type(StrMcica), intent(in), optional :: mcica_data

    call runes( &
      n_profile = n_profile, &
      n_layer = n_layer, &
      diag = diag, &
      spectrum = slots(h)%spec, &
      mcica_data = mcica_data, &
      p_layer = p_layer, &
      t_layer = t_layer, &
      p_level = p_level, &
      t_level = t_level, &
      mass = mass, &
      density = density, &
      layer_heat_capacity = layer_heat_capacity, &
      h2o = gas_mmr(:, :, ip_h2o), co2 = gas_mmr(:, :, ip_co2), &
      o3 = gas_mmr(:, :, ip_o3), n2o = gas_mmr(:, :, ip_n2o), &
      co = gas_mmr(:, :, ip_co), ch4 = gas_mmr(:, :, ip_ch4), &
      o2 = gas_mmr(:, :, ip_o2), no = gas_mmr(:, :, ip_no), &
      so2 = gas_mmr(:, :, ip_so2), no2 = gas_mmr(:, :, ip_no2), &
      nh3 = gas_mmr(:, :, ip_nh3), hno3 = gas_mmr(:, :, ip_hno3), &
      n2 = gas_mmr(:, :, ip_n2), cfc11 = gas_mmr(:, :, ip_cfc11), &
      cfc12 = gas_mmr(:, :, ip_cfc12), cfc113 = gas_mmr(:, :, ip_cfc113), &
      hcfc22 = gas_mmr(:, :, ip_hcfc22), hfc125 = gas_mmr(:, :, ip_hfc125), &
      hfc134a = gas_mmr(:, :, ip_hfc134a), cfc114 = gas_mmr(:, :, ip_cfc114), &
      tio = gas_mmr(:, :, ip_tio), vo = gas_mmr(:, :, ip_vo), &
      h2 = gas_mmr(:, :, ip_h2), he = gas_mmr(:, :, ip_he), &
      ocs = gas_mmr(:, :, ip_ocs), na = gas_mmr(:, :, ip_na), &
      k = gas_mmr(:, :, ip_k), feh = gas_mmr(:, :, ip_feh), &
      crh = gas_mmr(:, :, ip_crh), li = gas_mmr(:, :, ip_li), &
      rb = gas_mmr(:, :, ip_rb), cs = gas_mmr(:, :, ip_cs), &
      ph3 = gas_mmr(:, :, ip_ph3), c2h2 = gas_mmr(:, :, ip_c2h2), &
      hcn = gas_mmr(:, :, ip_hcn), h2s = gas_mmr(:, :, ip_h2s), &
      ar = gas_mmr(:, :, ip_ar), o = gas_mmr(:, :, ip_o), &
      n = gas_mmr(:, :, ip_n), no3 = gas_mmr(:, :, ip_no3), &
      n2o5 = gas_mmr(:, :, ip_n2o5), hono = gas_mmr(:, :, ip_hono), &
      ho2no2 = gas_mmr(:, :, ip_ho2no2), h2o2 = gas_mmr(:, :, ip_h2o2), &
      c2h6 = gas_mmr(:, :, ip_c2h6), ch3 = gas_mmr(:, :, ip_ch3), &
      h2co = gas_mmr(:, :, ip_h2co), ho2 = gas_mmr(:, :, ip_ho2), &
      hdo = gas_mmr(:, :, ip_hdo), hcl = gas_mmr(:, :, ip_hcl), &
      hf = gas_mmr(:, :, ip_hf), cosso = gas_mmr(:, :, ip_cosso), &
      tosso = gas_mmr(:, :, ip_tosso), yosos = gas_mmr(:, :, ip_yosos), &
      ch3cho = gas_mmr(:, :, ip_ch3cho), ch3ooh = gas_mmr(:, :, ip_ch3ooh), &
      ch3coch3 = gas_mmr(:, :, ip_ch3coch3), ch3cocho = gas_mmr(:, :, ip_ch3cocho), &
      chocho = gas_mmr(:, :, ip_chocho), c2h5cho = gas_mmr(:, :, ip_c2h5cho), &
      hoch2cho = gas_mmr(:, :, ip_hoch2cho), c2h5coch3 = gas_mmr(:, :, ip_c2h5coch3), &
      mvk = gas_mmr(:, :, ip_mvk), macr = gas_mmr(:, :, ip_macr), &
      pan = gas_mmr(:, :, ip_pan), ch3ono2 = gas_mmr(:, :, ip_ch3ono2), &
      t_ground = t_ground, &
      cos_zenith_angle = cos_zenith_angle, &
      solar_irrad = solar_irrad, &
      l_grey_albedo = .false., &
      albedo_diff = albedo_diff, &
      albedo_dir = albedo_dir, &
      cloud_frac = cloud_frac, &
      liq_frac = liq_frac, &
      ice_frac = ice_frac, &
      liq_mmr = liq_mmr, &
      ice_mmr = ice_mmr, &
      liq_dim = liq_dim, &
      ice_dim = ice_dim, &
      cloud_vertical_decorr = cloud_vertical_decorr, &
      i_source = i_source, &
      i_cloud_representation = i_cloud_repr, &
      i_overlap = i_overlap, &
      i_inhom = i_inhom, &
      i_st_water = i_st_water, &
      i_st_ice = i_st_ice, &
      i_drop_re = i_drop_re, &
      rand_seed = rand_seed, &
      l_rayleigh = l_rayleigh, &
      l_mixing_ratio = .false., &
      l_aerosol_mode = .false., &
      l_invert = .true., &
      l_profile_last = .false.)
  end subroutine invoke_runes

  subroutine call_runes(routine, is_sw, handle, n_profile, n_layer, n_band, n_gas_ids, &
      p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr, &
      albedo_dir, albedo_diff, &
      cloud_options, cloud_vertical_decorr, rand_seed, &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, &
      l_band_fluxes, flux_up, flux_down, heating_rate, &
      flux_up_clear, flux_down_clear, heating_rate_clear, &
      flux_up_band, flux_down_band, status, message, message_len, &
      t_ground, cos_zenith_angle, solar_irrad, flux_direct, flux_direct_band)
    character(len=*), intent(in) :: routine
    logical, intent(in) :: is_sw
    integer(c_int32_t), intent(in) :: handle, n_profile, n_layer, n_band, n_gas_ids
    real(c_double), intent(in) :: p_layer(n_profile, n_layer), t_layer(n_profile, n_layer)
    real(c_double), intent(in) :: p_level(n_profile, n_layer + 1), t_level(n_profile, n_layer + 1)
    real(c_double), intent(in) :: mass(n_profile, n_layer), density(n_profile, n_layer)
    real(c_double), intent(in) :: cp(n_profile, n_layer)
    real(c_double), intent(in) :: gas_mmr(n_profile, n_layer, n_gas_ids)
    real(c_double), intent(in) :: albedo_dir(n_profile, n_band), albedo_diff(n_profile, n_band)
    integer(c_int32_t), intent(in) :: cloud_options(5)
    real(c_double), intent(in) :: cloud_vertical_decorr
    integer(c_int32_t), intent(in) :: rand_seed(n_profile)
    real(c_double), intent(in), dimension(n_profile, n_layer) :: &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim
    integer(c_int32_t), intent(in) :: l_band_fluxes
    real(c_double), intent(out), target :: flux_up(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: heating_rate(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_clear(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down_clear(n_profile, 0:n_layer)
    real(c_double), intent(out) :: heating_rate_clear(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_band(n_profile, 0:n_layer, n_band)
    real(c_double), intent(out), target :: flux_down_band(n_profile, 0:n_layer, n_band)
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len
    real(c_double), intent(in), optional :: t_ground(n_profile)
    real(c_double), intent(in), optional :: cos_zenith_angle(n_profile), solar_irrad(n_profile)
    real(c_double), intent(out), target, optional :: flux_direct(n_profile, 0:n_layer)
    real(c_double), intent(out), target, optional :: flux_direct_band(n_profile, 0:n_layer, n_band)

    real(RealExt), allocatable :: layer_heat_capacity(:, :)
    character(len=256) :: err_buf
    integer :: h, np, nl, i_source, i_cloud_repr, i_overlap, i_inhom, i_st_water, i_st_ice
    integer :: j, l
    logical :: use_clouds, use_mcica
    integer :: n_block, ib

    call ereport_clear()
    status = 0_c_int32_t

    if (.not. valid_handle(handle)) then
      status = 1_c_int32_t
      call set_message(routine // ': Invalid spectrum handle', message, message_len)
      return
    end if

    h = int(handle)
    np = int(n_profile)
    nl = int(n_layer)

    if (np < 1 .or. nl < 1) then
      status = 1_c_int32_t
      call set_message(routine // ': n_profile and n_layer must be >= 1', message, message_len)
      return
    end if

    if (int(n_band) /= slots(h)%spec%basic%n_band) then
      status = 1_c_int32_t
      write(err_buf, '(a,i0,a,i0)') routine // ': n_band (', int(n_band), &
        ') does not match spectrum n_band (', slots(h)%spec%basic%n_band
      call set_message(trim(err_buf) // ')', message, message_len)
      return
    end if

    if (int(n_gas_ids) /= npd_gases) then
      status = 1_c_int32_t
      write(err_buf, '(a,i0,a,i0)') routine // ': n_gas_ids (', int(n_gas_ids), &
        ') does not match NUM_GAS_IDS (', npd_gases
      call set_message(trim(err_buf) // ')', message, message_len)
      return
    end if

    if (cloud_options(1) == 0_c_int32_t .or. cloud_options(1) == int(ip_cloud_off, c_int32_t)) then
      i_cloud_repr = ip_cloud_off
    else if (cloud_options(1) == int(ip_cloud_combine_ice_water, c_int32_t)) then
      i_cloud_repr = ip_cloud_combine_ice_water
    else
      status = 1_c_int32_t
      write(err_buf, '(a,i0)') routine // ': Unsupported cloud representation ', int(cloud_options(1))
      call set_message(err_buf, message, message_len)
      return
    end if

    use_clouds = (i_cloud_repr /= ip_cloud_off)
    i_overlap = int(cloud_options(2))
    i_inhom = int(cloud_options(3))
    i_st_water = int(cloud_options(4))
    i_st_ice = int(cloud_options(5))
    use_mcica = (use_clouds .and. i_inhom == ip_mcica)

    if (use_clouds) then
      if (i_overlap /= ip_max_rand .and. i_overlap /= ip_rand .and. &
          i_overlap /= ip_exponential_rand) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Unsupported cloud overlap option ', i_overlap
        call set_message(err_buf, message, message_len)
        return
      end if
      if (i_inhom /= ip_homogeneous .and. i_inhom /= ip_mcica) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Unsupported cloud inhomogeneity option ', i_inhom
        call set_message(err_buf, message, message_len)
        return
      end if
      if (.not. allocated(slots(h)%spec%drop%l_drop_type) .or. &
          i_st_water < 1 .or. i_st_water > slots(h)%spec%dim%nd_drop_type) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Liquid cloud type outside allowed range ', i_st_water
        call set_message(err_buf, message, message_len)
        return
      end if
      if (.not. slots(h)%spec%drop%l_drop_type(i_st_water)) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Liquid cloud type not in spectral file ', i_st_water
        call set_message(err_buf, message, message_len)
        return
      end if
      if (.not. allocated(slots(h)%spec%ice%l_ice_type) .or. &
          i_st_ice < 1 .or. i_st_ice > slots(h)%spec%dim%nd_ice_type) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Ice cloud type outside allowed range ', i_st_ice
        call set_message(err_buf, message, message_len)
        return
      end if
      if (.not. slots(h)%spec%ice%l_ice_type(i_st_ice)) then
        status = 1_c_int32_t
        write(err_buf, '(a,i0)') routine // ': Ice cloud type not in spectral file ', i_st_ice
        call set_message(err_buf, message, message_len)
        return
      end if
    end if

    if (use_mcica) then
      if (is_sw .and. .not. slots(h)%has_mcica_sw) then
        status = 1_c_int32_t
        call set_message(routine // ': McICA requested but SW McICA data not loaded on handle', &
                         message, message_len)
        return
      end if
      if (.not. is_sw .and. .not. slots(h)%has_mcica_lw) then
        status = 1_c_int32_t
        call set_message(routine // ': McICA requested but LW McICA data not loaded on handle', &
                         message, message_len)
        return
      end if
    end if

    if (is_sw) then
      i_source = ip_source_illuminate
    else
      i_source = ip_source_thermal
    end if

    allocate(layer_heat_capacity(np, nl))
    do j = 1, nl
      do l = 1, np
        layer_heat_capacity(l, j) = real(mass(l, j) * cp(l, j), RealExt)
      end do
    end do

    ! SOCRATES has no OpenMP of its own: the host model loops over blocks of
    ! columns, as the Unified Model does over segments. The blocks are fixed, so
    ! the results do not depend on the threads, bit for bit. They depend on the
    ! blocks by round-off: which columns share a call decides the last digits.
    ! See VENDORED.md for what the threads share.
    n_block = (np + BLOCK_COLUMNS - 1) / BLOCK_COLUMNS
    !$omp parallel do schedule(dynamic, 1) default(shared) private(ib)
    do ib = 1, n_block
      call run_block((ib - 1) * BLOCK_COLUMNS + 1, min(ib * BLOCK_COLUMNS, np))
    end do
    !$omp end parallel do

    if (check_ereport(status, message, message_len)) then
      deallocate(layer_heat_capacity)
      return
    end if

    do j = 1, nl
      do l = 1, np
        heating_rate_clear(l, j) = real(( &
          (flux_down_clear(l, j) - flux_down_clear(l, j - 1)) + &
          (flux_up_clear(l, j - 1) - flux_up_clear(l, j))) / layer_heat_capacity(l, j), c_double)
      end do
    end do

    deallocate(layer_heat_capacity)
    call clear_message(message, message_len)

  contains

    ! Columns l1 to l2, with every work array its own.
    subroutine run_block(l1, l2)
      integer, intent(in) :: l1, l2
      type(StrDiag) :: diag
      integer :: n
      logical :: has_any_cloud
      real(RealExt), allocatable :: tg(:), mu(:), sun(:)

      n = l2 - l1 + 1
      if (present(t_ground)) tg = t_ground(l1:l2)
      if (present(cos_zenith_angle)) mu = cos_zenith_angle(l1:l2)
      if (present(solar_irrad)) sun = solar_irrad(l1:l2)
      diag%flux_up(1:, 0:) => flux_up(l1:l2, :)
      diag%flux_down(1:, 0:) => flux_down(l1:l2, :)
      diag%heating_rate(1:, 1:) => heating_rate(l1:l2, :)
      diag%flux_up_clear(1:, 0:) => flux_up_clear(l1:l2, :)
      diag%flux_down_clear(1:, 0:) => flux_down_clear(l1:l2, :)
      if (is_sw .and. present(flux_direct)) diag%flux_direct(1:, 0:) => flux_direct(l1:l2, :)
      if (l_band_fluxes /= 0_c_int32_t) then
        diag%flux_up_band(1:, 0:, 1:) => flux_up_band(l1:l2, :, :)
        diag%flux_down_band(1:, 0:, 1:) => flux_down_band(l1:l2, :, :)
        if (is_sw .and. present(flux_direct_band)) diag%flux_direct_band(1:, 0:, 1:) => flux_direct_band(l1:l2, :, :)
      end if
      ! McICA with no active cloud in the block runs as homogeneous cloud:
      ! SOCRATES's cloud_gen returns at k_top == 0 with cld%n_subcol_cld unset.
      has_any_cloud = .false.
      if (use_mcica) has_any_cloud = any(cloud_frac(l1:l2, :) > 0.001_c_double .and. &
        (liq_frac(l1:l2, :) + ice_frac(l1:l2, :)) > 0.0_c_double)

      if (.not. use_clouds) then
        call invoke_runes(h, n, nl, diag, i_source, is_sw, &
          p_layer(l1:l2, :), t_layer(l1:l2, :), p_level(l1:l2, :), t_level(l1:l2, :), mass(l1:l2, :), &
          density(l1:l2, :), layer_heat_capacity(l1:l2, :), gas_mmr(l1:l2, :, :), int(n_gas_ids), &
          albedo_dir(l1:l2, :), albedo_diff(l1:l2, :), ip_cloud_off, &
          t_ground = tg, cos_zenith_angle = mu, solar_irrad = sun)
      else if (use_mcica .and. has_any_cloud) then
        call invoke_runes(h, n, nl, diag, i_source, is_sw, &
          p_layer(l1:l2, :), t_layer(l1:l2, :), p_level(l1:l2, :), t_level(l1:l2, :), mass(l1:l2, :), &
          density(l1:l2, :), layer_heat_capacity(l1:l2, :), gas_mmr(l1:l2, :, :), int(n_gas_ids), &
          albedo_dir(l1:l2, :), albedo_diff(l1:l2, :), i_cloud_repr, &
          t_ground = tg, cos_zenith_angle = mu, solar_irrad = sun, &
          i_overlap = i_overlap, i_inhom = i_inhom, i_st_water = i_st_water, &
          i_st_ice = i_st_ice, i_drop_re = ip_re_external, &
          cloud_vertical_decorr = real(cloud_vertical_decorr, RealExt), rand_seed = int(rand_seed(l1:l2)), &
          cloud_frac = cloud_frac(l1:l2, :), liq_frac = liq_frac(l1:l2, :), ice_frac = ice_frac(l1:l2, :), &
          liq_mmr = liq_mmr(l1:l2, :), ice_mmr = ice_mmr(l1:l2, :), liq_dim = liq_dim(l1:l2, :), &
          ice_dim = ice_dim(l1:l2, :), mcica_data = slots(h)%mcica)
      else
        call invoke_runes(h, n, nl, diag, i_source, is_sw, &
          p_layer(l1:l2, :), t_layer(l1:l2, :), p_level(l1:l2, :), t_level(l1:l2, :), mass(l1:l2, :), &
          density(l1:l2, :), layer_heat_capacity(l1:l2, :), gas_mmr(l1:l2, :, :), int(n_gas_ids), &
          albedo_dir(l1:l2, :), albedo_diff(l1:l2, :), i_cloud_repr, &
          t_ground = tg, cos_zenith_angle = mu, solar_irrad = sun, &
          i_overlap = i_overlap, i_inhom = ip_homogeneous, i_st_water = i_st_water, &
          i_st_ice = i_st_ice, i_drop_re = ip_re_external, &
          cloud_vertical_decorr = real(cloud_vertical_decorr, RealExt), &
          cloud_frac = cloud_frac(l1:l2, :), liq_frac = liq_frac(l1:l2, :), ice_frac = ice_frac(l1:l2, :), &
          liq_mmr = liq_mmr(l1:l2, :), ice_mmr = ice_mmr(l1:l2, :), liq_dim = liq_dim(l1:l2, :), &
          ice_dim = ice_dim(l1:l2, :))
      end if
    end subroutine run_block
  end subroutine call_runes

  subroutine socrates_longwave(handle, n_profile, n_layer, n_band, n_gas_ids, &
      p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr, &
      t_ground, surface_albedo, &
      cloud_options, cloud_vertical_decorr, rand_seed, &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, &
      l_band_fluxes, flux_up, flux_down, heating_rate, &
      flux_up_clear, flux_down_clear, heating_rate_clear, &
      flux_up_band, flux_down_band, &
      status, message, message_len) bind(c)
    integer(c_int32_t), intent(in) :: handle, n_profile, n_layer, n_band, n_gas_ids
    real(c_double), intent(in) :: p_layer(n_profile, n_layer), t_layer(n_profile, n_layer)
    real(c_double), intent(in) :: p_level(n_profile, n_layer + 1), t_level(n_profile, n_layer + 1)
    real(c_double), intent(in) :: mass(n_profile, n_layer), density(n_profile, n_layer)
    real(c_double), intent(in) :: cp(n_profile, n_layer)
    real(c_double), intent(in) :: gas_mmr(n_profile, n_layer, n_gas_ids)
    real(c_double), intent(in) :: t_ground(n_profile)
    real(c_double), intent(in) :: surface_albedo(n_profile, n_band)
    integer(c_int32_t), intent(in) :: cloud_options(5)
    real(c_double), intent(in) :: cloud_vertical_decorr
    integer(c_int32_t), intent(in) :: rand_seed(n_profile)
    real(c_double), intent(in), dimension(n_profile, n_layer) :: &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim
    integer(c_int32_t), intent(in) :: l_band_fluxes
    real(c_double), intent(out), target :: flux_up(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: heating_rate(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_clear(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down_clear(n_profile, 0:n_layer)
    real(c_double), intent(out) :: heating_rate_clear(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_band(n_profile, 0:n_layer, n_band)
    real(c_double), intent(out), target :: flux_down_band(n_profile, 0:n_layer, n_band)
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    call call_runes('SOCRATES_LONGWAVE', .false., handle, n_profile, n_layer, n_band, n_gas_ids, &
      p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr, &
      surface_albedo, surface_albedo, &
      cloud_options, cloud_vertical_decorr, rand_seed, &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, &
      l_band_fluxes, flux_up, flux_down, heating_rate, &
      flux_up_clear, flux_down_clear, heating_rate_clear, &
      flux_up_band, flux_down_band, status, message, message_len, &
      t_ground = t_ground)
  end subroutine socrates_longwave

  subroutine socrates_shortwave(handle, n_profile, n_layer, n_band, n_gas_ids, &
      p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr, &
      cos_zenith_angle, solar_irrad, albedo_dir, albedo_diff, &
      cloud_options, cloud_vertical_decorr, rand_seed, &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, &
      l_band_fluxes, flux_up, flux_down, flux_direct, heating_rate, &
      flux_up_clear, flux_down_clear, heating_rate_clear, &
      flux_up_band, flux_down_band, flux_direct_band, &
      status, message, message_len) bind(c)
    integer(c_int32_t), intent(in) :: handle, n_profile, n_layer, n_band, n_gas_ids
    real(c_double), intent(in) :: p_layer(n_profile, n_layer), t_layer(n_profile, n_layer)
    real(c_double), intent(in) :: p_level(n_profile, n_layer + 1), t_level(n_profile, n_layer + 1)
    real(c_double), intent(in) :: mass(n_profile, n_layer), density(n_profile, n_layer)
    real(c_double), intent(in) :: cp(n_profile, n_layer)
    real(c_double), intent(in) :: gas_mmr(n_profile, n_layer, n_gas_ids)
    real(c_double), intent(in) :: cos_zenith_angle(n_profile), solar_irrad(n_profile)
    real(c_double), intent(in) :: albedo_dir(n_profile, n_band), albedo_diff(n_profile, n_band)
    integer(c_int32_t), intent(in) :: cloud_options(5)
    real(c_double), intent(in) :: cloud_vertical_decorr
    integer(c_int32_t), intent(in) :: rand_seed(n_profile)
    real(c_double), intent(in), dimension(n_profile, n_layer) :: &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim
    integer(c_int32_t), intent(in) :: l_band_fluxes
    real(c_double), intent(out), target :: flux_up(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_direct(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: heating_rate(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_clear(n_profile, 0:n_layer)
    real(c_double), intent(out), target :: flux_down_clear(n_profile, 0:n_layer)
    real(c_double), intent(out) :: heating_rate_clear(n_profile, n_layer)
    real(c_double), intent(out), target :: flux_up_band(n_profile, 0:n_layer, n_band)
    real(c_double), intent(out), target :: flux_down_band(n_profile, 0:n_layer, n_band)
    real(c_double), intent(out), target :: flux_direct_band(n_profile, 0:n_layer, n_band)
    integer(c_int32_t), intent(out) :: status
    character(kind=c_char), intent(out) :: message(*)
    integer(c_int32_t), intent(inout) :: message_len

    call call_runes('SOCRATES_SHORTWAVE', .true., handle, n_profile, n_layer, n_band, n_gas_ids, &
      p_layer, t_layer, p_level, t_level, mass, density, cp, gas_mmr, &
      albedo_dir, albedo_diff, &
      cloud_options, cloud_vertical_decorr, rand_seed, &
      cloud_frac, liq_frac, ice_frac, liq_mmr, ice_mmr, liq_dim, ice_dim, &
      l_band_fluxes, flux_up, flux_down, heating_rate, &
      flux_up_clear, flux_down_clear, heating_rate_clear, &
      flux_up_band, flux_down_band, status, message, message_len, &
      cos_zenith_angle = cos_zenith_angle, solar_irrad = solar_irrad, &
      flux_direct = flux_direct, flux_direct_band = flux_direct_band)
  end subroutine socrates_shortwave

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
