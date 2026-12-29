! Minimal C-callable validation harness around SOCRATES RUNES.
! Loads a spectral file into a module-owned StrSpecData object (one each for
! SW and LW) and returns clear-sky fluxes. The named spectrum_array slots of
! socrates_set_spectrum are never used: re-reading a file into a used slot does
! not deallocate it, so a larger file would overrun the smaller arrays.
module soc_harness
use iso_c_binding
use realtype_rd, only: RealExt
use def_spectrum, only: StrSpecData, deallocate_spectrum
use rad_pcf, only: ip_overlap_k_eqv_scl, ip_overlap_random, &
  ip_overlap_random_resort_rebin
use socrates_runes, only: runes, StrDiag, ip_source_illuminate, ip_source_thermal
use socrates_set_spectrum, only: set_spectrum
implicit none
type(StrSpecData), save, target :: spec_lw, spec_sw
contains

subroutine h_overlap_codes(k_eqv_scl, random, random_resort_rebin) &
    bind(c, name='h_overlap_codes')
  integer(c_int), intent(out) :: k_eqv_scl, random, random_resort_rebin
  k_eqv_scl = ip_overlap_k_eqv_scl
  random = ip_overlap_random
  random_resort_rebin = ip_overlap_random_resort_rebin
end subroutine h_overlap_codes

subroutine h_set_spectrum(isrc, path_c, path_len) bind(c, name='h_set_spectrum')
  integer(c_int), intent(in) :: isrc, path_len
  character(kind=c_char), intent(in) :: path_c(path_len)
  character(len=path_len) :: path
  type(StrSpecData) :: fresh
  integer :: i
  do i = 1, path_len
    path(i:i) = path_c(i)
  end do
  if (isrc == 1) then
    call deallocate_spectrum(spec_sw)
    spec_sw = fresh  ! restore default-initialised scalars too
    call set_spectrum(spectrum=spec_sw, spectral_file=path, l_all_gases=.true.)
  else
    call deallocate_spectrum(spec_lw)
    spec_lw = fresh  ! restore default-initialised scalars too
    call set_spectrum(spectrum=spec_lw, spectral_file=path, l_all_gases=.true.)
  end if
end subroutine h_set_spectrum

subroutine h_runes(isrc, n_profile, n_layer, n_band, &
    p_layer, t_layer, t_level, mass, density, t_ground, &
    h2o, co2, o3, n2o, ch4, o2, n2, ar, &
    cos_zen, solar_irrad, albedo, i_rayleigh, i_gas_overlap, &
    flux_up, flux_down, flux_up_band, flux_down_band) bind(c, name='h_runes')
  integer(c_int), intent(in) :: isrc, n_profile, n_layer, n_band, i_rayleigh, &
    i_gas_overlap
  real(c_double), intent(in), dimension(n_profile, n_layer) :: p_layer, t_layer, &
    mass, density, h2o, co2, o3, n2o, ch4, o2, n2, ar
  real(c_double), intent(in), dimension(n_profile, 0:n_layer) :: t_level
  real(c_double), intent(in), dimension(n_profile) :: t_ground, cos_zen, solar_irrad, albedo
  real(c_double), intent(out), target, dimension(n_profile, 0:n_layer) :: flux_up, flux_down
  real(c_double), intent(out), target, dimension(n_profile, 0:n_layer, n_band) :: &
    flux_up_band, flux_down_band
  type(StrDiag) :: diag
  real(RealExt), target :: hr(n_profile, n_layer)
  diag%heating_rate => hr
  diag%flux_up => flux_up
  diag%flux_down => flux_down
  diag%flux_up_band => flux_up_band
  diag%flux_down_band => flux_down_band
  if (isrc == 1) then
    call runes(n_profile=n_profile, n_layer=n_layer, diag=diag, &
      spectrum=spec_sw, i_source=ip_source_illuminate, &
      p_layer=p_layer, t_layer=t_layer, mass=mass, density=density, &
      h2o=h2o, co2=co2, o3=o3, n2o=n2o, ch4=ch4, o2=o2, n2=n2, ar=ar, &
      cos_zenith_angle=cos_zen, solar_irrad=solar_irrad, &
      l_grey_albedo=.true., grey_albedo=albedo(1), &
      l_rayleigh=(i_rayleigh /= 0), l_invert=.false., &
      i_gas_overlap=i_gas_overlap)
  else
    call runes(n_profile=n_profile, n_layer=n_layer, diag=diag, &
      spectrum=spec_lw, i_source=ip_source_thermal, &
      p_layer=p_layer, t_layer=t_layer, t_level=t_level, t_ground=t_ground, &
      mass=mass, density=density, &
      h2o=h2o, co2=co2, o3=o3, n2o=n2o, ch4=ch4, o2=o2, n2=n2, ar=ar, &
      l_grey_albedo=.true., grey_albedo=albedo(1), l_invert=.false., &
      i_gas_overlap=i_gas_overlap)
  end if
end subroutine h_runes

end module soc_harness
