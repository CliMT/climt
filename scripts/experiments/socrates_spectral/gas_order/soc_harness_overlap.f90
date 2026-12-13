! Minimal C-callable test harness around SOCRATES RUNES.
! Validation-only: loads a spectral file and returns clear-sky fluxes.
module soc_harness
use iso_c_binding
use realtype_rd, only: RealExt
use socrates_runes, only: runes, StrDiag, ip_source_illuminate, ip_source_thermal
use socrates_set_spectrum, only: set_spectrum
implicit none
integer :: g_overlap = 4
contains
subroutine h_set_overlap(i) bind(c, name='h_set_overlap')
  integer(c_int), value :: i
  g_overlap = i
end subroutine h_set_overlap


subroutine h_set_spectrum(isrc, path_c, path_len) bind(c, name='h_set_spectrum')
  integer(c_int), intent(in) :: isrc, path_len
  character(kind=c_char), intent(in) :: path_c(path_len)
  character(len=path_len) :: path
  integer :: i
  do i = 1, path_len
    path(i:i) = path_c(i)
  end do
  if (isrc == 1) then
    call set_spectrum(spectrum_name='sw', spectral_file=path, l_all_gases=.true.)
  else
    call set_spectrum(spectrum_name='lw', spectral_file=path, l_all_gases=.true.)
  end if
end subroutine h_set_spectrum

subroutine h_runes(isrc, n_profile, n_layer, n_band, &
    p_layer, t_layer, t_level, mass, density, t_ground, &
    h2o, co2, o3, n2o, ch4, o2, n2, &
    cos_zen, solar_irrad, albedo, i_rayleigh, &
    flux_up, flux_down, flux_up_band, flux_down_band) bind(c, name='h_runes')
  integer(c_int), intent(in) :: isrc, n_profile, n_layer, n_band, i_rayleigh
  real(c_double), intent(in), dimension(n_profile, n_layer) :: p_layer, t_layer, &
    mass, density, h2o, co2, o3, n2o, ch4, o2, n2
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
      spectrum_name='sw', i_source=ip_source_illuminate, &
      p_layer=p_layer, t_layer=t_layer, mass=mass, density=density, &
      h2o=h2o, co2=co2, o3=o3, n2o=n2o, ch4=ch4, o2=o2, n2=n2, &
      cos_zenith_angle=cos_zen, solar_irrad=solar_irrad, &
      l_grey_albedo=.true., grey_albedo=albedo(1), &
      l_rayleigh=(i_rayleigh /= 0), l_invert=.false., i_gas_overlap=g_overlap)
  else
    call runes(n_profile=n_profile, n_layer=n_layer, diag=diag, &
      spectrum_name='lw', i_source=ip_source_thermal, &
      p_layer=p_layer, t_layer=t_layer, t_level=t_level, t_ground=t_ground, &
      mass=mass, density=density, &
      h2o=h2o, co2=co2, o3=o3, n2o=n2o, ch4=ch4, o2=o2, n2=n2, &
      l_grey_albedo=.true., grey_albedo=albedo(1), l_invert=.false., i_gas_overlap=g_overlap)
  end if
end subroutine h_runes

end module soc_harness
