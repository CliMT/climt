! C interface to ysuvdif_run for climt_fortran (see README).
!
! Arrays are (ncol, nlev) here, which is climt's (nlev, ncol) in C order, so
! nothing is transposed. Levels count upward from the ground.
subroutine ysu_columns(ncol, nlev, ntrac, ux, vx, tx, qx, p2d, p2di, pi2d, phil, phii, &
                       swh, hlw, psfcpa, stress, zorl, psim, psih, heat, evap, wspd, br, &
                       g, rd, cp, rv, xlv, karman, dt, topdown, &
                       ten_t, ten_u, ten_v, ten_q, hpbl, kpbl1d, errflg, message) &
                       bind(c, name="ysu_columns")
  use iso_c_binding, only : c_int32_t, c_double, c_char
  use machine, only : kind_phys
  use ysuvdif, only : ysuvdif_run
  implicit none

  integer(c_int32_t), intent(in) :: ncol, nlev, ntrac, topdown
  real(c_double), intent(in) :: ux(ncol, nlev), vx(ncol, nlev), tx(ncol, nlev)
  real(c_double), intent(in) :: qx(ncol, nlev, ntrac)
  real(c_double), intent(in) :: p2d(ncol, nlev), p2di(ncol, nlev + 1), pi2d(ncol, nlev)
  real(c_double), intent(in) :: phil(ncol, nlev), phii(ncol, nlev + 1)
  real(c_double), intent(in) :: swh(ncol, nlev), hlw(ncol, nlev)
  real(c_double), intent(in) :: psfcpa(ncol), stress(ncol), zorl(ncol), psim(ncol), psih(ncol)
  real(c_double), intent(in) :: heat(ncol), evap(ncol), wspd(ncol), br(ncol)
  real(c_double), intent(in) :: g, rd, cp, rv, xlv, karman, dt
  real(c_double), intent(out) :: ten_t(ncol, nlev), ten_u(ncol, nlev), ten_v(ncol, nlev)
  real(c_double), intent(out) :: ten_q(ncol, nlev, ntrac)
  real(c_double), intent(out) :: hpbl(ncol)
  integer(c_int32_t), intent(out) :: kpbl1d(ncol), errflg
  character(kind=c_char), intent(out) :: message(256)

  ! Every column is land: the ocean's own critical Richardson number needs the
  ! 10 m wind, which is not passed. xmu = 1 takes swh as given.
  integer :: landmask(ncol), kpbl(ncol), dtidx(1, 1), i
  real(kind_phys) :: xmu(ncol), u10(ncol), v10(ncol), dtend(1, 1, 1)
  real(kind_phys) :: dusfc(ncol), dvsfc(ncol), dtsfc(ncol), dqsfc(ncol)
  character(len=256) :: errmsg

  landmask = 1
  xmu = 1.0
  u10 = 0.0
  v10 = 0.0
  dtidx = 0
  dtend = 0.0

  ! ntcw = 2 and ntiw = 3: vapour, cloud liquid and cloud ice come first.
  ! ndiff = ntrac: every tracer is mixed.
  call ysuvdif_run(ncol, nlev, ux, vx, tx, qx, p2d, p2di, pi2d, karman, &
                   swh, hlw, xmu, ntrac, ntrac, 2, 3, &
                   phii, phil, psfcpa, &
                   zorl, stress, hpbl, psim, psih, &
                   landmask, heat, evap, wspd, br, &
                   g, rd, cp, rv, rv / rd - 1.0, rd / rv, xlv, &
                   dusfc, dvsfc, dtsfc, dqsfc, &
                   dt, kpbl, u10, v10, .false., .false., .false., &
                   .false., 0, 1, dtend, dtidx, &
                   1, 1, 1, &
                   1, ten_t, ten_u, ten_v, ten_q, topdown, errmsg, errflg)

  kpbl1d = kpbl
  do i = 1, 256
    message(i) = errmsg(i:i)
  end do
end subroutine ysu_columns
