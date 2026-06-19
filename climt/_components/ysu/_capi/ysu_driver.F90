!----------------------------------------------------------------------
! ysu_driver.F90
!
! Standalone driver that builds synthetic, physically-plausible edge-case
! atmospheric column profiles, dumps every scheme INPUT to
! <dumpdir>/<scenario>_inputs/, then calls the instrumented YSU scheme
! (ysuvdif_instr_run) which writes per-stage intermediate arrays to
! <dumpdir>/<scenario>/.
!
! Vertical convention: BTT (bottom-to-top), k=1 = surface, matching the
! CCPP/GFS source. We do NOT reorder.
!
! Scenarios:
!   unstable     - strong surface heating, br<0  (convective PBL)
!   stable       - surface cooling,        br>0  (stable PBL)
!   cloudy       - cloud water at upper levels -> top-down PBL mixing
!   ocean        - landmask=0 (ocean roughness/branch) with modest heating
!   multitracer  - distinct specific profiles per tracer
!
! Base-state analytic profiles (functions of height z [m], k=1..km):
!   Geometric mid-layer heights: za(k) = z0 + dz*(k-1) + 0.5*dz, dz=300 m, z0=0
!     interface heights zi(k) = dz*(k-1)        (k=1..km+1)
!   Temperature:   two-layer lapse to give a near-neutral well-mixed lower
!                  layer (so the convective PBL branch can deepen) capped by
!                  a stable free atmosphere:
!                    z <= zmix (1800 m): lapse_ml = 9.0e-3 K/m (near dry-adiabatic
!                                        g/cp~9.76e-3 -> theta ~ constant, mixed)
!                    z >  zmix         : lapse_fa = 6.5e-3 K/m (standard stable)
!                  Tsfc=295 K, T clamped >= 180 K aloft.
!   Pressure (hydrostatic-ish, isothermal scale-height H=8000 m):
!     p_mid(k)  = psfc*exp(-za(k)/H)
!     p_int(k)  = psfc*exp(-zi(k)/H)      (k=1..km+1)
!   Exner:         pi2d(k) = (p_mid(k)/p0)**(rd/cp),  p0=1.0e5
!   Geopotential:  phil(k) = g*za(k) ; phii(k) = g*zi(k)
!   Humidity:      q(k) = qsfc*exp(-za(k)/Hq), qsfc=1.2e-2 kg/kg, Hq=3000 m
!   Winds:         u(k) = 2 + 0.5e-3*za(k) ; v(k) = 1.0 (modest shear)
!   Radiation:     swh=hlw=0 (no radiative heating except cloudy LW test)
!----------------------------------------------------------------------
program ysu_driver
  use machine, only : kind_phys
  use ysuvdif_instr, only : ysuvdif_instr_run
  use ysu_dump
  implicit none

  integer, parameter :: im=4, km=30, ntrac=3, ndiff=3, ntcw=2, ntiw=3
  integer, parameter :: ntoz=0, ntqv=1

  ! physical constants (standard values, see brief)
  real(kind=kind_phys), parameter :: g=9.81_kind_phys, rd=287.05_kind_phys
  real(kind=kind_phys), parameter :: cp=1004.6_kind_phys, rv=461.5_kind_phys
  real(kind=kind_phys), parameter :: ep1=rv/rd-1.0_kind_phys      ! ~0.6077
  real(kind=kind_phys), parameter :: ep2=rd/rv                    ! ~0.622
  real(kind=kind_phys), parameter :: xlv=2.5e6_kind_phys
  real(kind=kind_phys), parameter :: karman=0.4_kind_phys
  real(kind=kind_phys), parameter :: dt=300.0_kind_phys
  real(kind=kind_phys), parameter :: p0=1.0e5_kind_phys

  ! input arrays (intent(in) to the scheme)
  real(kind=kind_phys) :: ux(im,km), vx(im,km), tx(im,km)
  real(kind=kind_phys) :: qx(im,km,ntrac)
  real(kind=kind_phys) :: p2d(im,km), pi2d(im,km), phil(im,km)
  real(kind=kind_phys) :: swh(im,km), hlw(im,km)
  real(kind=kind_phys) :: p2di(im,km+1), phii(im,km+1)
  real(kind=kind_phys) :: xmu(im), psfcpa(im), zorl(im), stress(im)
  real(kind=kind_phys) :: psim(im), psih(im)
  real(kind=kind_phys) :: heat(im), evap(im), wspd(im), br(im)
  real(kind=kind_phys) :: u10(im), v10(im)
  integer              :: landmask(im)

  ! output arrays (intent(out))
  real(kind=kind_phys) :: hpbl(im)
  real(kind=kind_phys) :: dusfc(im), dvsfc(im), dtsfc(im), dqsfc(im)
  integer              :: kpbl1d(im)
  real(kind=kind_phys) :: ten_t(im,km), ten_u(im,km), ten_v(im,km)
  real(kind=kind_phys) :: ten_q(im,km,ntrac)

  ! CCPP plumbing dummies (all dtend blocks are guarded off)
  logical :: lssav, ldiag3d, qdiag3d, flag_for_pbl_generic_tend
  integer :: dtidx(1,1)
  real(kind=kind_phys) :: dtend(1,1,1)
  integer :: index_of_temperature, index_of_x_wind, index_of_y_wind
  integer :: index_of_process_pbl
  character(len=256) :: errmsg
  integer :: errflg

  character(len=512) :: dumpdir
  integer :: i, k, n

  call get_command_argument(1, dumpdir)
  if (len_trim(dumpdir) == 0) dumpdir = 'ysu_fixtures'

  ! constant plumbing values (never trigger dtend output)
  lssav=.false.; ldiag3d=.false.; qdiag3d=.false.
  flag_for_pbl_generic_tend=.false.
  dtidx(1,1)=0; dtend(1,1,1)=0.0_kind_phys
  index_of_temperature=1; index_of_x_wind=1
  index_of_y_wind=1; index_of_process_pbl=1

  !=================================================================
  ! scenario: unstable  (strong surface heating, br<0)
  !=================================================================
  call set_base_state()
  do i=1,im
    landmask(i)=1                 ! land
    heat(i)=0.20_kind_phys        ! K m/s, strong sensible heat flux
    evap(i)=1.0e-4_kind_phys      ! kg/kg m/s, moisture flux
    br(i)=-2.0_kind_phys          ! negative bulk Richardson -> unstable
    stress(i)=0.10_kind_phys      ! ustar^2 -> ust ~ 0.32 m/s
    wspd(i)=6.0_kind_phys
    psim(i)=-1.0_kind_phys        ! unstable similarity functions
    psih(i)=-1.0_kind_phys
    zorl(i)=15.0_kind_phys        ! cm -> znt=0.15 m (land)
  enddo
  call run_scenario('unstable')

  !=================================================================
  ! scenario: stable  (surface cooling, br>0)
  !=================================================================
  call set_base_state()
  do i=1,im
    landmask(i)=1
    heat(i)=-0.02_kind_phys       ! negative sensible heat flux (cooling)
    evap(i)=0.0_kind_phys
    br(i)=0.5_kind_phys           ! positive bulk Richardson -> stable
    stress(i)=0.02_kind_phys
    wspd(i)=4.0_kind_phys
    psim(i)=2.0_kind_phys         ! stable similarity functions
    psih(i)=2.0_kind_phys
    zorl(i)=10.0_kind_phys
  enddo
  call run_scenario('stable')

  !=================================================================
  ! scenario: cloudy  (cloud water aloft -> top-down PBL mixing)
  !=================================================================
  call set_base_state()
  ! Cloud-topped convective PBL: place a cloud-water layer near the PBL top
  ! (k=2..5, ~0.45-1.35 km) so that level k=kpbl-1 holds cloud water and the
  ! top-down (radiatively driven) entrainment block engages. The block fires
  ! when qx(k,ntcw)+qx(k,ntiw) > 0.01e-3 at k=kpbl-1 and kpbl>=2. Strong
  ! surface heating below keeps the PBL deep enough (kpbl>=3).
  do i=1,im
    do k=2,5
      qx(i,k,ntcw)=1.0e-3_kind_phys   ! 1 g/kg cloud water > 0.01e-3 threshold
    enddo
    ! longwave cooling through the cloud layer to drive radsum (top-down)
    do k=2,5
      hlw(i,k)=-5.0e-4_kind_phys      ! K/s radiative cooling
    enddo
    landmask(i)=1
    heat(i)=0.18_kind_phys
    evap(i)=8.0e-5_kind_phys
    br(i)=-1.5_kind_phys
    stress(i)=0.08_kind_phys
    wspd(i)=5.0_kind_phys
    psim(i)=-0.9_kind_phys
    psih(i)=-0.9_kind_phys
    zorl(i)=12.0_kind_phys
  enddo
  call run_scenario('cloudy')

  !=================================================================
  ! scenario: ocean  (landmask=0; ocean roughness branch)
  !=================================================================
  call set_base_state()
  do i=1,im
    landmask(i)=0                 ! ocean
    heat(i)=0.08_kind_phys
    evap(i)=8.0e-5_kind_phys
    br(i)=-0.8_kind_phys
    stress(i)=0.04_kind_phys
    wspd(i)=7.0_kind_phys
    psim(i)=-0.8_kind_phys
    psih(i)=-0.8_kind_phys
    zorl(i)=0.02_kind_phys        ! cm -> znt=2e-4 m (smooth ocean)
  enddo
  call run_scenario('ocean')

  !=================================================================
  ! scenario: multitracer  (distinct profiles per tracer)
  !=================================================================
  call set_base_state()
  do i=1,im
    do k=1,km
      ! tracer 1 = water vapor (already set in base state)
      ! tracer 2 (ntcw) = cloud water: thin layer
      qx(i,k,2)=2.0e-4_kind_phys*exp(-za_loc(k)/4000.0_kind_phys)
      ! tracer 3 (ntiw) = ice/other: distinct decay
      qx(i,k,3)=5.0e-5_kind_phys*exp(-za_loc(k)/6000.0_kind_phys)
    enddo
    landmask(i)=1
    heat(i)=0.10_kind_phys
    evap(i)=5.0e-5_kind_phys
    br(i)=-1.0_kind_phys
    stress(i)=0.05_kind_phys
    wspd(i)=5.5_kind_phys
    psim(i)=-0.7_kind_phys
    psih(i)=-0.7_kind_phys
    zorl(i)=12.0_kind_phys
  enddo
  call run_scenario('multitracer')

  write(*,'(a)') 'ysu_driver: all scenarios generated.'

contains

  !-- mid-layer height for level k (m), shared analytic grid --------
  pure function za_loc(k) result(z)
    integer, intent(in) :: k
    real(kind=kind_phys) :: z
    real(kind=kind_phys), parameter :: dz=300.0_kind_phys
    z = dz*real(k-1,kind_phys) + 0.5_kind_phys*dz
  end function za_loc

  !-- interface height for level k (m), k=1..km+1 -------------------
  pure function zi_loc(k) result(z)
    integer, intent(in) :: k
    real(kind=kind_phys) :: z
    real(kind=kind_phys), parameter :: dz=300.0_kind_phys
    z = dz*real(k-1,kind_phys)
  end function zi_loc

  !-- fill all input arrays with the documented base-state profiles -
  subroutine set_base_state()
    real(kind=kind_phys), parameter :: Tsfc=295.0_kind_phys
    real(kind=kind_phys), parameter :: lapse_ml=9.0e-3_kind_phys
    real(kind=kind_phys), parameter :: lapse_fa=6.5e-3_kind_phys
    real(kind=kind_phys), parameter :: zmix=1800.0_kind_phys
    real(kind=kind_phys), parameter :: psfc=1.0e5_kind_phys
    real(kind=kind_phys), parameter :: Hscale=8000.0_kind_phys
    real(kind=kind_phys), parameter :: qsfc=1.2e-2_kind_phys
    real(kind=kind_phys), parameter :: Hq=3000.0_kind_phys
    real(kind=kind_phys) :: z, T, Tmix

    Tmix = Tsfc - lapse_ml*zmix     ! temperature at top of mixed layer
    do i=1,im
      do k=1,km
        z = za_loc(k)
        if (z <= zmix) then
          T = Tsfc - lapse_ml*z
        else
          T = Tmix - lapse_fa*(z-zmix)
        endif
        T = max(T, 180.0_kind_phys)
        tx(i,k)   = T
        p2d(i,k)  = psfc*exp(-z/Hscale)
        pi2d(i,k) = (p2d(i,k)/p0)**(rd/cp)
        phil(i,k) = g*z
        ux(i,k)   = 2.0_kind_phys + 0.5e-3_kind_phys*z
        vx(i,k)   = 1.0_kind_phys
        swh(i,k)  = 0.0_kind_phys
        hlw(i,k)  = 0.0_kind_phys
        qx(i,k,1) = qsfc*exp(-z/Hq)   ! water vapor (ntqv=1)
        qx(i,k,2) = 0.0_kind_phys     ! cloud water (ntcw=2) default 0
        qx(i,k,3) = 0.0_kind_phys     ! ice         (ntiw=3) default 0
      enddo
      do k=1,km+1
        z = zi_loc(k)
        p2di(i,k) = psfc*exp(-z/Hscale)
        phii(i,k) = g*z
      enddo
      psfcpa(i) = psfc
      xmu(i)    = 1.0_kind_phys      ! cosine zenith / radiation weight
      u10(i)    = ux(i,1)
      v10(i)    = vx(i,1)
    enddo
    ! surface/forcing fields set per-scenario by caller; init benign
    do i=1,im
      heat(i)=0.0_kind_phys; evap(i)=0.0_kind_phys
      br(i)=0.0_kind_phys;   wspd(i)=5.0_kind_phys
      stress(i)=0.05_kind_phys; psim(i)=0.0_kind_phys; psih(i)=0.0_kind_phys
      zorl(i)=10.0_kind_phys; landmask(i)=1
    enddo
  end subroutine set_base_state

  !-- dump every input (+ scalars/dims) then run the scheme ---------
  subroutine run_scenario(scen)
    character(len=*), intent(in) :: scen
    call dump_inputs(trim(dumpdir), scen)
    ! zero outputs before the run
    hpbl=0.0_kind_phys; dusfc=0.0_kind_phys; dvsfc=0.0_kind_phys
    dtsfc=0.0_kind_phys; dqsfc=0.0_kind_phys; kpbl1d=0
    ten_t=0.0_kind_phys; ten_u=0.0_kind_phys; ten_v=0.0_kind_phys
    ten_q=0.0_kind_phys
    errmsg=''; errflg=0
    call ysuvdif_instr_run(trim(dumpdir), scen,                              &
         im,km,ux,vx,tx,qx,p2d,p2di,pi2d,karman,                            &
         swh,hlw,xmu,ntrac,ndiff,ntcw,ntiw,                                 &
         phii,phil,psfcpa,                                                  &
         zorl,stress,hpbl,psim,psih,                                        &
         landmask,heat,evap,wspd,br,                                        &
         g,rd,cp,rv,ep1,ep2,xlv,                                            &
         dusfc,dvsfc,dtsfc,dqsfc,                                           &
         dt,kpbl1d,u10,v10,lssav,ldiag3d,qdiag3d,                           &
         flag_for_pbl_generic_tend,ntoz,ntqv,dtend,dtidx,                   &
         index_of_temperature,index_of_x_wind,index_of_y_wind,             &
         index_of_process_pbl,ten_t,ten_u,ten_v,ten_q,errmsg,errflg)
    if (errflg /= 0) then
      write(*,'(a,a,a,a)') 'WARNING scenario ', scen, ' errmsg=', trim(errmsg)
    endif
    write(*,'(a,a,a,i0,a,es12.5)') 'scenario ', scen, &
         ': kpbl1d(1)=', kpbl1d(1), ' hpbl(1)=', hpbl(1)
  end subroutine run_scenario

  !-- dump all inputs + scalars/dims to <dir>/<scen>_inputs/ --------
  subroutine dump_inputs(d, s)
    character(len=*), intent(in) :: d, s
    real(kind=kind_phys) :: sc(1)
    integer :: iv(1)
    call dump_open(d, trim(s)//'_inputs')
    call dump_r2('ux',ux,im,km); call dump_r2('vx',vx,im,km)
    call dump_r2('tx',tx,im,km); call dump_r3('qx',qx,im,km,ntrac)
    call dump_r2('p2d',p2d,im,km); call dump_r2('p2di',p2di,im,km+1)
    call dump_r2('pi2d',pi2d,im,km); call dump_r2('phii',phii,im,km+1)
    call dump_r2('phil',phil,im,km); call dump_r2('swh',swh,im,km)
    call dump_r2('hlw',hlw,im,km); call dump_r1('xmu',xmu,im)
    call dump_r1('psfcpa',psfcpa,im); call dump_r1('zorl',zorl,im)
    call dump_r1('stress',stress,im); call dump_r1('psim',psim,im)
    call dump_r1('psih',psih,im); call dump_i1('landmask',landmask,im)
    call dump_r1('heat',heat,im); call dump_r1('evap',evap,im)
    call dump_r1('wspd',wspd,im); call dump_r1('br',br,im)
    call dump_r1('u10',u10,im); call dump_r1('v10',v10,im)
    ! scalars as 1-element arrays
    sc(1)=karman; call dump_r1('karman',sc,1)
    sc(1)=g;      call dump_r1('g',sc,1)
    sc(1)=rd;     call dump_r1('rd',sc,1)
    sc(1)=cp;     call dump_r1('cp',sc,1)
    sc(1)=rv;     call dump_r1('rv',sc,1)
    sc(1)=ep1;    call dump_r1('ep1',sc,1)
    sc(1)=ep2;    call dump_r1('ep2',sc,1)
    sc(1)=xlv;    call dump_r1('xlv',sc,1)
    sc(1)=dt;     call dump_r1('dt',sc,1)
    ! integer dims as 1-element arrays
    iv(1)=im;     call dump_i1('im',iv,1)
    iv(1)=km;     call dump_i1('km',iv,1)
    iv(1)=ntrac;  call dump_i1('ntrac',iv,1)
    iv(1)=ndiff;  call dump_i1('ndiff',iv,1)
    iv(1)=ntcw;   call dump_i1('ntcw',iv,1)
    iv(1)=ntiw;   call dump_i1('ntiw',iv,1)
    iv(1)=ntoz;   call dump_i1('ntoz',iv,1)
    iv(1)=ntqv;   call dump_i1('ntqv',iv,1)
    call dump_close()
  end subroutine dump_inputs

end program ysu_driver
