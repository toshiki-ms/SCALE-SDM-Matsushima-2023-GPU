program make_profile
  use scale
  use scale_precision
  use scale_io
  use scale_const, only: &
     PRE00 => CONST_PRE00, &
     Rdry  => CONST_Rdry,  &
     Rvap  => CONST_Rvap,  &
     CPdry => CONST_CPdry, &
     LHV0 => CONST_LHV0, &
     TEM00 => CONST_TEM00
  use scale_atmos_hydrometeor, only: &
     CPvap => CP_VAPOR, &
     ATMOS_HYDROMETEOR_setup
  use scale_io, only: &
     IO_get_available_fid
  use scale_atmos_saturation, only: &
     ATMOS_SATURATION_setup, &
     ATMOS_SATURATION_tdew_liq, &
     ATMOS_SATURATION_pote, &
     ATMOS_SATURATION_psat_liq
  implicit none

  character(len=H_LONG) :: ENV_OUT_SOUNDING_file = "sounding.txt"

  integer,parameter :: npin=409
  real(RP) :: press(npin), temp(npin), zin(npin), relhum(npin), vap(npin), uu(npin), vv(npin), theta(npin)

  real(RP) :: CPtot, Rtot

  real(RP) :: a, b, c, d, e
  real(RP) :: cap, capi
  real(RP) :: offset
  real(RP) :: a1, a2, a6, a7, a8, a9, a10, a11, a12
  real(RP) :: esw, qv, qdry, es2

  integer :: i, k
  integer :: ierr, fid

  call SCALE_init

  call ATMOS_HYDROMETEOR_setup
  call ATMOS_SATURATION_setup

  a =   Rdry / Rvap
  c =   LHV0 / CPdry
  d =   LHV0 / Rvap
  e = -CPdry / Rdry

  cap = Rdry / CPdry
  capi=1.0_RP/cap

  open(22,file='x7221545.adjdec2',status='old')

!  c skip 15 lines
  do i=1,15
    read(22,*)
  enddo

  offset=0.
  do k=1,npin
    read(22,*) a1, press(k), temp(k), a2, relhum(k), uu(k), vv(k), a6, a7, a8, a9, a10, a11, a12, zin(k)
    if(k.eq.1) offset = zin(k)
    zin(k) = zin(k) - offset
  enddo

  close(22)

  do k = 1, npin
    press(k) = press(k)*1.e2
    temp(k) = temp(k) + TEM00

    call ATMOS_SATURATION_psat_liq( temp(k), esw  )

    es2 = esw * relhum(k) / 100
    ! mass mixing ratio (specific humidity)
    qv = a * es2 /(press(k)-(1-a)*es2)
    qdry = 1 - qv
    vap(k) = qv * 1.0d3

    CPtot = CPdry*qdry + CPvap*qv
    Rtot  = Rdry*qdry + Rvap*qv

    theta(k)=temp(k)*(press(k)/PRE00)**(-Rtot/CPtot)
  enddo

  fid=1

  open( fid,                                 &
    file   = adjustl(trim(ENV_OUT_SOUNDING_file)), &
    form   = 'formatted',                &
    status = 'replace',                      &
    iostat = ierr                        )

  !--- read sounding file till end
  !read(fid,*) SFC_PRES, SFC_THETA, SFC_QV
  !write(fid,*) press(1), theta(1), vap(1)
  write(fid,*) real(press(1)/100), real(theta(1)), real(vap(1))

  !if( IO_L ) write(IO_FID_LOG,*) '+++ Surface pressure [hPa]',     SFC_PRES
  !if( IO_L ) write(IO_FID_LOG,*) '+++ Surface pot. temp  [K]',     SFC_THETA
  !if( IO_L ) write(IO_FID_LOG,*) '+++ Surface water vapor [g/kg]', SFC_QV

  do k = 1, npin
     !write(fid,*,iostat=ierr) real(zin(k),SP), real(theta(k),SP), real(vap(k),SP), real(uu(k),SP), real(vv(k),SP)
     write(fid,*,iostat=ierr) real(zin(k),SP), real(theta(k),SP), real(vap(k),SP), 0.0_SP, 0.0_SP
  enddo

  call SCALE_finalize

end program make_profile
