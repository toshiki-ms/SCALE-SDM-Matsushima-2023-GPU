#include "sdm_shifta.h"
!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM
!!
!! @par Description
!!          Covert super-droplets to fluid variables
!!
!! - Reference
!!  - Shima et al., 2009:
!!    The super-droplet method for the numerical simulation of clouds and precipitation:
!!    A particle-based and probabilistic microphysics model coupled with a non-hydrostatic model.
!!    Quart. J. Roy. Meteorol. Soc., 135: 1307-1320
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
module m_sdm_sd2fluid
   !$ use omp_lib
   use scale_precision
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_POS, &
      IP_IDX

  implicit none
  private
  public :: sdm_sd2rhow, sdm_sd2rhow_reduction, sdm_sd2rhow_scaling
  public :: sdm_sd2prec
  public :: sdm_flag_cloudy_grids
  public :: sdm_sd2qhqcqr, sdm_sd2nhncnr, sdm_sd2nsd

  interface sdm_sd2prec
     module procedure sdm_sd2prec_rp
     module procedure sdm_sd2prec_ipos
  end interface sdm_sd2prec

contains

!OCL SERIAL
  subroutine sdm_sd2rhow( &
    dim, ivolume,&
    sd_num, idx, sd_n, sd_r, &
    rhow )
    use scale_const, only: &
       rw => CONST_DWATR
    use m_sdm_common, only: &
       ONE_PI
    integer, intent(in) :: dim
    real(RP),intent(in) :: ivolume(dim)
    integer, intent(in) :: sd_num
    integer(IP_IDX), intent(in) :: idx(1:sd_num)
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)
    real(RP_MP), intent(in) :: sd_r(1:sd_num)
    real(RP), intent(out) :: rhow(dim)
    real(IP_ND) :: w(1:sd_num)
    real(RP) :: rhow2(0:dim)
    integer :: i, n

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult
    real(RP_MP) :: rad

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    rhow2(:) = 0.0_RP

    !$omp simd
    do n = 1, sd_num
       i = idx(n)
       if( i==0 ) then
          rad  = 0.0_RP_MP
          mult = 0.0_IP_ND
       else
          rad  = sd_r(n)
          mult = sd_n(n)
       endif
       mult = mult / real(fac_cubed, IP_ND)
       w(n) = mult * rad * rad * rad
    enddo

    do n=1,sd_num
       i = idx(n)
       rhow2(i) = rhow2(i) + w(n)
    enddo

    do n = 1, dim
       rhow(n) = rhow2(n) * 4.0_RP / 3.0_RP * ONE_PI * rw * ivolume(n)
    end do

    return
  end subroutine sdm_sd2rhow

!OCL SERIAL
  subroutine sdm_sd2rhow_reduction( &
    dim, &
    sd_num, idx, sd_n, sd_r, sd_r2, &
    rhow3, rhow4 )
    integer, intent(in) :: dim
    integer, intent(in) :: sd_num
    integer(IP_IDX), intent(in) :: idx(1:sd_num)
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)
    real(RP_MP), intent(in) :: sd_r(1:sd_num)
    real(RP_MP), intent(in) :: sd_r2(1:sd_num)
    real(RP), intent(inout) :: rhow3(0:dim), rhow4(0:dim)
    real(IP_ND) :: w(1:sd_num), w2(1:sd_num)
    integer :: i, n

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult
    real(RP_MP) :: rad, rad2

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    !$omp simd
    do n = 1, sd_num
       i = idx(n)
       if( i==0 ) then
          rad  = 0.0_RP_MP
          rad2 = 0.0_RP_MP
          mult = 0.0_IP_ND
       else
          rad  = sd_r(n)
          rad2 = sd_r2(n)
          mult = sd_n(n)
       endif
       mult  = mult / real(fac_cubed, IP_ND)
       w(n)  = mult * rad  * rad  * rad
       w2(n) = mult * rad2 * rad2 * rad2
    enddo

    do n=1,sd_num
       i = idx(n)
       rhow3(i) = rhow3(i) + w(n)
       rhow4(i) = rhow4(i) + w2(n)
    enddo

    return
 end subroutine sdm_sd2rhow_reduction

!OCL SERIAL
  subroutine sdm_sd2rhow_scaling( &
    dim, ivolume,&
    rhow3, rhow4, &
    rhow, rhow2 )
    use scale_const, only: &
       rw => CONST_DWATR
    use m_sdm_common, only: &
       ONE_PI
    integer, intent(in) :: dim
    real(RP),intent(in) :: ivolume(dim)
    real(RP), intent(in) :: rhow3(0:dim), rhow4(0:dim)
    real(RP), intent(out) :: rhow(dim), rhow2(dim)
    integer :: n

    do n = 1, dim
       rhow(n)  = rhow3(n) * 4.0_RP / 3.0_RP * ONE_PI * rw * ivolume(n)
       rhow2(n) = rhow4(n) * 4.0_RP / 3.0_RP * ONE_PI * rw * ivolume(n)
    end do

    return
 end subroutine sdm_sd2rhow_scaling

!!$!OCL SERIAL
!!$  subroutine sdm_sd2prec_rp( &
!!$     IS, IE, JS, JE, &
!!$     iarea, dt, &
!!$     sd_num, tdsend, ilist, &
!!$     sd_n, sd_r, &
!!$     sd_ri, sd_rj, &
!!$     prec)
!!$    use scale_const, only: &
!!$       rw => CONST_DWATR
!!$    use m_sdm_common, only: &
!!$       ONE_PI, INVALID
!!$
!!$    integer, intent(in) :: IS, IE
!!$    integer, intent(in) :: JS, JE
!!$    real(DP), intent(in) :: dt
!!$    real(RP), intent(in) :: iarea(IS:IE,JS:JE)
!!$    integer, intent(in) :: sd_num
!!$    integer, intent(in) :: tdsend
!!$    integer, intent(in) :: ilist(tdsend)
!!$    integer(IP_ND), intent(in) :: sd_n(1:sd_num)
!!$    real(RP_MP), intent(in) :: sd_r(1:sd_num)
!!$    real(RP_MP), intent(inout) :: sd_ri(1:sd_num)
!!$    real(RP_MP), intent(inout) :: sd_rj(1:sd_num)
!!$    real(RP), intent(out) :: prec(IS:IE,JS:JE)
!!$
!!$    integer :: i, j, n, m
!!$
!!$    ! factorization
!!$    integer(DP) :: fac, fac_cubed
!!$    real(IP_ND) :: mult
!!$    real(IP_ND) :: w(tdsend)
!!$
!!$    ! unit conversion [m to um] factor
!!$    fac = 10**6
!!$    fac_cubed = fac**3
!!$
!!$    prec(:,:) = 0.0_RP
!!$
!!$    !$omp simd
!!$    do m = 1, tdsend
!!$       n = ilist(m)
!!$       mult = real(sd_n(n),kind=IP_ND) / real(fac_cubed,IP_ND)
!!$       w(m) = mult * sd_r(n) * sd_r(n) * sd_r(n)
!!$    enddo
!!$
!!$    do m = 1, tdsend
!!$       n = ilist(m)
!!$       i = int(sd_ri(n)) + 1
!!$       j = int(sd_rj(n)) + 1
!!$       sd_ri(n) = INVALID
!!$       sd_rj(n) = INVALID
!!$       prec(i,j) = prec(i,j) + w(m)
!!$    enddo
!!$
!!$    do j=JS, JE
!!$       do i=IS, IE
!!$          prec(i,j) = prec(i,j) * 4.0_RP / 3.0_RP_MP * ONE_PI * iarea(i,j) * rw / dt
!!$       end do
!!$    end do
!!$
!!$    return
!!$ end subroutine sdm_sd2prec_rp

!OCL SERIAL
  subroutine sdm_sd2prec_ipos( &
     IS, IE, JS, JE, &
     iarea, dt, &
     sd_num, tdsend, ilist, &
     sd_n, sd_r, &
     sd_qi, sd_qj, &
     prec)
    use scale_const, only: &
       rw => CONST_DWATR
    use m_sdm_common, only: &
       ONE_PI, INVALID => INVALID_POS, SHIFT => SHIFT_BITS

    integer, intent(in) :: IS, IE
    integer, intent(in) :: JS, JE
    real(DP), intent(in) :: dt
    real(RP), intent(in) :: iarea(IS:IE,JS:JE)
    integer, intent(in) :: sd_num
    integer, intent(in) :: tdsend
    integer, intent(in) :: ilist(tdsend)
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)
    real(RP_MP), intent(in) :: sd_r(1:sd_num)
    integer(IP_POS), intent(inout) :: sd_qi(1:sd_num)
    integer(IP_POS), intent(inout) :: sd_qj(1:sd_num)
    real(RP), intent(out) :: prec(IS:IE,JS:JE)

    integer :: i, j, n, m

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult
    real(IP_ND) :: w(tdsend)

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    prec(:,:) = 0.0_RP

    !$omp simd
    do m = 1, tdsend
       n = ilist(m)
       mult = real(sd_n(n),kind=IP_ND) / real(fac_cubed,IP_ND)
       w(m) = mult * sd_r(n) * sd_r(n) * sd_r(n)
    enddo

    do m = 1, tdsend
       n = ilist(m)
       i = shifta(sd_qi(n), SHIFT) + (IE-IS+1)/2 + IS
       j = shifta(sd_qj(n), SHIFT) + (JE-JS+1)/2 + JS
       sd_qi(n) = INVALID
       sd_qj(n) = INVALID
       prec(i,j) = prec(i,j) + w(m)
    enddo

    do j=JS, JE
       do i=IS, IE
          prec(i,j) = prec(i,j) * 4.0_RP / 3.0_RP * ONE_PI * iarea(i,j) * rw / dt
       end do
    end do

    return
 end subroutine sdm_sd2prec_ipos

!OCL SERIAL
  subroutine sdm_sd2prec_rp( &
     IS, IE, JS, JE, &
     iarea, dt, &
     sd_num, tdsend, ilist, &
     sd_n, sd_r, &
     sd_qi, sd_qj, &
     prec)
    use scale_const, only: &
       rw => CONST_DWATR
    use m_sdm_common, only: &
       ONE_PI, INVALID, SHIFT => SHIFT_BITS

    integer, intent(in) :: IS, IE
    integer, intent(in) :: JS, JE
    real(DP), intent(in) :: dt
    real(RP), intent(in) :: iarea(IS:IE,JS:JE)
    integer, intent(in) :: sd_num
    integer, intent(in) :: tdsend
    integer, intent(in) :: ilist(tdsend)
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)
    real(RP_MP), intent(in) :: sd_r(1:sd_num)
    real(RP_MP), intent(inout) :: sd_qi(1:sd_num)
    real(RP_MP), intent(inout) :: sd_qj(1:sd_num)
    real(RP), intent(out) :: prec(IS:IE,JS:JE)

    integer :: i, j, n, m

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult
    real(IP_ND) :: w(tdsend)

    real(RP_MP) :: fac_shift
    real(RP_MP) :: p, q

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    fac_shift = 1.0_RP_MP / 2.0_RP_MP ** SHIFT

    prec(:,:) = 0.0_RP

    !$omp simd
    do m = 1, tdsend
       n = ilist(m)
       mult = real(sd_n(n),kind=IP_ND) / real(fac_cubed,IP_ND)
       w(m) = mult * sd_r(n) * sd_r(n) * sd_r(n)
    enddo

    p = shifta(IE-IS+1,1)
    q = shifta(JE-JS+1,1)

    do m = 1, tdsend
       n = ilist(m)

       i = aint(sd_qi(n)*fac_shift + p ) + IS
       j = aint(sd_qj(n)*fac_shift + q ) + JS

       sd_qi(n) = INVALID
       sd_qj(n) = INVALID

       prec(i,j) = prec(i,j) + w(m)
    enddo

    do j=JS, JE
       do i=IS, IE
          prec(i,j) = prec(i,j) * 4.0_RP / 3.0_RP * ONE_PI * iarea(i,j) * rw / dt
       end do
    end do

    return
 end subroutine sdm_sd2prec_rp

!OCL SERIAL
  subroutine sdm_sd2qhqcqr( &
     dim, DENS, ivolume, &
     sd_num, idx, sd_n,sd_r,is_activated, &
     sdm_rqc2qr, &
     QH, QC, QR )
    use scale_const, only: &
       rw => CONST_DWATR
    use m_sdm_common, only: &
       ONE_PI
    integer, intent(in) :: dim
    real(RP),intent(in) :: DENS(dim)
    real(RP),intent(in) :: ivolume(dim)
    integer, intent(in) :: sd_num              ! Number of super-droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)  ! index[k/real] of super-droplets
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num)     ! equivalent radius of super-droplets
    logical(1), intent(in) :: is_activated(1:sd_num)
    real(RP_MP),intent(in) :: sdm_rqc2qr          ! Threshould between qc and qr [m]
    real(RP), intent(out) :: QH(dim)  ! densitiy of cloud water
    real(RP), intent(out) :: QC(dim)  ! densitiy of cloud water
    real(RP), intent(out) :: QR(dim)  ! densitiy of rain water
    integer :: ilist_h(1:sd_num)
    integer :: ilist_c(1:sd_num)
    integer :: ilist_r(1:sd_num)
    ! Work variables
    integer :: tlist_h, tlist_c, tlist_r
    integer :: hcnt, ccnt, rcnt
    integer :: i, m, n
    real(IP_ND) :: w(sd_num)

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    tlist_h = 0
    tlist_c = 0
    tlist_r = 0

    hcnt = 0
    ccnt = 0
    rcnt = 0

!OCL SIMD
    do n=1,sd_num

       i = idx(n)
       if( i<=0 ) cycle

       if( sd_r(n) >= sdm_rqc2qr ) then

          ! rain
          rcnt = rcnt + 1
          ilist_r(rcnt) = n

       elseif( .not. is_activated(n) ) then

          ! haze
          hcnt = hcnt + 1
          ilist_h(hcnt) = n

       else

          ! cloud
          ccnt = ccnt + 1
          ilist_c(ccnt) = n

       end if

    end do

    !$omp simd
    do n = 1, sd_num
       i = idx(n)
       if( i<=0 ) cycle
       mult = real(sd_n(n),kind=IP_ND) / real(fac_cubed,IP_ND)
       w(n) = mult * sd_r(n)**3*rw
    enddo

    tlist_h = hcnt
    tlist_c = ccnt
    tlist_r = rcnt

    QH(:) = 0.0_RP

    if( tlist_h>0 ) then

       do m=1,tlist_h
          n = ilist_h(m)

          i = idx(n)
          QH(i) = QH(i) + w(n)
       end do

       do n = 1, dim
          QH(n) = QH(n) * 4.0_RP / 3.0_RP * ONE_PI * ivolume(n) / DENS(n)
       end do

    endif

    QC(:) = 0.0_RP

    if( tlist_c>0 ) then

       do m=1,tlist_c
          n = ilist_c(m)

          i = idx(n)
          QC(i) = QC(i) + w(n)
       end do

       do n=1, dim
          QC(n) = QC(n) * 4.0_RP / 3.0_RP * ONE_PI * ivolume(n) / DENS(n)
       end do

    endif

    QR(:) = 0.0_RP

    if( tlist_r>0 ) then

       do m=1,tlist_r
          n = ilist_r(m)

          i = idx(n)
          QR(i) = QR(i) + w(n)
       end do

       do n=1, dim
          QR(n) = QR(n) * 4.0_RP / 3.0_RP * ONE_PI * ivolume(n) / DENS(n)
       end do

    endif

    return
 end subroutine sdm_sd2qhqcqr

!OCL SERIAL
 subroutine sdm_sd2nhncnr( &
    dim, DENS, ivolume, &
    sd_num, idx, sd_n,sd_r,is_activated, &
    sdm_rqc2qr, &
    NH, NC, NR )
    integer, intent(in) :: dim
    real(RP),intent(in) :: DENS(dim)
    real(RP),intent(in) :: ivolume(dim)
    integer, intent(in) :: sd_num              ! Number of super-droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)    ! index[k/real] of super-droplets
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num)     ! equivalent radius of super-droplets
    logical(1), intent(in) :: is_activated(1:sd_num)
    real(RP_MP),intent(in) :: sdm_rqc2qr          ! Threshould between qc and qr [m]
    real(RP), intent(out) :: NH(dim)  ! densitiy of cloud water
    real(RP), intent(out) :: NC(dim)  ! densitiy of cloud water
    real(RP), intent(out) :: NR(dim)  ! densitiy of rain water
    integer :: ilist_h(1:sd_num)
    integer :: ilist_c(1:sd_num)
    integer :: ilist_r(1:sd_num)
    ! Work variables
    integer :: tlist_h, tlist_c, tlist_r
    integer :: hcnt, ccnt, rcnt
    integer :: i, m, n
    real(IP_ND) :: w(sd_num)

    ! factorization
    integer(DP) :: fac, fac_cubed
    real(IP_ND) :: mult

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3

    tlist_h = 0
    tlist_c = 0
    tlist_r = 0

    hcnt = 0
    ccnt = 0
    rcnt = 0

!OCL SIMD
    do n=1,sd_num

       i = idx(n)
       if( i<=0 ) cycle

       if( sd_r(n) >= sdm_rqc2qr ) then

          ! rain
          rcnt = rcnt + 1
          ilist_r(rcnt) = n

       elseif( .not. is_activated(n) ) then

          ! haze
          hcnt = hcnt + 1
          ilist_h(hcnt) = n

       else

          ! cloud

          ccnt = ccnt + 1
          ilist_c(ccnt) = n

       end if

    end do

    !$omp simd
    do n = 1, sd_num
       i = idx(n)
       if( i<=0 ) cycle
       w(n) = real(sd_n(n),kind=IP_ND)
    enddo

    tlist_h = hcnt
    tlist_c = ccnt
    tlist_r = rcnt

    NH(:) = 0.0_RP

    if( tlist_h>0 ) then

       do m=1,tlist_h
          n = ilist_h(m)

          i = idx(n)
          NH(i) = NH(i) + w(n)
       end do

       do n=1, dim
          NH(n) = NH(n) * ivolume(n) / DENS(n)
       end do

    endif

    NC(:) = 0.0_RP

    if( tlist_c>0 ) then

       do m=1,tlist_c
          n = ilist_c(m)

          i = idx(n)
          NC(i) = NC(i) + w(n)
       end do

       do n=1, dim
          NC(n) = NC(n) * ivolume(n) / DENS(n)
       end do

    endif

    NR(:) = 0.0_RP

    if( tlist_r>0 ) then

       do m=1,tlist_r
          n = ilist_r(m)

          i = idx(n)
          NR(i) = NR(i) + w(n)
       end do

       do n=1, dim
          NR(n) = NR(n) * ivolume(n) / DENS(n)
       end do

    endif

    return
 end subroutine sdm_sd2nhncnr

!OCL SERIAL
  subroutine sdm_sd2nsd( &
     dim, DENS, ivolume, &
     sd_num,idx, &
     SND )
    integer, intent(in) :: dim
    real(RP),intent(in) :: DENS(dim)
    real(RP), intent(in) :: ivolume(dim)
    integer, intent(in) :: sd_num    ! number of super-droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)     ! index of super-droplets
    real(RP), intent(out):: SND(dim)
    integer :: i, n

    SND(:) = 0.0_RP

    do n=1,sd_num
       i = idx(n)
       if( i<=0 ) cycle

       SND(i) = SND(i) + 1
    enddo

    do n=1, dim
       SND(n) = SND(n)*ivolume(n) / DENS(n)
    end do

    return
  end subroutine sdm_sd2nsd

!OCL SERIAL
  subroutine sdm_flag_cloudy_grids( &
     dim, sd_num, idx, is_activated, &
     flag_cloudy )
    integer, intent(in) :: dim
    integer, intent(in) :: sd_num
    integer(IP_IDX), intent(in) :: idx(1:sd_num)
    logical(1), intent(in)  :: is_activated(1:sd_num)
    logical, intent(out) :: flag_cloudy(dim)
    integer :: i, n

    flag_cloudy = .false.

    do n=1,sd_num

       i = idx(n)
       if( i<=0 ) cycle

       if( is_activated(n) ) then
          flag_cloudy(i) = .true.
       endif
    enddo

    return
 end subroutine sdm_flag_cloudy_grids

end module m_sdm_sd2fluid
