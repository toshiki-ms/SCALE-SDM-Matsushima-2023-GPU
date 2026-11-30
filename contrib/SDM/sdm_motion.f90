#include "sdm_shifta.h"
!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM
!!
!! @par Description
!!          Module to control the motion of super-droplets (advection, sedmentation, precipitation)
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
module m_sdm_motion
   !$ use omp_lib
   use scale_precision
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_IDX, &
      IP_POS

  implicit none
  private
  public :: particle_advection_cgrid_dci1_rk2_ipos
  public :: particle_advection_cgrid_dci1_rk2_rp_b1
  public :: particle_advection_cgrid_dci2_rk2_ipos
  public :: particle_advection_cgrid_dci2_rk2_rp
  public :: particle_advection_cgrid_dci2_rk2_rp_b1
  public :: sdm_getvz, sdm_getvz_fac, sdm_getvz_ipos
  public :: sdm_momtrans, get_velocity, get_derivative_of_velocity

  real(RP_MP) :: vz_b(7), vz_c(6)
  data vz_b / -0.318657E+1_RP_MP,  0.9926960_RP_MP,    -0.153193E-2_RP_MP, -0.987059E-3_RP_MP, &
              -0.578878e-3_RP_MP,  0.855176E-4_RP_MP,  -0.327815E-5_RP_MP /
  data vz_c / -0.500015E+1_RP_MP,  0.523778E+1_RP_MP,  -0.204914E+1_RP_MP,              &
               0.47529400_RP_MP,  -0.542819E-1_RP_MP,   0.238449E-2_RP_MP /

contains

!OCL SERIAL
 subroutine particle_advection_cgrid_dci1_rk2_ipos( &
    KS, KE, IS, IE, JS, JE, &
    BHALO, &
    VELZ, VELX, VELY, &
    sd_num, sd_vz, qk, qi, qj )
    use m_sdm_common, only: &
       IP_POS, IP_VEL, &
       QG => QGRID, &
       INVALID => INVALID_POS, &
       SHIFT => SHIFT_BITS
    integer, intent(in)  :: KS, KE
    integer, intent(in)  :: IS, IE
    integer, intent(in)  :: JS, JE
    integer, intent(in)  :: BHALO

    integer(IP_VEL), intent(in) :: VELZ(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELX(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELY(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    integer, intent(in)  :: sd_num
    integer(IP_POS), intent(in)    :: sd_vz(1:sd_num)
    integer(IP_POS) :: qk(sd_num), qi(sd_num), qj(sd_num)

    ! blocking
    integer, parameter :: nb=2048 ! size on l1d cache
    integer(IP_POS) :: tmp_k(nb)
    integer(IP_POS) :: tmp_i(nb)
    integer(IP_POS) :: tmp_j(nb)

    integer :: n, m

    integer, parameter :: IP_CALC = 8

    integer(IP_CALC) :: sx, sy, sz

    integer(IP_CALC) :: velx0, velx1
    integer(IP_CALC) :: vely0, vely1
    integer(IP_CALC) :: velz0, velz1

    integer(IP_CALC) :: qit, qjt, qkt
    integer(IP_POS)  :: qit2, qjt2, qkt2
    integer(IP_CALC) :: ix, iy, iz

    integer(IP_CALC) :: QG2

    QG2 = QG/2

    do m=1, sd_num, nb

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = qi(n)
          qjt2 = qj(n)
          qkt2 = qk(n)

          if( qkt2 == INVALID ) then
             qit2 = 0_IP_POS
             qjt2 = 0_IP_POS
             qkt2 = 0_IP_POS
          endif

          tmp_i(n-m+1) = qit2
          tmp_j(n-m+1) = qjt2
          tmp_k(n-m+1) = qkt2

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n)
          qjt = tmp_j(n)
          qkt = tmp_k(n)

          ix = shifta(qit, SHIFT)
          iy = shifta(qjt, SHIFT)
          iz = shifta(qkt, SHIFT)

          sx = qit - ix * QG
          sy = qjt - iy * QG
          sz = qkt - iz * QG

          ix = ix + shifta(IE-IS+1,1)
          iy = iy + shifta(JE-JS+1,1)
          iz = iz + shifta(KE-KS+1,1)

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          tmp_i(n) = shifta( (QG-sx)*VELX0 + sx * VELX1 + QG2, SHIFT)
          tmp_j(n) = shifta( (QG-sy)*VELY0 + sy * VELY1 + QG2, SHIFT)
          tmp_k(n) = shifta( (QG-sz)*VELZ0 + sz * VELZ1 + QG2, SHIFT)

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          if( qk(n) == INVALID ) then
             tmp_i(n-m+1) = 0_IP_POS
             tmp_j(n-m+1) = 0_IP_POS
             tmp_k(n-m+1) = 0_IP_POS
          else
             tmp_i(n-m+1) = qi(n) + shifta(qit2 + 1_IP_POS, 1)
             tmp_j(n-m+1) = qj(n) + shifta(qjt2 + 1_IP_POS, 1)
             tmp_k(n-m+1) = qk(n) + shifta(qkt2 + 1_IP_POS, 1)
          endif

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n)
          qjt = tmp_j(n)
          qkt = tmp_k(n)

          ix = shifta(qit, SHIFT)
          iy = shifta(qjt, SHIFT)
          iz = shifta(qkt, SHIFT)

          sx = qit - ix * QG
          sy = qjt - iy * QG
          sz = qkt - iz * QG

          ix = ix + shifta(IE-IS+1,1)
          iy = iy + shifta(JE-JS+1,1)
          iz = iz + shifta(KE-KS+1,1)

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          tmp_i(n) = shifta( (QG-sx)*VELX0 + sx * VELX1 + QG2, SHIFT)
          tmp_j(n) = shifta( (QG-sy)*VELY0 + sy * VELY1 + QG2, SHIFT)
          tmp_k(n) = shifta( (QG-sz)*VELZ0 + sz * VELZ1 + QG2, SHIFT)

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          if( qk(n) == INVALID ) cycle

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          qi(n) = qi(n) + qit2
          qj(n) = qj(n) + qjt2
          qk(n) = qk(n) + qkt2

       enddo

    enddo

 end subroutine particle_advection_cgrid_dci1_rk2_ipos

!OCL SERIAL
 subroutine particle_advection_cgrid_dci1_rk2_rp_b1( &
    KS, KE, IS, IE, JS, JE, &
    VELZ, VELX, VELY, &
    sd_num, sd_vz, qk, qi, qj )
    use m_sdm_common, only: &
       RP_MP, &
       QG_IP => QGRID, &
       INVALID, &
       SHIFT => SHIFT_BITS
    integer, intent(in)  :: KS, KE
    integer, intent(in)  :: IS, IE
    integer, intent(in)  :: JS, JE

    integer,parameter :: BHALO = 1

    real(RP_MP), intent(in) :: VELZ(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELY(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    integer, intent(in)  :: sd_num
    real(RP_MP), intent(in)    :: sd_vz(1:sd_num)
    real(RP_MP) :: qk(sd_num), qi(sd_num), qj(sd_num)

    ! blocking
    integer, parameter :: nb=2048 ! size on l1d cache
    real(RP_MP) :: tmp_k(nb)
    real(RP_MP) :: tmp_i(nb)
    real(RP_MP) :: tmp_j(nb)

    integer :: n, m

    real(RP_MP) :: sx, sy, sz

    real(RP_MP) :: velx0, velx1
    real(RP_MP) :: vely0, vely1
    real(RP_MP) :: velz0, velz1

    real(RP_MP) :: qit, qjt, qkt
    real(RP_MP)  :: qit2, qjt2, qkt2
    integer(RP_MP) :: ix, iy, iz

    real(RP_MP),parameter :: HALO=BHALO
    real(RP_MP) :: QG, QG1, QG2
    real(RP_MP) :: fac_shift
    real(RP_MP) :: p, q, r

    QG  = QG_IP

    fac_shift = 1.0_RP_MP / 2.0_RP_MP ** SHIFT
    QG1 = QG * fac_shift
    QG2 = QG * 0.5_RP_MP * fac_shift

    p = shifta(IE-IS+1,1)
    q = shifta(JE-JS+1,1)
    r = shifta(KE-KS+1,1)

    do m=1, sd_num, nb

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = qi(n)
          qjt2 = qj(n)
          qkt2 = qk(n)

          if( qkt2 == INVALID ) then
             qit2 = 0_IP_POS
             qjt2 = 0_IP_POS
             qkt2 = 0_IP_POS
          endif

          tmp_i(n-m+1) = qit2
          tmp_j(n-m+1) = qjt2
          tmp_k(n-m+1) = qkt2

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO-1.0_RP_MP, RP_MP)
          sy = aint(qjt + q + HALO-1.0_RP_MP, RP_MP)
          sz = aint(qkt + r + HALO-1.0_RP_MP, RP_MP)

          ix = int(sx - (HALO-1.0_RP_MP), RP_MP )
          iy = int(sy - (HALO-1.0_RP_MP), RP_MP )
          iz = int(sz - (HALO-1.0_RP_MP), RP_MP )

          sx = sx - p - (HALO-1.0_RP_MP)
          sy = sy - q - (HALO-1.0_RP_MP)
          sz = sz - r - (HALO-1.0_RP_MP)

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          tmp_i(n) = (QG1-sx)*VELX0 + sx * VELX1
          tmp_j(n) = (QG1-sy)*VELY0 + sy * VELY1
          tmp_k(n) = (QG1-sz)*VELZ0 + sz * VELZ1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          if( qk(n) == INVALID ) then
             tmp_i(n-m+1) = 0_IP_POS
             tmp_j(n-m+1) = 0_IP_POS
             tmp_k(n-m+1) = 0_IP_POS
          else
             tmp_i(n-m+1) = qi(n) + anint(qit2 * 0.5_RP_MP,RP_MP)
             tmp_j(n-m+1) = qj(n) + anint(qjt2 * 0.5_RP_MP,RP_MP)
             tmp_k(n-m+1) = qk(n) + anint(qkt2 * 0.5_RP_MP,RP_MP)
          endif

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO, RP_MP)
          sy = aint(qjt + q + HALO, RP_MP)
          sz = aint(qkt + r + HALO, RP_MP)

          ix = int(sx-HALO, RP_MP)
          iy = int(sy-HALO, RP_MP)
          iz = int(sz-HALO, RP_MP)

          sx = sx - p - HALO
          sy = sy - q - HALO
          sz = sz - r - HALO

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          tmp_i(n) = (QG1-sx)*VELX0 + sx * VELX1
          tmp_j(n) = (QG1-sy)*VELY0 + sy * VELY1
          tmp_k(n) = (QG1-sz)*VELZ0 + sz * VELZ1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          if( qk(n) == INVALID ) cycle

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          qi(n) = qi(n) + anint(qit2,RP_MP)
          qj(n) = qj(n) + anint(qjt2,RP_MP)
          qk(n) = qk(n) + anint(qkt2,RP_MP)

       enddo

    enddo

 end subroutine particle_advection_cgrid_dci1_rk2_rp_b1

!OCL SERIAL
 subroutine particle_advection_cgrid_dci2_rk2_ipos( &
    KS, KE, IS, IE, JS, JE, &
    BHALO, &
    VELZ, VELX, VELY, &
    VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ, &
    sd_num, sd_vz, qk, qi, qj )
    use m_sdm_common, only: &
       IP_POS, IP_VEL, &
       QG => QGRID, &
       INVALID => INVALID_POS, &
       SHIFT => SHIFT_BITS
    integer, intent(in)  :: KS, KE
    integer, intent(in)  :: IS, IE
    integer, intent(in)  :: JS, JE
    integer, intent(in)  :: BHALO

    integer(IP_VEL), intent(in) :: VELZ(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELZ_DX(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELZ_DY(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELX(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELX_DY(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELX_DZ(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    integer(IP_VEL), intent(in) :: VELY(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    integer(IP_VEL), intent(in) :: VELY_DX(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    integer(IP_VEL), intent(in) :: VELY_DZ(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)

    integer, intent(in)  :: sd_num
    integer(IP_POS), intent(in)    :: sd_vz(1:sd_num)
    integer(IP_POS) :: qk(sd_num), qi(sd_num), qj(sd_num)

    ! blocking
    integer, parameter :: nb=2048 ! size on l1d cache
    integer(IP_POS) :: tmp_k(nb)
    integer(IP_POS) :: tmp_i(nb)
    integer(IP_POS) :: tmp_j(nb)

    integer :: n, m

    integer, parameter :: IP_CALC = 8

    integer(IP_CALC) :: sx, sy, sz

    integer(IP_CALC) :: velx0, velx1
    integer(IP_CALC) :: vely0, vely1
    integer(IP_CALC) :: velz0, velz1
    integer(IP_CALC) :: vely_dx0, vely_dx1
    integer(IP_CALC) :: velz_dx0, velz_dx1
    integer(IP_CALC) :: velx_dy0, velx_dy1
    integer(IP_CALC) :: velz_dy0, velz_dy1
    integer(IP_CALC) :: velx_dz0, velx_dz1
    integer(IP_CALC) :: vely_dz0, vely_dz1

    integer(IP_CALC) :: VELXC_0, VELXC_1
    integer(IP_CALC) :: VELYC_0, VELYC_1
    integer(IP_CALC) :: VELZC_0, VELZC_1
    integer(IP_CALC) :: c1, c2, c3

    integer(IP_CALC) :: qit, qjt, qkt
    integer(IP_POS)  :: qit2, qjt2, qkt2
    integer(IP_CALC) :: ix, iy, iz

    integer(IP_CALC) :: QG2

    QG2 = QG/2

    do m=1, sd_num, nb

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = qi(n)
          qjt2 = qj(n)
          qkt2 = qk(n)

          if( qkt2 == INVALID ) then
             qit2 = 0_IP_POS
             qjt2 = 0_IP_POS
             qkt2 = 0_IP_POS
          endif

          tmp_i(n-m+1) = qit2
          tmp_j(n-m+1) = qjt2
          tmp_k(n-m+1) = qkt2

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n)
          qjt = tmp_j(n)
          qkt = tmp_k(n)

          ix = shifta(qit, SHIFT)
          iy = shifta(qjt, SHIFT)
          iz = shifta(qkt, SHIFT)

          sx = qit - ix * QG
          sy = qjt - iy * QG
          sz = qkt - iz * QG

          ix = ix + shifta(IE-IS+1,1)
          iy = iy + shifta(JE-JS+1,1)
          iz = iz + shifta(KE-KS+1,1)

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = shifta( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) + 1, 1)
          VELXC_0 = VELX0 + shifta( VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2) + QG2, SHIFT)
          VELXC_1 = VELX1 + shifta( VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2) + QG2, SHIFT)
          tmp_i(n) = shifta( shifta( (QG-sx) * c1 + QG2, SHIFT) * sx + (QG-sx)*VELXC_0 + sx * VELXC_1 + QG2, SHIFT)

          c2 = shifta( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) + 1, 1)
          VELYC_0 = VELY0 + shifta( VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2) + QG2, SHIFT)
          VELYC_1 = VELY1 + shifta( VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2) + QG2, SHIFT)
          tmp_j(n) = shifta( shifta( (QG-sy) * c2 + QG2, SHIFT) * sy + (QG-sy)*VELYC_0 + sy * VELYC_1 + QG2, SHIFT)

          c3 = shifta( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) + 1, 1)
          VELZC_0 = VELZ0 + shifta( VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2) + QG2, SHIFT)
          VELZC_1 = VELZ1 + shifta( VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2) + QG2, SHIFT)
          tmp_k(n) = shifta( shifta( (QG-sz) * c3 + QG2, SHIFT) * sz + (QG-sz)*VELZC_0 + sz * VELZC_1 + QG2, SHIFT)

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          if( qk(n) == INVALID ) then
             tmp_i(n-m+1) = 0_IP_POS
             tmp_j(n-m+1) = 0_IP_POS
             tmp_k(n-m+1) = 0_IP_POS
          else
             tmp_i(n-m+1) = qi(n) + shifta(qit2 + 1_IP_POS, 1)
             tmp_j(n-m+1) = qj(n) + shifta(qjt2 + 1_IP_POS, 1)
             tmp_k(n-m+1) = qk(n) + shifta(qkt2 + 1_IP_POS, 1)
          endif

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n)
          qjt = tmp_j(n)
          qkt = tmp_k(n)

          ix = shifta(qit, SHIFT)
          iy = shifta(qjt, SHIFT)
          iz = shifta(qkt, SHIFT)

          sx = qit - ix * QG
          sy = qjt - iy * QG
          sz = qkt - iz * QG

          ix = ix + shifta(IE-IS+1,1)
          iy = iy + shifta(JE-JS+1,1)
          iz = iz + shifta(KE-KS+1,1)

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = shifta( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) + 1, 1)
          VELXC_0 = VELX0 + shifta( VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2) + QG2, SHIFT)
          VELXC_1 = VELX1 + shifta( VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2) + QG2, SHIFT)
          tmp_i(n) = shifta( shifta( (QG-sx) * c1 + QG2, SHIFT) * sx + (QG-sx)*VELXC_0 + sx * VELXC_1 + QG2, SHIFT)

          c2 = shifta( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) + 1, 1)
          VELYC_0 = VELY0 + shifta( VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2) + QG2, SHIFT)
          VELYC_1 = VELY1 + shifta( VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2) + QG2, SHIFT)
          tmp_j(n) = shifta( shifta( (QG-sy) * c2 + QG2, SHIFT) * sy + (QG-sy)*VELYC_0 + sy * VELYC_1 + QG2, SHIFT)

          c3 = shifta( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) + 1, 1)
          VELZC_0 = VELZ0 + shifta( VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2) + QG2, SHIFT)
          VELZC_1 = VELZ1 + shifta( VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2) + QG2, SHIFT)
          tmp_k(n) = shifta( shifta( (QG-sz) * c3 + QG2, SHIFT) * sz + (QG-sz)*VELZC_0 + sz * VELZC_1 + QG2, SHIFT)

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          if( qk(n) == INVALID ) cycle

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          qi(n) = qi(n) + qit2
          qj(n) = qj(n) + qjt2
          qk(n) = qk(n) + qkt2

       enddo

    enddo

 end subroutine particle_advection_cgrid_dci2_rk2_ipos

!!$ !OCL SERIAL
!!$ subroutine particle_advection_cgrid_dci2_rk2_rp( &
!!$    KS, KE, IS, IE, JS, JE, &
!!$    VELZ, VELX, VELY, &
!!$    VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ, &
!!$    sd_num, sd_vz, sd_rk, sd_ri, sd_rj )
!!$    use m_sdm_common, only: &
!!$       INVALID
!!$    integer, intent(in)  :: KS, KE
!!$    integer, intent(in)  :: IS, IE
!!$    integer, intent(in)  :: JS, JE
!!$    real(RP_MP), intent(in) :: VELZ(KS-2:KE+1,IS-2:IE,JS-2:JE)
!!$    real(RP_MP), intent(in) :: VELZ_DX(KS-2:KE+1,IS-2:IE,JS-2:JE), VELZ_DY(KS-2:KE+1,IS-2:IE,JS-2:JE)
!!$    real(RP_MP), intent(in) :: VELX(IS-2:IE+1,KS-2:KE,JS-2:JE)
!!$    real(RP_MP), intent(in) :: VELX_DY(IS-2:IE+1,KS-2:KE,JS-2:JE), VELX_DZ(IS-2:IE+1,KS-2:KE,JS-2:JE)
!!$    real(RP_MP), intent(in) :: VELY(JS-2:JE+1,KS-2:KE,IS-2:IE)
!!$    real(RP_MP), intent(in) :: VELY_DX(JS-2:JE+1,KS-2:KE,IS-2:IE), VELY_DZ(JS-2:JE+1,KS-2:KE,IS-2:IE)
!!$
!!$    integer, intent(in)  :: sd_num
!!$    real(RP_MP), intent(in)    :: sd_vz(1:sd_num)
!!$    real(RP_MP), intent(inout) :: sd_rk(1:sd_num)
!!$    real(RP_MP), intent(inout) :: sd_ri(1:sd_num)
!!$    real(RP_MP), intent(inout) :: sd_rj(1:sd_num)
!!$
!!$    ! blocking
!!$    integer, parameter :: nb=2048 ! size on l1d cache
!!$    real(RP_MP) :: tmp_k(nb)
!!$    real(RP_MP) :: tmp_i(nb)
!!$    real(RP_MP) :: tmp_j(nb)
!!$
!!$    real(RP_MP) :: ri
!!$    real(RP_MP) :: rj
!!$    real(RP_MP) :: rk
!!$    real(RP_MP) :: sx
!!$    real(RP_MP) :: sy
!!$    real(RP_MP) :: sz
!!$    integer :: ix
!!$    integer :: iy
!!$    integer :: iz
!!$    integer :: n, m
!!$    real(RP_MP) :: velx0, velx1
!!$    real(RP_MP) :: vely0, vely1
!!$    real(RP_MP) :: velz0, velz1
!!$    real(RP_MP) :: vely_dx0, vely_dx1
!!$    real(RP_MP) :: velz_dx0, velz_dx1
!!$    real(RP_MP) :: velx_dy0, velx_dy1
!!$    real(RP_MP) :: velz_dy0, velz_dy1
!!$    real(RP_MP) :: velx_dz0, velx_dz1
!!$    real(RP_MP) :: vely_dz0, vely_dz1
!!$    real(RP_MP) :: VELXC_0, VELXC_1
!!$    real(RP_MP) :: VELYC_0, VELYC_1
!!$    real(RP_MP) :: VELZC_0, VELZC_1
!!$    real(RP_MP) :: c1, c2, c3
!!$
!!$    do m=1, sd_num, nb
!!$
!!$!$omp simd
!!$       do n = m, min(m+nb-1, sd_num)
!!$
!!$          rk = sd_rk(n)
!!$          if( rk == INVALID ) then
!!$             tmp_i(n-m+1) = IS
!!$             tmp_j(n-m+1) = JS
!!$             tmp_k(n-m+1) = KS
!!$          else
!!$             tmp_i(n-m+1) = sd_ri(n)
!!$             tmp_j(n-m+1) = sd_rj(n)
!!$             tmp_k(n-m+1) = rk
!!$          endif
!!$
!!$       enddo
!!$
!!$!$omp simd
!!$       do n = 1, min(nb, sd_num-m+1)
!!$
!!$          ri = tmp_i(n)
!!$          rj = tmp_j(n)
!!$          rk = tmp_k(n)
!!$
!!$          ! 1st stage
!!$
!!$          ix = int(ri)
!!$          iy = int(rj)
!!$          iz = int(rk)
!!$
!!$          sx = ri - ix
!!$          sy = rj - iy
!!$          sz = rk - iz
!!$
!!$          velx0 = VELX(ix,iz,iy)
!!$          velx1 = VELX(ix+1,iz,iy)
!!$
!!$          vely0 = VELY(iy,iz,ix)
!!$          vely1 = VELY(iy+1,iz,ix)
!!$
!!$          velz0 = VELZ(iz,ix,iy)
!!$          velz1 = VELZ(iz+1,ix,iy)
!!$
!!$          vely_dx0 = VELY_DX(iy,iz,ix)
!!$          vely_dx1 = VELY_DX(iy+1,iz,ix)
!!$
!!$          velz_dx0 = VELZ_DX(iz,ix,iy)
!!$          velz_dx1 = VELZ_DX(iz+1,ix,iy)
!!$
!!$          velx_dy0 = VELX_DY(ix,iz,iy)
!!$          velx_dy1 = VELX_DY(ix+1,iz,iy)
!!$
!!$          velz_dy0 = VELZ_DY(iz,ix,iy)
!!$          velz_dy1 = VELZ_DY(iz+1,ix,iy)
!!$
!!$          velx_dz0 = VELX_DZ(ix,iz,iy)
!!$          velx_dz1 = VELX_DZ(ix+1,iz,iy)
!!$
!!$          vely_dz0 = VELY_DZ(iy,iz,ix)
!!$          vely_dz1 = VELY_DZ(iy+1,iz,ix)
!!$
!!$          c1 = 0.5_RP_MP * ( VELY_DX1 - VELY_DX0 + VELZ_DX1 - VELZ_DX0 )
!!$          VELXC_0 = VELX0 + VELX_DY0 * (sy - 0.5_RP_MP) + VELX_DZ0 * (sz - 0.5_RP_MP)
!!$          VELXC_1 = VELX1 + VELX_DY1 * (sy - 0.5_RP_MP) + VELX_DZ1 * (sz - 0.5_RP_MP)
!!$          !sd_u = sx * (1.0_RP_MP-sx) * c1 + (1.0_RP_MP-sx) * VELXC_0 + sx * VELXC_1
!!$          tmp_i(n) = (1.0_RP_MP-sx) * (sx*c1 + VELXC_0) + sx * VELXC_1
!!$
!!$          c2 = 0.5_RP_MP * ( VELX_DY1 - VELX_DY0 + VELZ_DY1 - VELZ_DY0 )
!!$          VELYC_0 = VELY0 + VELY_DX0 * (sx - 0.5_RP_MP) + VELY_DZ0 * (sz - 0.5_RP_MP)
!!$          VELYC_1 = VELY1 + VELY_DX1 * (sx - 0.5_RP_MP) + VELY_DZ1 * (sz - 0.5_RP_MP)
!!$          !sd_v = sy * (1.0_RP_MP-sy) * c2 + (1.0_RP_MP-sy) * VELYC_0 + sy * VELYC_1
!!$          tmp_j(n) = (1.0_RP_MP-sy) * (sy*c2 + VELYC_0) + sy * VELYC_1
!!$
!!$          c3 = 0.5_RP_MP * ( VELX_DZ1 - VELX_DZ0 + VELY_DZ1 - VELY_DZ0 )
!!$          VELZC_0 = VELZ0 + VELZ_DX0 * (sx - 0.5_RP_MP) + VELZ_DY0 * (sy - 0.5_RP_MP)
!!$          VELZC_1 = VELZ1 + VELZ_DX1 * (sx - 0.5_RP_MP) + VELZ_DY1 * (sy - 0.5_RP_MP)
!!$          !sd_w = sz * (1.0_RP_MP-sz) * c3 + (1.0_RP_MP-sz) * VELZC_0 + sz * VELZC_1 - sd_vz(n)
!!$          tmp_k(n) = (1.0_RP_MP-sz) * (sz*c3 + VELZC_0) + sz * VELZC_1
!!$
!!$       enddo
!!$
!!$!$omp simd
!!$       do n = m, min(m+nb-1, sd_num)
!!$
!!$          ri = tmp_i(n-m+1)
!!$          rj = tmp_j(n-m+1)
!!$          rk = tmp_k(n-m+1) - sd_vz(n)
!!$
!!$          if( sd_rk(n) == INVALID ) then
!!$             tmp_i(n-m+1) = IS
!!$             tmp_j(n-m+1) = JS
!!$             tmp_k(n-m+1) = KS
!!$          else
!!$             tmp_i(n-m+1) = sd_ri(n) + ri * 0.5_RP_MP
!!$             tmp_j(n-m+1) = sd_rj(n) + rj * 0.5_RP_MP
!!$             tmp_k(n-m+1) = sd_rk(n) + rk * 0.5_RP_MP
!!$          endif
!!$
!!$       enddo
!!$
!!$!$omp simd
!!$       do n = 1, min(nb, sd_num-m+1)
!!$
!!$          ri = tmp_i(n)
!!$          rj = tmp_j(n)
!!$          rk = tmp_k(n)
!!$
!!$          ! 2nd stage
!!$
!!$          ix = int(ri)
!!$          iy = int(rj)
!!$          iz = int(rk)
!!$
!!$          sx = ri - ix
!!$          sy = rj - iy
!!$          sz = rk - iz
!!$
!!$          velx0 = VELX(ix,iz,iy)
!!$          velx1 = VELX(ix+1,iz,iy)
!!$
!!$          vely0 = VELY(iy,iz,ix)
!!$          vely1 = VELY(iy+1,iz,ix)
!!$
!!$          velz0 = VELZ(iz,ix,iy)
!!$          velz1 = VELZ(iz+1,ix,iy)
!!$
!!$          vely_dx0 = VELY_DX(iy,iz,ix)
!!$          vely_dx1 = VELY_DX(iy+1,iz,ix)
!!$
!!$          velz_dx0 = VELZ_DX(iz,ix,iy)
!!$          velz_dx1 = VELZ_DX(iz+1,ix,iy)
!!$
!!$          velx_dy0 = VELX_DY(ix,iz,iy)
!!$          velx_dy1 = VELX_DY(ix+1,iz,iy)
!!$
!!$          velz_dy0 = VELZ_DY(iz,ix,iy)
!!$          velz_dy1 = VELZ_DY(iz+1,ix,iy)
!!$
!!$          velx_dz0 = VELX_DZ(ix,iz,iy)
!!$          velx_dz1 = VELX_DZ(ix+1,iz,iy)
!!$
!!$          vely_dz0 = VELY_DZ(iy,iz,ix)
!!$          vely_dz1 = VELY_DZ(iy+1,iz,ix)
!!$
!!$          c1 = 0.5_RP_MP * ( VELY_DX1 - VELY_DX0 + VELZ_DX1 - VELZ_DX0 )
!!$          VELXC_0 = VELX0 + VELX_DY0 * (sy - 0.5_RP_MP) + VELX_DZ0 * (sz - 0.5_RP_MP)
!!$          VELXC_1 = VELX1 + VELX_DY1 * (sy - 0.5_RP_MP) + VELX_DZ1 * (sz - 0.5_RP_MP)
!!$          !sd_u = sx * (1.0_RP_MP-sx) * c1 + (1.0_RP_MP-sx) * VELXC_0 + sx * VELXC_1
!!$          tmp_i(n) = (1.0_RP_MP-sx) * (sx*c1 + VELXC_0) + sx * VELXC_1
!!$
!!$          c2 = 0.5_RP_MP * ( VELX_DY1 - VELX_DY0 + VELZ_DY1 - VELZ_DY0 )
!!$          VELYC_0 = VELY0 + VELY_DX0 * (sx - 0.5_RP_MP) + VELY_DZ0 * (sz - 0.5_RP_MP)
!!$          VELYC_1 = VELY1 + VELY_DX1 * (sx - 0.5_RP_MP) + VELY_DZ1 * (sz - 0.5_RP_MP)
!!$          !sd_v = sy * (1.0_RP_MP-sy) * c2 + (1.0_RP_MP-sy) * VELYC_0 + sy * VELYC_1
!!$          tmp_j(n) = (1.0_RP_MP-sy) * (sy*c2 + VELYC_0) + sy * VELYC_1
!!$
!!$          c3 = 0.5_RP_MP * ( VELX_DZ1 - VELX_DZ0 + VELY_DZ1 - VELY_DZ0 )
!!$          VELZC_0 = VELZ0 + VELZ_DX0 * (sx - 0.5_RP_MP) + VELZ_DY0 * (sy - 0.5_RP_MP)
!!$          VELZC_1 = VELZ1 + VELZ_DX1 * (sx - 0.5_RP_MP) + VELZ_DY1 * (sy - 0.5_RP_MP)
!!$          !sd_w = sz * (1.0_RP_MP-sz) * c3 + (1.0_RP_MP-sz) * VELZC_0 + sz * VELZC_1 - sd_vz(n)
!!$          tmp_k(n) = (1.0_RP_MP-sz) * (sz*c3 + VELZC_0) + sz * VELZC_1
!!$
!!$       enddo
!!$
!!$!$omp simd
!!$       do n = m, min(m+nb-1, sd_num)
!!$
!!$          if( sd_rk(n) == INVALID ) cycle
!!$
!!$          ri = tmp_i(n-m+1)
!!$          rj = tmp_j(n-m+1)
!!$          rk = tmp_k(n-m+1) - sd_vz(n)
!!$
!!$          sd_ri(n) = sd_ri(n) + ri
!!$          sd_rj(n) = sd_rj(n) + rj
!!$          sd_rk(n) = sd_rk(n) + rk
!!$
!!$       enddo
!!$
!!$    enddo
!!$
!!$ end subroutine particle_advection_cgrid_dci2_rk2_rp

!OCL SERIAL
 subroutine particle_advection_cgrid_dci2_rk2_rp( &
    KS, KE, IS, IE, JS, JE, &
    BHALO, &
    VELZ, VELX, VELY, &
    VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ, &
    sd_num, sd_vz, qk, qi, qj )
    use m_sdm_common, only: &
       RP_MP, &
       QG_IP => QGRID, &
       INVALID, &
       SHIFT => SHIFT_BITS
    integer, intent(in)  :: KS, KE
    integer, intent(in)  :: IS, IE
    integer, intent(in)  :: JS, JE
    integer, intent(in)  :: BHALO

    real(RP_MP), intent(in) :: VELZ(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELZ_DX(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELZ_DY(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX_DY(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX_DZ(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELY(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    real(RP_MP), intent(in) :: VELY_DX(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    real(RP_MP), intent(in) :: VELY_DZ(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)

    integer, intent(in)  :: sd_num
    real(RP_MP), intent(in)    :: sd_vz(1:sd_num)
    real(RP_MP) :: qk(sd_num), qi(sd_num), qj(sd_num)

    ! blocking
    integer, parameter :: nb=2048 ! size on l1d cache
    real(RP_MP) :: tmp_k(nb)
    real(RP_MP) :: tmp_i(nb)
    real(RP_MP) :: tmp_j(nb)

    integer :: n, m

    real(RP_MP) :: sx, sy, sz

    real(RP_MP) :: velx0, velx1
    real(RP_MP) :: vely0, vely1
    real(RP_MP) :: velz0, velz1
    real(RP_MP) :: vely_dx0, vely_dx1
    real(RP_MP) :: velz_dx0, velz_dx1
    real(RP_MP) :: velx_dy0, velx_dy1
    real(RP_MP) :: velz_dy0, velz_dy1
    real(RP_MP) :: velx_dz0, velx_dz1
    real(RP_MP) :: vely_dz0, vely_dz1

    real(RP_MP) :: VELXC_0, VELXC_1
    real(RP_MP) :: VELYC_0, VELYC_1
    real(RP_MP) :: VELZC_0, VELZC_1
    real(RP_MP) :: c1, c2, c3

    real(RP_MP) :: qit, qjt, qkt
    real(RP_MP)  :: qit2, qjt2, qkt2
    integer(RP_MP) :: ix, iy, iz

    real(RP_MP) :: HALO
    real(RP_MP) :: QG, QG1, QG2
    real(RP_MP) :: fac_shift
    real(RP_MP) :: p, q, r

    QG  = QG_IP

    fac_shift = 1.0_RP_MP / 2.0_RP_MP ** SHIFT
    QG1 = QG * fac_shift
    QG2 = QG * 0.5_RP_MP * fac_shift
    HALO = BHALO

    p = shifta(IE-IS+1,1)
    q = shifta(JE-JS+1,1)
    r = shifta(KE-KS+1,1)

    do m=1, sd_num, nb

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = qi(n)
          qjt2 = qj(n)
          qkt2 = qk(n)

          if( qkt2 == INVALID ) then
             qit2 = 0_IP_POS
             qjt2 = 0_IP_POS
             qkt2 = 0_IP_POS
          endif

          tmp_i(n-m+1) = qit2
          tmp_j(n-m+1) = qjt2
          tmp_k(n-m+1) = qkt2

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO-1.0_RP_MP, RP_MP)
          sy = aint(qjt + q + HALO-1.0_RP_MP, RP_MP)
          sz = aint(qkt + r + HALO-1.0_RP_MP, RP_MP)

          ix = int(sx - (HALO-1.0_RP_MP), RP_MP )
          iy = int(sy - (HALO-1.0_RP_MP), RP_MP )
          iz = int(sz - (HALO-1.0_RP_MP), RP_MP )

          sx = sx - p - (HALO-1.0_RP_MP)
          sy = sy - q - (HALO-1.0_RP_MP)
          sz = sz - r - (HALO-1.0_RP_MP)

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = ( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) ) * 0.5_RP_MP
          VELXC_0 = VELX0 + VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2)
          VELXC_1 = VELX1 + VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2)
          tmp_i(n) = (QG1-sx) * c1 * sx + (QG1-sx)*VELXC_0 + sx * VELXC_1

          c2 = ( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) ) * 0.5_RP_MP
          VELYC_0 = VELY0 + VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2)
          VELYC_1 = VELY1 + VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2)
          tmp_j(n) = (QG1-sy) * c2 * sy + (QG1-sy)*VELYC_0 + sy * VELYC_1

          c3 = ( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) ) * 0.5_RP_MP
          VELZC_0 = VELZ0 + VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2)
          VELZC_1 = VELZ1 + VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2)
          tmp_k(n) = (QG1-sz) * c3 * sz + (QG1-sz)*VELZC_0 + sz * VELZC_1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          if( qk(n) == INVALID ) then
             tmp_i(n-m+1) = 0_IP_POS
             tmp_j(n-m+1) = 0_IP_POS
             tmp_k(n-m+1) = 0_IP_POS
          else
             tmp_i(n-m+1) = qi(n) + anint(qit2 * 0.5_RP_MP,RP_MP)
             tmp_j(n-m+1) = qj(n) + anint(qjt2 * 0.5_RP_MP,RP_MP)
             tmp_k(n-m+1) = qk(n) + anint(qkt2 * 0.5_RP_MP,RP_MP)
          endif

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO, RP_MP)
          sy = aint(qjt + q + HALO, RP_MP)
          sz = aint(qkt + r + HALO, RP_MP)

          ix = int(sx-HALO, RP_MP)
          iy = int(sy-HALO, RP_MP)
          iz = int(sz-HALO, RP_MP)

          sx = sx - p - HALO
          sy = sy - q - HALO
          sz = sz - r - HALO

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = ( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) ) * 0.5_RP_MP
          VELXC_0 = VELX0 + VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2)
          VELXC_1 = VELX1 + VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2)
          tmp_i(n) = (QG1-sx) * c1 * sx + (QG1-sx)*VELXC_0 + sx * VELXC_1

          c2 = ( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) ) * 0.5_RP_MP
          VELYC_0 = VELY0 + VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2)
          VELYC_1 = VELY1 + VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2)
          tmp_j(n) = (QG1-sy) * c2 * sy + (QG1-sy)*VELYC_0 + sy * VELYC_1

          c3 = ( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) ) * 0.5_RP_MP
          VELZC_0 = VELZ0 + VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2)
          VELZC_1 = VELZ1 + VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2)
          tmp_k(n) = (QG1-sz) * c3 * sz + (QG1-sz)*VELZC_0 + sz * VELZC_1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          if( qk(n) == INVALID ) cycle

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          qi(n) = qi(n) + anint(qit2,RP_MP)
          qj(n) = qj(n) + anint(qjt2,RP_MP)
          qk(n) = qk(n) + anint(qkt2,RP_MP)

       enddo

    enddo

 end subroutine particle_advection_cgrid_dci2_rk2_rp

!OCL SERIAL
 subroutine particle_advection_cgrid_dci2_rk2_rp_b1( &
    KS, KE, IS, IE, JS, JE, &
    VELZ, VELX, VELY, &
    VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ, &
    sd_num, sd_vz, qk, qi, qj )
    use m_sdm_common, only: &
       RP_MP, &
       QG_IP => QGRID, &
       INVALID, &
       SHIFT => SHIFT_BITS
    integer, intent(in)  :: KS, KE
    integer, intent(in)  :: IS, IE
    integer, intent(in)  :: JS, JE

    integer,parameter :: BHALO = 1

    real(RP_MP), intent(in) :: VELZ(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELZ_DX(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELZ_DY(-BHALO:KE-KS+BHALO+1,-BHALO:IE-IS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX_DY(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELX_DZ(-BHALO:IE-IS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:JE-JS+BHALO)
    real(RP_MP), intent(in) :: VELY(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    real(RP_MP), intent(in) :: VELY_DX(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)
    real(RP_MP), intent(in) :: VELY_DZ(-BHALO:JE-JS+BHALO+1,-BHALO:KE-KS+BHALO,-BHALO:IE-IS+BHALO)

    integer, intent(in)  :: sd_num
    real(RP_MP), intent(in)    :: sd_vz(1:sd_num)
    real(RP_MP) :: qk(sd_num), qi(sd_num), qj(sd_num)

    ! blocking
    integer, parameter :: nb=2048 ! size on l1d cache
    real(RP_MP) :: tmp_k(nb)
    real(RP_MP) :: tmp_i(nb)
    real(RP_MP) :: tmp_j(nb)

    integer :: n, m

    real(RP_MP) :: sx, sy, sz

    real(RP_MP) :: velx0, velx1
    real(RP_MP) :: vely0, vely1
    real(RP_MP) :: velz0, velz1
    real(RP_MP) :: vely_dx0, vely_dx1
    real(RP_MP) :: velz_dx0, velz_dx1
    real(RP_MP) :: velx_dy0, velx_dy1
    real(RP_MP) :: velz_dy0, velz_dy1
    real(RP_MP) :: velx_dz0, velx_dz1
    real(RP_MP) :: vely_dz0, vely_dz1

    real(RP_MP) :: VELXC_0, VELXC_1
    real(RP_MP) :: VELYC_0, VELYC_1
    real(RP_MP) :: VELZC_0, VELZC_1
    real(RP_MP) :: c1, c2, c3

    real(RP_MP) :: qit, qjt, qkt
    real(RP_MP)  :: qit2, qjt2, qkt2
    integer(RP_MP) :: ix, iy, iz

    real(RP_MP),parameter :: HALO=BHALO
    real(RP_MP) :: QG, QG1, QG2
    real(RP_MP) :: fac_shift
    real(RP_MP) :: p, q, r

    QG  = QG_IP

    fac_shift = 1.0_RP_MP / 2.0_RP_MP ** SHIFT
    QG1 = QG * fac_shift
    QG2 = QG * 0.5_RP_MP * fac_shift

    p = shifta(IE-IS+1,1)
    q = shifta(JE-JS+1,1)
    r = shifta(KE-KS+1,1)

    do m=1, sd_num, nb

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = qi(n)
          qjt2 = qj(n)
          qkt2 = qk(n)

          if( qkt2 == INVALID ) then
             qit2 = 0_IP_POS
             qjt2 = 0_IP_POS
             qkt2 = 0_IP_POS
          endif

          tmp_i(n-m+1) = qit2
          tmp_j(n-m+1) = qjt2
          tmp_k(n-m+1) = qkt2

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO-1.0_RP_MP, RP_MP)
          sy = aint(qjt + q + HALO-1.0_RP_MP, RP_MP)
          sz = aint(qkt + r + HALO-1.0_RP_MP, RP_MP)

          ix = int(sx - (HALO-1.0_RP_MP), RP_MP )
          iy = int(sy - (HALO-1.0_RP_MP), RP_MP )
          iz = int(sz - (HALO-1.0_RP_MP), RP_MP )

          sx = sx - p - (HALO-1.0_RP_MP)
          sy = sy - q - (HALO-1.0_RP_MP)
          sz = sz - r - (HALO-1.0_RP_MP)

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = ( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) ) * 0.5_RP_MP
          VELXC_0 = VELX0 + VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2)
          VELXC_1 = VELX1 + VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2)
          tmp_i(n) = (QG1-sx) * c1 * sx + (QG1-sx)*VELXC_0 + sx * VELXC_1

          c2 = ( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) ) * 0.5_RP_MP
          VELYC_0 = VELY0 + VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2)
          VELYC_1 = VELY1 + VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2)
          tmp_j(n) = (QG1-sy) * c2 * sy + (QG1-sy)*VELYC_0 + sy * VELYC_1

          c3 = ( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) ) * 0.5_RP_MP
          VELZC_0 = VELZ0 + VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2)
          VELZC_1 = VELZ1 + VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2)
          tmp_k(n) = (QG1-sz) * c3 * sz + (QG1-sz)*VELZC_0 + sz * VELZC_1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          if( qk(n) == INVALID ) then
             tmp_i(n-m+1) = 0_IP_POS
             tmp_j(n-m+1) = 0_IP_POS
             tmp_k(n-m+1) = 0_IP_POS
          else
             tmp_i(n-m+1) = qi(n) + anint(qit2 * 0.5_RP_MP,RP_MP)
             tmp_j(n-m+1) = qj(n) + anint(qjt2 * 0.5_RP_MP,RP_MP)
             tmp_k(n-m+1) = qk(n) + anint(qkt2 * 0.5_RP_MP,RP_MP)
          endif

       enddo

!$omp simd
       do n = 1, min(nb, sd_num-m+1)

          qit = tmp_i(n) * fac_shift
          qjt = tmp_j(n) * fac_shift
          qkt = tmp_k(n) * fac_shift

          sx = aint(qit + p + HALO, RP_MP)
          sy = aint(qjt + q + HALO, RP_MP)
          sz = aint(qkt + r + HALO, RP_MP)

          ix = int(sx-HALO, RP_MP)
          iy = int(sy-HALO, RP_MP)
          iz = int(sz-HALO, RP_MP)

          sx = sx - p - HALO
          sy = sy - q - HALO
          sz = sz - r - HALO

          sx = qit - sx * QG1
          sy = qjt - sy * QG1
          sz = qkt - sz * QG1

          velx0 = VELX(ix,iz,iy)
          velx1 = VELX(ix+1,iz,iy)

          velx_dy0 = VELX_DY(ix,iz,iy)
          velx_dy1 = VELX_DY(ix+1,iz,iy)

          velx_dz0 = VELX_DZ(ix,iz,iy)
          velx_dz1 = VELX_DZ(ix+1,iz,iy)

          vely0 = VELY(iy,iz,ix)
          vely1 = VELY(iy+1,iz,ix)

          vely_dx0 = VELY_DX(iy,iz,ix)
          vely_dx1 = VELY_DX(iy+1,iz,ix)

          vely_dz0 = VELY_DZ(iy,iz,ix)
          vely_dz1 = VELY_DZ(iy+1,iz,ix)

          velz0 = VELZ(iz,ix,iy)
          velz1 = VELZ(iz+1,ix,iy)

          velz_dx0 = VELZ_DX(iz,ix,iy)
          velz_dx1 = VELZ_DX(iz+1,ix,iy)

          velz_dy0 = VELZ_DY(iz,ix,iy)
          velz_dy1 = VELZ_DY(iz+1,ix,iy)

          c1 = ( ( VELY_DX1 - VELY_DX0 ) + ( VELZ_DX1 - VELZ_DX0 ) ) * 0.5_RP_MP
          VELXC_0 = VELX0 + VELX_DY0 * (sy-QG2) + VELX_DZ0 * (sz-QG2)
          VELXC_1 = VELX1 + VELX_DY1 * (sy-QG2) + VELX_DZ1 * (sz-QG2)
          tmp_i(n) = (QG1-sx) * c1 * sx + (QG1-sx)*VELXC_0 + sx * VELXC_1

          c2 = ( ( VELX_DY1 - VELX_DY0 ) + ( VELZ_DY1 - VELZ_DY0 ) ) * 0.5_RP_MP
          VELYC_0 = VELY0 + VELY_DX0 * (sx-QG2) + VELY_DZ0 * (sz-QG2)
          VELYC_1 = VELY1 + VELY_DX1 * (sx-QG2) + VELY_DZ1 * (sz-QG2)
          tmp_j(n) = (QG1-sy) * c2 * sy + (QG1-sy)*VELYC_0 + sy * VELYC_1

          c3 = ( ( VELX_DZ1 - VELX_DZ0 ) + ( VELY_DZ1 - VELY_DZ0 ) ) * 0.5_RP_MP
          VELZC_0 = VELZ0 + VELZ_DX0 * (sx-QG2) + VELZ_DY0 * (sy-QG2)
          VELZC_1 = VELZ1 + VELZ_DX1 * (sx-QG2) + VELZ_DY1 * (sy-QG2)
          tmp_k(n) = (QG1-sz) * c3 * sz + (QG1-sz)*VELZC_0 + sz * VELZC_1

       enddo

!$omp simd
       do n = m, min(m+nb-1, sd_num)

          if( qk(n) == INVALID ) cycle

          qit2 = tmp_i(n-m+1)
          qjt2 = tmp_j(n-m+1)
          qkt2 = tmp_k(n-m+1) - sd_vz(n)

          qi(n) = qi(n) + anint(qit2,RP_MP)
          qj(n) = qj(n) + anint(qjt2,RP_MP)
          qk(n) = qk(n) + anint(qkt2,RP_MP)

       enddo

    enddo

 end subroutine particle_advection_cgrid_dci2_rk2_rp_b1

 subroutine sdm_momtrans( KA, KS, KE, IA, IS, IE, JA, JS, JE, rhow, dt, MOMZ )
     use scale_const, only: &
        GRAV => CONST_GRAV
     integer,  intent(in) :: KA, KS, KE
     integer,  intent(in) :: IA, IS, IE
     integer,  intent(in) :: JA, JS, JE
     real(RP), intent(in) :: rhow(KA,IA,JA)
     real(DP), intent(in) :: dt
     real(RP), intent(inout) :: MOMZ(KA,IA,JA)

    integer :: i,j,k

    !$omp parallel do private(k,i,j) collapse(2)
    do j = JS, JE
       do i = IS, IE
          MOMZ(KS-1,i,j) = 0
          do k = KS, KE-1
             MOMZ(k,i,j) = MOMZ(k,i,j) - 0.5_RP*( rhow(k,i,j) + rhow(k+1,i,j) )*GRAV*dt
          enddo
          MOMZ(KE,i,j) = 0
       enddo
    enddo

    return
 end subroutine sdm_momtrans

   subroutine get_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE, DENS, MOMZ, MOMX, MOMY, VELZ, VELX, VELY )
      integer, intent(in) :: KA, KS, KE
      integer, intent(in) :: IA, IS, IE
      integer, intent(in) :: JA, JS, JE
      real(RP), intent(in)  :: DENS(KA,IA,JA)
      real(RP), intent(in)  :: MOMZ(KA,IA,JA)
      real(RP), intent(in)  :: MOMX(KA,IA,JA)
      real(RP), intent(in)  :: MOMY(KA,IA,JA)
      real(RP), intent(out) :: VELZ(KA,IA,JA)
      real(RP), intent(out) :: VELX(KA,IA,JA)
      real(RP), intent(out) :: VELY(KA,IA,JA)

      integer :: i, j, k

      !$omp parallel private(k,i,j)

      !$omp do collapse(2)
      do j = JS, JE
         do i = IS, IE
            do k = KS, KE-1
               VELZ(k,i,j) = 2.0_RP * MOMZ(k,i,j) / ( DENS(k,i,j)+DENS(k+1,i,j) )
            enddo
            VELZ(1:KS-1,i,j) = 0.0_RP
            VELZ(KE:KA,i,j)  = 0.0_RP
         enddo
      enddo
      !$omp end do nowait

      !$omp do collapse(2)
      do j = JS, JE
         do i = IS, IE
            do k = KS, KE
               VELX(k,i,j) = 2.0_RP * MOMX(k,i,j) / ( DENS(k,i,j)+DENS(k,i+1,j) )
            enddo
            VELX(1:KS-1,i,j)  = VELX(KS,i,j)
            VELX(KE+1:KA,i,j) = VELX(KE,i,j)
         enddo
      enddo
      !$omp end do nowait

      !$omp do collapse(2)
      do j = JS, JE
         do i = IS, IE
            do k = KS, KE
               VELY(k,i,j) = 2.0_RP * MOMY(k,i,j) / ( DENS(k,i,j)+DENS(k,i,j+1) )
            enddo
            VELY(1:KS-1,i,j)  = VELY(KS,i,j)
            VELY(KE+1:KA,i,j) = VELY(KE,i,j)
         enddo
      enddo
      !$omp end do

      !$omp end parallel

      return
   end subroutine get_velocity

   subroutine get_derivative_of_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      VELZ, VELX, VELY, &
      DZ, DX, DY, VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ )
      integer, intent(in)   :: KA, KS, KE
      integer, intent(in)   :: IA, IS, IE
      integer, intent(in)   :: JA, JS, JE
      real(RP), intent(in)  :: VELZ(KA,IA,JA)
      real(RP), intent(in)  :: VELX(KA,IA,JA)
      real(RP), intent(in)  :: VELY(KA,IA,JA)
      real(RP), intent(in)  :: DZ, DX, DY
      real(RP), intent(out) :: VELZ_DX(KA,IA,JA), VELZ_DY(KA,IA,JA)
      real(RP), intent(out) :: VELX_DY(KA,IA,JA), VELX_DZ(KA,IA,JA)
      real(RP), intent(out) :: VELY_DX(KA,IA,JA), VELY_DZ(KA,IA,JA)

      integer :: i, j, k

      !$omp parallel private(k,i,j)

      !$omp do collapse(2)
      do j = JS, JE
         do i = IS, IE
            do k = KS, KE
               VELZ_DX(k,i,j) = ( VELZ(k,i+1,j) - VELZ(k,i-1,j) ) / (2.0_RP*DX)
               VELZ_DY(k,i,j) = ( VELZ(k,i,j+1) - VELZ(k,i,j-1) ) / (2.0_RP*DY)
            enddo
            VELZ_DX(1:KS-1,i,j)  = 0.0_RP
            VELZ_DY(1:KS-1,i,j)  = 0.0_RP
            VELZ_DX(KE+1:KA,i,j) = 0.0_RP
            VELZ_DY(KE+1:KA,i,j) = 0.0_RP
         enddo
      enddo
      !$omp end do nowait

      !$omp do collapse(2)
      do j = JS, JE
         do i = IS-1, IE
            do k = KS, KE
               VELX_DY(k,i,j) = ( VELX(k,i,j+1) - VELX(k,i,j-1) ) / (2.0_RP*DY)
               VELX_DZ(k,i,j) = ( VELX(k+1,i,j) - VELX(k-1,i,j) ) / (2.0_RP*DZ)
            enddo
            VELX_DY(1:KS-1,i,j)  = VELX_DY(KS,i,j)
            VELX_DZ(1:KS-1,i,j)  = VELX_DZ(KS,i,j)
            VELX_DY(KE+1:KA,i,j) = VELX_DY(KE,i,j)
            VELX_DZ(KE+1:KA,i,j) = VELX_DZ(KE,i,j)
         enddo
      enddo
      !$omp end do nowait

      !$omp do collapse(2)
      do j = JS-1, JE
         do i = IS, IE
            do k = KS, KE
               VELY_DX(k,i,j) = ( VELY(k,i+1,j) - VELY(k,i-1,j) ) / (2.0_RP*DX)
               VELY_DZ(k,i,j) = ( VELY(k+1,i,j) - VELY(k-1,i,j) ) / (2.0_RP*DZ)
            enddo
            VELY_DX(1:KS-1,i,j)  = VELY_DX(KS,i,j)
            VELY_DZ(1:KS-1,i,j)  = VELY_DZ(KS,i,j)
            VELY_DX(KE+1:KA,i,j) = VELY_DX(KE,i,j)
            VELY_DZ(KE+1:KA,i,j) = VELY_DZ(KE,i,j)
         enddo
      enddo
      !$omp end do

      !$omp end parallel

      return
   end subroutine get_derivative_of_velocity

!OCL SERIAL
  subroutine sdm_getvz(dim, dens, temp, pres, &
     sd_num, idx, sd_r, &
     sd_vz, &
     ilist )
    use scale_const, only: &
    !     grav_mks => CONST_GRAV, &
    !     rhow_mks => CONST_DWATR, &
    !     pstd_mks => CONST_Pstd, &
    !     p0 => CONST_PRE00, &
       CONST_TEM00

    integer,  intent(in) :: dim
    real(RP), intent(in) :: dens(dim)
    real(RP), intent(in) :: temp(dim)
    real(RP), intent(in) :: pres(dim)

    integer, intent(in)     :: sd_num             ! number of super-droplets
    integer(IP_IDX), intent(in)  :: idx(1:sd_num) ! index of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num)     ! equivalent radius of super-droplets

    real(RP_MP), intent(out) :: sd_vz(1:sd_num)   ! terminal velocity of super-droplets in real space
    logical, intent(in), optional :: ilist(dim)

    integer :: ilist_s(1:sd_num)
    integer :: ilist_m(1:sd_num)
    integer :: ilist_l(1:sd_num)

    real(RP_MP) :: c_grid(dim)
    real(RP_MP) :: tmp_grid1(dim)
    real(RP_MP) :: tmp_grid2(dim)

    ! Local parameters
    real(RP_MP), parameter :: t0 = CONST_TEM00
    real(RP_MP), parameter :: grav = 9.80665E+2_RP_MP       ! gravity acceleration [cm/s^2]
    real(RP_MP), parameter :: rhow = 1.0_RP_MP              ! density of water [g/cm^3]
    real(RP_MP), parameter :: lb4l = 6.62E-6_RP_MP          ! base length[cm] for mean free path  of air molecules
    real(RP_MP), parameter :: pb4l = 1013.25_RP_MP          ! base pressure[hPa] for mean free path of air molecules
    real(RP_MP), parameter :: tb4l = 293.15_RP_MP           ! base temperarure[20C] for mean free path of air molecules
    real(RP_MP), parameter :: visb4l = 1.818E-4_RP_MP       ! base dynamic viscosity[g/(cm*s)] for mean free path of air molecules
    real(RP_MP), parameter :: um2cm = 1.E-4_RP_MP           ! converter of unit [um] => [cm]
    real(RP_MP), parameter :: cm2m = 1.E-2_RP_MP            ! converter of unit [cm] => [m]
    real(RP_MP), parameter :: pa2hpa = 1.E-2_RP_MP          ! converter of unit [Pa] => [hPa]
    real(RP_MP), parameter :: kgm2gcm = 1.E-3_RP_MP         ! converter of unit [kg/m^3] => [g/cm^3]

    real(RP_MP) :: sd_dia    ! diameter[cm] of super-droplets
    real(RP_MP) :: sd_p      ! pressure[hPa] at the location of super-droplets
    real(RP_MP) :: sd_rd     ! air density[g/cm^3] at the location of super-droplets
    real(RP_MP) :: sd_sigma  ! water tension[N/m*10^3=g/s^2] of super-droplets
    real(RP_MP) :: sd_t      ! temperature[K] at the location of super-droplets
    real(RP_MP) :: sd_visco  ! dynamic viscosity[g/(cm*s)] at the location of super-droplets
    real(RP_MP) :: bond      ! modified Bond number
    real(RP_MP) :: csc       ! slip correction factor
    real(RP_MP) :: gxdrow    ! = grav * (rhow-sd_rd)
    real(RP_MP) :: nda       ! Davies number
    real(RP_MP) :: npp       ! physical property number
    real(RP_MP) :: nre       ! Reynolds number

    real(RP_MP) :: x         ! temporary
    real(RP_MP) :: y         ! temporary
    real(RP_MP) :: tau       ! temporary
    real(RP_MP) :: tdeg      ! temporary
    real(RP_MP) :: idia

    integer :: i, n, m
    integer :: tlist_s, tlist_m, tlist_l
    integer :: scnt, mcnt, lcnt

    scnt = 0
    mcnt = 0
    lcnt = 0

    if( present(ilist) ) then

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          if( .not. ilist(i) ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia<=1.9E-3_RP_MP ) then

             !== small cloud droplets ==!
             scnt = scnt + 1
             ilist_s(scnt) = n

          else if( sd_dia<=1.07E-1_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          else

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          end if

       end do

    endif

    tlist_s = scnt
    tlist_m = mcnt
    tlist_l = lcnt

    !### small cloud droplets ###!

    if( tlist_s>0 .or. (.not. present(ilist)) ) then

       ! Calculate terminal velocity of super-droplets

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n)  = gxdrow / ( 18.0_RP_MP * sd_visco )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2 * cm2m
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)

       enddo

       if( present(ilist) ) then

          !$omp simd
          do m=1,tlist_s
             n = ilist_s(m)

             i = idx(n)

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             sd_vz(n) = c_grid(i) * csc * sd_dia

          end do

       else

!OCL SIMD
          do n = 1, sd_num

             i = idx(n)
             if( i<=0 ) cycle

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             if( sd_dia > 1.07E-1_RP_MP / (2.0_RP_MP*um2cm) ) then
                lcnt = lcnt + 1
             elseif( sd_dia > 1.9E-3_RP_MP / (2.0_RP_MP*um2cm) ) then
                mcnt = mcnt + 1
             endif

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             sd_vz(n) = c_grid(i) * csc * sd_dia

          end do

          tlist_m = mcnt
          tlist_l = lcnt

       endif

    end if

    if( ( .not. present(ilist) ) .and. ( tlist_m>0 .or. tlist_l>0 ) ) then

       mcnt = 0
       lcnt = 0

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia > 1.07E-1_RP_MP ) then

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          elseif( sd_dia > 1.9E-3_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          end if

       end do

    endif


    !### large cloud droplets and small raindrops ###!

    if( tlist_m>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n) = sd_rd * (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_visco*sd_visco)

          tmp_grid2(n) = sd_visco / sd_rd

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**3
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_m
          n = ilist_m(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)

          !== Davies number ==!
          nda = c_grid(i) * sd_dia * sd_dia * sd_dia

          !== Reynolds number ==!
          !csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) / sd_dia
          idia = 1.0_RP_MP / sd_dia
          csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) * idia

          x = log(nda)

          ! Honor's rule
          y = x * vz_b(7) + vz_b(6)
          y = x * y + vz_b(5)
          y = x * y + vz_b(4)
          y = x * y + vz_b(3)
          y = x * y + vz_b(2)
          y = x * y + vz_b(1)

          nre = csc * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          !sd_vz(n) = tmp_grid2(i)*nre / sd_dia
          sd_vz(n) = tmp_grid2(i) * nre * idia

       end do

    end if

    !### raindrops ###!

    if( tlist_l>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== surface tension [N/m*10^3=g/s^2]   ==!
          !==               (Holten et al. 2005) ==!
          tau = 1.0_RP_MP - sd_t/647.0960_RP_MP
          sd_sigma = 0.2358_RP_MP * exp( 1.2560_RP_MP*log(tau) ) * ( 1.0_RP_MP - 0.6250_RP_MP*tau )

          if( sd_t<267.5_RP_MP ) then
             tau = tanh( (sd_t-243.9_RP_MP)/35.35_RP_MP )
             sd_sigma = sd_sigma - 2.854E-3_RP_MP * tau + 1.666E-3_RP_MP
          end if

          sd_sigma = sd_sigma * 1.E+3_RP_MP  !! N/m => g/s^2
          c_grid(n) = (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_sigma)

          tmp_grid2(n) = sd_visco / sd_rd

          !== physical property number ==!
          npp = (sd_rd*sd_rd) * (sd_sigma*sd_sigma*sd_sigma) / (gxdrow*sd_visco*sd_visco*sd_visco*sd_visco)
          tmp_grid1(n) = exp( log(npp) / 6.0_RP_MP )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_l
          n = ilist_l(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)
          ! Assume d=7mm if the droplet is too large. Beard formula (1976) is only applicable to d<7mm
          sd_dia = min(sd_dia,0.7_RP_MP/(2.0_RP_MP*um2cm))

          !== modified Bond number ==!
          bond = c_grid(i) * sd_dia * sd_dia

          !== physical property number ==!
          npp = tmp_grid1(i)

          !== Reynolds number ==!
          bond = bond * npp
          x = log( bond )

          ! Honor's rule
          y = x * vz_c(6) + vz_c(5)
          y = x * y + vz_c(4)
          y = x * y + vz_c(3)
          y = x * y + vz_c(2)
          y = x * y + vz_c(1)

          nre = npp * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          sd_vz(n) = tmp_grid2(i) * nre / sd_dia

       end do

    end if

    return
  end subroutine sdm_getvz

!OCL SERIAL
  subroutine sdm_getvz_fac(dim, dens, temp, pres, &
     sd_num, idx, sd_r, &
     fac, sd_vz, &
     ilist )
    use scale_const, only: &
    !     grav_mks => CONST_GRAV, &
    !     rhow_mks => CONST_DWATR, &
    !     pstd_mks => CONST_Pstd, &
    !     p0 => CONST_PRE00, &
       CONST_TEM00

    integer,  intent(in) :: dim
    real(RP), intent(in) :: dens(dim)
    real(RP), intent(in) :: temp(dim)
    real(RP), intent(in) :: pres(dim)

    integer, intent(in)     :: sd_num             ! number of super-droplets
    integer(IP_IDX), intent(in)  :: idx(1:sd_num) ! index of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num)     ! equivalent radius of super-droplets
    real(RP_MP), intent(in) :: fac

    real(RP_MP), intent(out) :: sd_vz(1:sd_num)   ! terminal velocity of super-droplets in real space
    logical, intent(in), optional :: ilist(dim)

    integer :: ilist_s(1:sd_num)
    integer :: ilist_m(1:sd_num)
    integer :: ilist_l(1:sd_num)

    real(RP_MP) :: c_grid(dim)
    real(RP_MP) :: tmp_grid1(dim)
    real(RP_MP) :: tmp_grid2(dim)

    ! Local parameters
    real(RP_MP), parameter :: t0 = CONST_TEM00
    real(RP_MP), parameter :: grav = 9.80665E+2_RP_MP       ! gravity acceleration [cm/s^2]
    real(RP_MP), parameter :: rhow = 1.0_RP_MP              ! density of water [g/cm^3]
    real(RP_MP), parameter :: lb4l = 6.62E-6_RP_MP          ! base length[cm] for mean free path  of air molecules
    real(RP_MP), parameter :: pb4l = 1013.25_RP_MP          ! base pressure[hPa] for mean free path of air molecules
    real(RP_MP), parameter :: tb4l = 293.15_RP_MP           ! base temperarure[20C] for mean free path of air molecules
    real(RP_MP), parameter :: visb4l = 1.818E-4_RP_MP       ! base dynamic viscosity[g/(cm*s)] for mean free path of air molecules
    real(RP_MP), parameter :: um2cm = 1.E-4_RP_MP           ! converter of unit [um] => [cm]
    real(RP_MP), parameter :: cm2m = 1.E-2_RP_MP            ! converter of unit [cm] => [m]
    real(RP_MP), parameter :: pa2hpa = 1.E-2_RP_MP          ! converter of unit [Pa] => [hPa]
    real(RP_MP), parameter :: kgm2gcm = 1.E-3_RP_MP         ! converter of unit [kg/m^3] => [g/cm^3]

    real(RP_MP) :: sd_dia    ! diameter[cm] of super-droplets
    real(RP_MP) :: sd_p      ! pressure[hPa] at the location of super-droplets
    real(RP_MP) :: sd_rd     ! air density[g/cm^3] at the location of super-droplets
    real(RP_MP) :: sd_sigma  ! water tension[N/m*10^3=g/s^2] of super-droplets
    real(RP_MP) :: sd_t      ! temperature[K] at the location of super-droplets
    real(RP_MP) :: sd_visco  ! dynamic viscosity[g/(cm*s)] at the location of super-droplets
    real(RP_MP) :: bond      ! modified Bond number
    real(RP_MP) :: csc       ! slip correction factor
    real(RP_MP) :: gxdrow    ! = grav * (rhow-sd_rd)
    real(RP_MP) :: nda       ! Davies number
    real(RP_MP) :: npp       ! physical property number
    real(RP_MP) :: nre       ! Reynolds number

    real(RP_MP) :: x         ! temporary
    real(RP_MP) :: y         ! temporary
    real(RP_MP) :: tau       ! temporary
    real(RP_MP) :: tdeg      ! temporary
    real(RP_MP) :: idia

    integer :: i, n, m
    integer :: tlist_s, tlist_m, tlist_l
    integer :: scnt, mcnt, lcnt

    scnt = 0
    mcnt = 0
    lcnt = 0

    if( present(ilist) ) then

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          if( .not. ilist(i) ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia<=1.9E-3_RP_MP ) then

             !== small cloud droplets ==!
             scnt = scnt + 1
             ilist_s(scnt) = n

          else if( sd_dia<=1.07E-1_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          else

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          end if

       end do

    endif

    tlist_s = scnt
    tlist_m = mcnt
    tlist_l = lcnt

    !### small cloud droplets ###!

    if( tlist_s>0 .or. (.not. present(ilist)) ) then

       ! Calculate terminal velocity of super-droplets

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n)  = gxdrow / ( 18.0_RP_MP * sd_visco )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2 * cm2m
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)

       enddo

       if( present(ilist) ) then

          !$omp simd
          do m=1,tlist_s
             n = ilist_s(m)

             i = idx(n)

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             sd_vz(n) = c_grid(i) * csc * sd_dia * fac

          end do

       else

!OCL SIMD
          do n = 1, sd_num

             i = idx(n)
             if( i<=0 ) cycle

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             if( sd_dia > 1.07E-1_RP_MP / (2.0_RP_MP*um2cm) ) then
                lcnt = lcnt + 1
             elseif( sd_dia > 1.9E-3_RP_MP / (2.0_RP_MP*um2cm) ) then
                mcnt = mcnt + 1
             endif

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             sd_vz(n) = c_grid(i) * csc * sd_dia * fac

          end do

          tlist_m = mcnt
          tlist_l = lcnt

       endif

    end if

    if( ( .not. present(ilist) ) .and. ( tlist_m>0 .or. tlist_l>0 ) ) then

       mcnt = 0
       lcnt = 0

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia > 1.07E-1_RP_MP ) then

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          elseif( sd_dia > 1.9E-3_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          end if

       end do

    endif


    !### large cloud droplets and small raindrops ###!

    if( tlist_m>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n) = sd_rd * (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_visco*sd_visco)

          tmp_grid2(n) = sd_visco / sd_rd

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**3
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_m
          n = ilist_m(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)

          !== Davies number ==!
          nda = c_grid(i) * sd_dia * sd_dia * sd_dia

          !== Reynolds number ==!
          !csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) / sd_dia
          idia = 1.0_RP_MP / sd_dia
          csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) * idia

          x = log(nda)

          ! Honor's rule
          y = x * vz_b(7) + vz_b(6)
          y = x * y + vz_b(5)
          y = x * y + vz_b(4)
          y = x * y + vz_b(3)
          y = x * y + vz_b(2)
          y = x * y + vz_b(1)

          nre = csc * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          !sd_vz(n) = tmp_grid2(i)*nre / sd_dia
          sd_vz(n) = tmp_grid2(i) * nre * idia * fac

       end do

    end if

    !### raindrops ###!

    if( tlist_l>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== surface tension [N/m*10^3=g/s^2]   ==!
          !==               (Holten et al. 2005) ==!
          tau = 1.0_RP_MP - sd_t/647.0960_RP_MP
          sd_sigma = 0.2358_RP_MP * exp( 1.2560_RP_MP*log(tau) ) * ( 1.0_RP_MP - 0.6250_RP_MP*tau )

          if( sd_t<267.5_RP_MP ) then
             tau = tanh( (sd_t-243.9_RP_MP)/35.35_RP_MP )
             sd_sigma = sd_sigma - 2.854E-3_RP_MP * tau + 1.666E-3_RP_MP
          end if

          sd_sigma = sd_sigma * 1.E+3_RP_MP  !! N/m => g/s^2
          c_grid(n) = (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_sigma)

          tmp_grid2(n) = sd_visco / sd_rd

          !== physical property number ==!
          npp = (sd_rd*sd_rd) * (sd_sigma*sd_sigma*sd_sigma) / (gxdrow*sd_visco*sd_visco*sd_visco*sd_visco)
          tmp_grid1(n) = exp( log(npp) / 6.0_RP_MP )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_l
          n = ilist_l(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)
          ! Assume d=7mm if the droplet is too large. Beard formula (1976) is only applicable to d<7mm
          sd_dia = min(sd_dia,0.7_RP_MP/(2.0_RP_MP*um2cm))

          !== modified Bond number ==!
          bond = c_grid(i) * sd_dia * sd_dia

          !== physical property number ==!
          npp = tmp_grid1(i)

          !== Reynolds number ==!
          bond = bond * npp
          x = log( bond )

          ! Honor's rule
          y = x * vz_c(6) + vz_c(5)
          y = x * y + vz_c(4)
          y = x * y + vz_c(3)
          y = x * y + vz_c(2)
          y = x * y + vz_c(1)

          nre = npp * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          sd_vz(n) = tmp_grid2(i) * nre / sd_dia * fac

       end do

    end if

    return
  end subroutine sdm_getvz_fac

!OCL SERIAL
  subroutine sdm_getvz_ipos(dim, dens, temp, pres, &
     sd_num, idx, sd_r, &
     fac, sd_vz, &
     ilist )
    use scale_const, only: &
    !     grav_mks => CONST_GRAV, &
    !     rhow_mks => CONST_DWATR, &
    !     pstd_mks => CONST_Pstd, &
    !     p0 => CONST_PRE00, &
       CONST_TEM00

    integer,  intent(in) :: dim
    real(RP), intent(in) :: dens(dim)
    real(RP), intent(in) :: temp(dim)
    real(RP), intent(in) :: pres(dim)

    integer, intent(in)     :: sd_num             ! number of super-droplets
    integer(IP_IDX), intent(in)  :: idx(1:sd_num) ! index of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num)     ! equivalent radius of super-droplets

    integer(IP_POS), intent(out) :: sd_vz(1:sd_num)   ! terminal velocity of super-droplets in real space
    logical, intent(in), optional :: ilist(dim)

    real(RP_MP), intent(in) :: fac

    integer :: ilist_s(1:sd_num)
    integer :: ilist_m(1:sd_num)
    integer :: ilist_l(1:sd_num)

    real(RP_MP) :: c_grid(dim)
    real(RP_MP) :: tmp_grid1(dim)
    real(RP_MP) :: tmp_grid2(dim)

    ! Local parameters
    real(RP_MP), parameter :: t0 = CONST_TEM00
    real(RP_MP), parameter :: grav = 9.80665E+2_RP_MP       ! gravity acceleration [cm/s^2]
    real(RP_MP), parameter :: rhow = 1.0_RP_MP              ! density of water [g/cm^3]
    real(RP_MP), parameter :: lb4l = 6.62E-6_RP_MP          ! base length[cm] for mean free path  of air molecules
    real(RP_MP), parameter :: pb4l = 1013.25_RP_MP          ! base pressure[hPa] for mean free path of air molecules
    real(RP_MP), parameter :: tb4l = 293.15_RP_MP           ! base temperarure[20C] for mean free path of air molecules
    real(RP_MP), parameter :: visb4l = 1.818E-4_RP_MP       ! base dynamic viscosity[g/(cm*s)] for mean free path of air molecules
    real(RP_MP), parameter :: um2cm = 1.E-4_RP_MP           ! converter of unit [um] => [cm]
    real(RP_MP), parameter :: cm2m = 1.E-2_RP_MP            ! converter of unit [cm] => [m]
    real(RP_MP), parameter :: pa2hpa = 1.E-2_RP_MP          ! converter of unit [Pa] => [hPa]
    real(RP_MP), parameter :: kgm2gcm = 1.E-3_RP_MP         ! converter of unit [kg/m^3] => [g/cm^3]

    real(RP_MP) :: sd_dia    ! diameter[cm] of super-droplets
    real(RP_MP) :: sd_p      ! pressure[hPa] at the location of super-droplets
    real(RP_MP) :: sd_rd     ! air density[g/cm^3] at the location of super-droplets
    real(RP_MP) :: sd_sigma  ! water tension[N/m*10^3=g/s^2] of super-droplets
    real(RP_MP) :: sd_t      ! temperature[K] at the location of super-droplets
    real(RP_MP) :: sd_visco  ! dynamic viscosity[g/(cm*s)] at the location of super-droplets
    real(RP_MP) :: bond      ! modified Bond number
    real(RP_MP) :: csc       ! slip correction factor
    real(RP_MP) :: gxdrow    ! = grav * (rhow-sd_rd)
    real(RP_MP) :: nda       ! Davies number
    real(RP_MP) :: npp       ! physical property number
    real(RP_MP) :: nre       ! Reynolds number

    real(RP_MP) :: x         ! temporary
    real(RP_MP) :: y         ! temporary
    real(RP_MP) :: tau       ! temporary
    real(RP_MP) :: tdeg      ! temporary
    real(RP_MP) :: idia

    integer :: i, n, m
    integer :: tlist_s, tlist_m, tlist_l
    integer :: scnt, mcnt, lcnt

    scnt = 0
    mcnt = 0
    lcnt = 0

    if( present(ilist) ) then

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          if( .not. ilist(i) ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia<=1.9E-3_RP_MP ) then

             !== small cloud droplets ==!
             scnt = scnt + 1
             ilist_s(scnt) = n

          else if( sd_dia<=1.07E-1_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          else

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          end if

       end do

    endif

    tlist_s = scnt
    tlist_m = mcnt
    tlist_l = lcnt

    !### small cloud droplets ###!

    if( tlist_s>0 .or. (.not. present(ilist)) ) then

       ! Calculate terminal velocity of super-droplets

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n)  = gxdrow / ( 18.0_RP_MP * sd_visco )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2 * cm2m
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)

       enddo

       if( present(ilist) ) then

          !$omp simd
          do m=1,tlist_s
             n = ilist_s(m)

             i = idx(n)

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia
             sd_vz(n) = nint( c_grid(i) * csc * sd_dia * fac, RP_MP )

          end do

       else

!OCL SIMD
          do n = 1, sd_num

             i = idx(n)
             if( i<=0 ) cycle

             !== diameter[cm] of droplets ==!
             !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
             sd_dia = sd_r(n)

             if( sd_dia > 1.07E-1_RP_MP / (2.0_RP_MP*um2cm) ) then
                lcnt = lcnt + 1
             elseif( sd_dia > 1.9E-3_RP_MP / (2.0_RP_MP*um2cm) ) then
                mcnt = mcnt + 1
             endif

             !== terminal vecocity ==!
             !csc = 1.0_RP_MP + 2.510_RP_MP * ( tmp_grid1(i) / sd_dia )
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia * sd_dia

             csc = sd_dia + 2.510_RP_MP * tmp_grid1(i)
             !sd_vz(n) = ( c_grid(i) * csc * sd_dia * sd_dia ) * cm2m
             !sd_vz(n) = c_grid(i) * csc * sd_dia
             sd_vz(n) = nint( c_grid(i) * csc * sd_dia * fac, RP_MP )

          end do

          tlist_m = mcnt
          tlist_l = lcnt

       endif

    end if

    if( ( .not. present(ilist) ) .and. ( tlist_m>0 .or. tlist_l>0 ) ) then

       mcnt = 0
       lcnt = 0

!OCL SIMD
       do n=1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          sd_dia = 2.0_RP_MP * sd_r(n) * um2cm   !! diameter [um=>cm]

          if( sd_dia > 1.07E-1_RP_MP ) then

             !== raindrops ==!
             lcnt = lcnt + 1
             ilist_l(lcnt) = n

          elseif( sd_dia > 1.9E-3_RP_MP ) then

             !== large cloud droplets and small raindrops ==!
             mcnt = mcnt + 1
             ilist_m(mcnt) = n

          end if

       end do

    endif


    !### large cloud droplets and small raindrops ###!

    if( tlist_m>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== pressure ==!
          sd_p  = pres(n) * pa2hpa

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== mean free path of air molecules ==!
          tmp_grid1(n) = lb4l * (sd_visco/visb4l) * (pb4l/sd_p) * sqrt(sd_t/tb4l)

          c_grid(n) = sd_rd * (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_visco*sd_visco)

          tmp_grid2(n) = sd_visco / sd_rd

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**3
          tmp_grid1(n) = tmp_grid1(n) / (2.0_RP_MP * um2cm)
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_m
          n = ilist_m(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)

          !== Davies number ==!
          nda = c_grid(i) * sd_dia * sd_dia * sd_dia

          !== Reynolds number ==!
          !csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) / sd_dia
          idia = 1.0_RP_MP / sd_dia
          csc = 1.0_RP_MP + 2.510_RP_MP * tmp_grid1(i) * idia

          x = log(nda)

          ! Honor's rule
          y = x * vz_b(7) + vz_b(6)
          y = x * y + vz_b(5)
          y = x * y + vz_b(4)
          y = x * y + vz_b(3)
          y = x * y + vz_b(2)
          y = x * y + vz_b(1)

          nre = csc * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          !sd_vz(n) = tmp_grid2(i)*nre / sd_dia
          !sd_vz(n) = tmp_grid2(i) * nre * idia
          sd_vz(n) = nint( tmp_grid2(i) * nre * idia * fac, RP_MP )

       end do

    end if

    !### raindrops ###!

    if( tlist_l>0 ) then

       do n = 1, dim

          !== density of air ==!
          sd_rd = dens(n) * kgm2gcm
          gxdrow = grav * ( rhow - sd_rd )

          !== temperarure ==!
          sd_t = temp(n)

          !== dynamic viscosity (Pruppacher & Klett,1997) ==!
          tdeg = sd_t - t0     !! [K] => [degC]

          if( tdeg>=0 ) then
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg ) * 1.E-4_RP_MP
          else
             sd_visco = ( 1.7180_RP_MP + 4.9E-3_RP_MP*tdeg - 1.2E-5_RP_MP*tdeg*tdeg ) * 1.E-4_RP_MP
          end if

          !== surface tension [N/m*10^3=g/s^2]   ==!
          !==               (Holten et al. 2005) ==!
          tau = 1.0_RP_MP - sd_t/647.0960_RP_MP
          sd_sigma = 0.2358_RP_MP * exp( 1.2560_RP_MP*log(tau) ) * ( 1.0_RP_MP - 0.6250_RP_MP*tau )

          if( sd_t<267.5_RP_MP ) then
             tau = tanh( (sd_t-243.9_RP_MP)/35.35_RP_MP )
             sd_sigma = sd_sigma - 2.854E-3_RP_MP * tau + 1.666E-3_RP_MP
          end if

          sd_sigma = sd_sigma * 1.E+3_RP_MP  !! N/m => g/s^2
          c_grid(n) = (4.0_RP_MP*gxdrow)/(3.0_RP_MP*sd_sigma)

          tmp_grid2(n) = sd_visco / sd_rd

          !== physical property number ==!
          npp = (sd_rd*sd_rd) * (sd_sigma*sd_sigma*sd_sigma) / (gxdrow*sd_visco*sd_visco*sd_visco*sd_visco)
          tmp_grid1(n) = exp( log(npp) / 6.0_RP_MP )

          ! unit conversion to reduce computational cost
          c_grid(n) = c_grid(n) * (2.0_RP_MP * um2cm)**2
          tmp_grid2(n) = tmp_grid2(n) / (2.0_RP_MP * um2cm) * cm2m

       enddo

       !$omp simd
       do m=1,tlist_l
          n = ilist_l(m)

          i = idx(n)

          !== diameter[cm] of droplets ==!
          !sd_dia = 2.0_RP_MP * sd_r(n) * um2cm
          sd_dia = sd_r(n)
          ! Assume d=7mm if the droplet is too large. Beard formula (1976) is only applicable to d<7mm
          sd_dia = min(sd_dia,0.7_RP_MP/(2.0_RP_MP*um2cm))

          !== modified Bond number ==!
          bond = c_grid(i) * sd_dia * sd_dia

          !== physical property number ==!
          npp = tmp_grid1(i)

          !== Reynolds number ==!
          bond = bond * npp
          x = log( bond )

          ! Honor's rule
          y = x * vz_c(6) + vz_c(5)
          y = x * y + vz_c(4)
          y = x * y + vz_c(3)
          y = x * y + vz_c(2)
          y = x * y + vz_c(1)

          nre = npp * exp(y)

          !== terminal vecocity ==!
          !sd_vz(n) = (sd_visco*nre)/(sd_rd*sd_dia)
          !sd_vz(n) = ( tmp_grid2(i)*nre/sd_dia ) * cm2m
          !sd_vz(n) = tmp_grid2(i) * nre / sd_dia
          sd_vz(n) = nint( tmp_grid2(i) * nre / sd_dia * fac, RP_MP )

       end do

    end if

    return
  end subroutine sdm_getvz_ipos


end module m_sdm_motion
