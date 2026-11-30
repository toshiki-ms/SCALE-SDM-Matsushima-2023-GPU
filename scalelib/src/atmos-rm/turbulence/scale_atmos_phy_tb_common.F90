!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Turbulence
!!
!! @par Description
!!          Common routines for turbulence
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_phy_tb_common
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_tracer

#ifdef DEBUG
  use scale_debug, only: &
     CHECK
  use scale_const, only: &
     UNDEF  => CONST_UNDEF, &
     IUNDEF => CONST_UNDEF2
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_PHY_TB_calc_strain_tensor
  public :: ATMOS_PHY_TB_diffusion_solver
  public :: ATMOS_PHY_TB_calc_tend_MOMZ
  public :: ATMOS_PHY_TB_calc_tend_MOMX
  public :: ATMOS_PHY_TB_calc_tend_MOMY
  public :: ATMOS_PHY_TB_calc_tend_phi
  public :: ATMOS_PHY_TB_calc_flux_phi

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  subroutine ATMOS_PHY_TB_calc_strain_tensor( &
       S33_C, S11_C, S22_C, &
       S31_C, S12_C, S23_C, &
       S12_Z, S23_X, S31_Y, &
       S2,                  &
       DENS, MOMZ, MOMX, MOMY, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       FDZ  => ATMOS_GRID_CARTESC_FDZ,  &
       FDX  => ATMOS_GRID_CARTESC_FDX,  &
       FDY  => ATMOS_GRID_CARTESC_FDY,  &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ, &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    implicit none

    real(RP), intent(out) :: S33_C (KA,IA,JA) ! (cell center)
    real(RP), intent(out) :: S11_C (KA,IA,JA)
    real(RP), intent(out) :: S22_C (KA,IA,JA)
    real(RP), intent(out) :: S31_C (KA,IA,JA)
    real(RP), intent(out) :: S12_C (KA,IA,JA)
    real(RP), intent(out) :: S23_C (KA,IA,JA)
    real(RP), intent(out) :: S12_Z (KA,IA,JA) ! (z edge or x-y plane)
    real(RP), intent(out) :: S23_X (KA,IA,JA) ! (x edge or y-z plane)
    real(RP), intent(out) :: S31_Y (KA,IA,JA) ! (y edge or z-x plane)
    real(RP), intent(out) :: S2    (KA,IA,JA) ! |S|^2

    real(RP), intent(in)  :: DENS  (KA,IA,JA)
    real(RP), intent(in)  :: MOMZ  (KA,IA,JA)
    real(RP), intent(in)  :: MOMX  (KA,IA,JA)
    real(RP), intent(in)  :: MOMY  (KA,IA,JA)

    real(RP), intent(in)  :: GSQRT (KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)  :: J13G  (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)  :: J23G  (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)  :: J33G               !< (3,3) element of Jacobian matrix
    real(RP), intent(in)  :: MAPF  (IA,JA,2,4)  !< map factor
    logical,  intent(in)  :: BND_D
    logical,  intent(in)  :: BND_U

    ! velocity
    real(RP) :: VELZ_C (KA,IA,JA)
    real(RP) :: VELZ_XY(KA,IA,JA)
    real(RP) :: VELX_C (KA,IA,JA)
    real(RP) :: VELX_YZ(KA,IA,JA)
    real(RP) :: VELY_C (KA,IA,JA)
    real(RP) :: VELY_ZX(KA,IA,JA)

    integer :: IIS, IIE, JJS, JJE
    integer :: KKS, KKE
    integer :: k, i, j

#ifdef DEBUG
    S33_C (:,:,:) = UNDEF
    S11_C (:,:,:) = UNDEF
    S22_C (:,:,:) = UNDEF
    S31_C (:,:,:) = UNDEF
    S12_C (:,:,:) = UNDEF
    S23_C (:,:,:) = UNDEF
    S12_Z (:,:,:) = UNDEF
    S23_X (:,:,:) = UNDEF
    S31_Y (:,:,:) = UNDEF
    S2    (:,:,:) = UNDEF

    VELZ_C (:,:,:) = UNDEF
    VELZ_XY(:,:,:) = UNDEF
    VELX_C (:,:,:) = UNDEF
    VELX_YZ(:,:,:) = UNDEF
    VELY_C (:,:,:) = UNDEF
    VELY_ZX(:,:,:) = UNDEF

#endif

   ! momentum -> velocity
    !$omp parallel do
    do j = JS-1, JE+1
    do i = IS-1, IE+1
    do k = KS-2, KE+1
#ifdef DEBUG
       call CHECK( __LINE__, MOMZ(k,i,j) )
       call CHECK( __LINE__, DENS(k+1,i,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELZ_XY(k,i,j) = 2.0_RP * MOMZ(k,i,j) / ( DENS(k+1,i,j)+DENS(k,i,j) )
    enddo
    enddo
    enddo
    if( BND_U ) then
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-1, JE+1
    do i = IS-1, IE+1
       VELZ_XY(KE,i,j) = 0.0_RP
    enddo
    enddo
    endif
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-2, JE+2
    do i = IS-2, IE+2
    do k = KS-1, KE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMZ(k,i,j) )
       call CHECK( __LINE__, MOMZ(k-1,i,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELZ_C(k,i,j) = 0.5_RP * ( MOMZ(k,i,j) + MOMZ(k-1,i,j) ) / DENS(k,i,j)
    enddo
    enddo
    enddo
    if( BND_D ) then
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-2, JE+2
    do i = IS-2, IE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMZ(KS,i,j) )
       call CHECK( __LINE__, DENS(KS,i,j) )
#endif
       VELZ_C(KS,i,j) = 0.5_RP * MOMZ(KS,i,j) / DENS(KS,i,j) ! MOMZ(KS-1,i,j) = 0
    enddo
    enddo
    endif
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

    !$omp parallel do
    do j = JS-1, JE+1
    do i = IS-2, IE+1
    do k = KS-2, KE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMX(k,i,j) )
       call CHECK( __LINE__, DENS(k,i+1,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELX_YZ(k,i,j) = 2.0_RP * MOMX(k,i,j) / ( DENS(k,i+1,j)+DENS(k,i,j) )
    enddo
    enddo
    enddo
    if( BND_U ) then
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-1, JE+1
    do i = IS-2, IE+1
       VELX_YZ(KE+1,i,j) = 0.0_RP
    enddo
    enddo
    endif
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-2, JE+2
    do i = IS-1, IE+2
    do k = KS-2, KE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMX(k,i,j) )
       call CHECK( __LINE__, MOMX(k,i-1,j) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELX_C(k,i,j) = 0.5_RP * ( MOMX(k,i,j) + MOMX(k,i-1,j) ) / DENS(k,i,j)
    enddo
    enddo
    enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do default(none)                   &
    !$omp shared(JS,JE,IS,IE,KS,KE,MOMY,DENS,VELY_ZX) &
    !$omp private(i,j,k) OMP_SCHEDULE_ collapse(2)
    do j = JS-2, JE+1
    do i = IS-1, IE+1
    do k = KS-2, KE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMY(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j+1) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELY_ZX(k,i,j) = 2.0_RP * MOMY(k,i,j) / ( DENS(k,i,j+1)+DENS(k,i,j) )
    enddo
    enddo
    enddo
    if( BND_U ) then
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-2, JE+1
    do i = IS-1, IE+1
       VELY_ZX(KE+1,i,j) = 0.0_RP
    enddo
    enddo
    endif
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JS-1, JE+2
    do i = IS-2, IE+2
    do k = KS-2, KE+2
#ifdef DEBUG
       call CHECK( __LINE__, MOMY(k,i,j) )
       call CHECK( __LINE__, MOMY(k,i,j-1) )
       call CHECK( __LINE__, DENS(k,i,j) )
#endif
       VELY_C(k,i,j) = 0.5_RP * ( MOMY(k,i,j) + MOMY(k,i,j-1) ) / DENS(k,i,j)
    enddo
    enddo
    enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE
       ! w

       ! dw/dz
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_XY(k,i,j) )
       call CHECK( __LINE__, VELZ_XY(k-1,i,j) )
       call CHECK( __LINE__, RCDZ(k) )
#endif
          S33_C(k,i,j) = ( VELZ_XY(k,i,j) - VELZ_XY(k-1,i,j) ) * RCDZ(k)
       enddo
       enddo
       enddo
       if( BND_D ) then
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_XY(KS,i,j) )
       call CHECK( __LINE__, RCDZ(KS) )
#endif
          S33_C(KS,i,j) = VELZ_XY(KS,i,j) * RCDZ(KS) ! VELZ_XY(KS-1,i,j) == 0
       enddo
       enddo
       endif
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * dw/dx
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(k,i+1,j) )
       call CHECK( __LINE__, VELZ_C(k,i-1,j) )
       call CHECK( __LINE__, VELZ_XY(k,i,j) )
       call CHECK( __LINE__, VELZ_XY(k-1,i,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S31_C(k,i,j) = 0.5_RP * ( &
                 ( VELZ_C(k,i+1,j) - VELZ_C(k,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )

       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(KS,i+1,j) )
       call CHECK( __LINE__, VELZ_C(KS,i-1,j) )
       call CHECK( __LINE__, VELZ_XY(KS,i,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S31_C(KS,i,j) = 0.5_RP * ( &
                 ( VELZ_C(KS,i+1,j) - VELZ_C(KS,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(KE,i+1,j) )
       call CHECK( __LINE__, VELZ_C(KE,i-1,j) )
       call CHECK( __LINE__, VELZ_XY(KE,i,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S31_C(KE,i,j) = 0.5_RP * ( &
                 ( VELZ_C(KE,i+1,j) - VELZ_C(KE,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (y edge, u,y,w)
       !$omp parallel do
       do j = JJS  , JJE
       do i = IIS-1, IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_XY(k,i+1,j) )
       call CHECK( __LINE__, VELZ_XY(k,i,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
          S31_Y(k,i,j) = 0.5_RP * ( &
                 ( VELZ_XY(k,i+1,j) - VELZ_XY(k,i,j) ) * RFDX(i) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * dw/dy
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(k,i,j+1) )
       call CHECK( __LINE__, VELZ_C(k,i,j-1) )
       call CHECK( __LINE__, VELZ_XY(k,i,j) )
       call CHECK( __LINE__, VELZ_XY(k-1,i,j) )
       call CHECK( __LINE__, FDY(j) )
       call CHECK( __LINE__, FDY(j-1) )
#endif
          S23_C(k,i,j) = 0.5_RP * ( &
                 ( VELZ_C(k,i,j+1) - VELZ_C(k,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(KS,i,j+1) )
       call CHECK( __LINE__, VELZ_C(KS,i,j-1) )
       call CHECK( __LINE__, VELZ_XY(KS,i,j) )
       call CHECK( __LINE__, FDY(j) )
       call CHECK( __LINE__, FDY(j-1) )
#endif
          S23_C(KS,i,j) = 0.5_RP * ( &
                 ( VELZ_C(KS,i,j+1) - VELZ_C(KS,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_C(KE,i,j+1) )
       call CHECK( __LINE__, VELZ_C(KE,i,j-1) )
       call CHECK( __LINE__, VELZ_XY(KE,i,j) )
       call CHECK( __LINE__, FDY(j) )
       call CHECK( __LINE__, FDY(j-1) )
#endif
          S23_C(KE,i,j) = 0.5_RP * ( &
                 ( VELZ_C(KE,i,j+1) - VELZ_C(KE,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (x edge; x,v,w)
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELZ_XY(k,i,j+1) )
       call CHECK( __LINE__, VELZ_XY(k,i,j) )
       call CHECK( __LINE__, RFDY(j) )
#endif
          S23_X(k,i,j) = 0.5_RP * ( &
                 ( VELZ_XY(k,i,j+1) - VELZ_XY(k,i,j) ) * RFDY(j) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       ! u
       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! du/dx
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(k,i,j) )
       call CHECK( __LINE__, VELX_YZ(k,i-1,j) )
       call CHECK( __LINE__, RCDX(i) )
#endif
          S11_C(k,i,j) = ( &
                 ( VELX_YZ(k,i,j) - VELX_YZ(k,i-1,j) ) * RCDX(i) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(KS,i,j) )
       call CHECK( __LINE__, VELX_YZ(KS,i-1,j) )
       call CHECK( __LINE__, VELX_C(KS+1,i,j) )
       call CHECK( __LINE__, VELX_C(KS,i,j) )
       call CHECK( __LINE__, RCDX(i) )
#endif
          S11_C(KS,i,j) = ( &
                 ( VELX_YZ(KS,i,j) - VELX_YZ(KS,i-1,j) ) * RCDX(i) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(KE,i,j) )
       call CHECK( __LINE__, VELX_YZ(KE,i-1,j) )
       call CHECK( __LINE__, VELX_C(KE,i,j) )
       call CHECK( __LINE__, VELX_C(KE-1,i,j) )
       call CHECK( __LINE__, RCDX(i) )
#endif
          S11_C(KE,i,j) = ( &
                 ( VELX_YZ(KE,i,j) - VELX_YZ(KE,i-1,j) ) * RCDX(i) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * du/dz
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S31_C(k,i,j) )
       call CHECK( __LINE__, VELX_C(k+1,i,j) )
       call CHECK( __LINE__, VELX_C(k-1,i,j) )
       call CHECK( __LINE__, FDZ(k) )
       call CHECK( __LINE__, FDZ(k-1) )
#endif
          S31_C(k,i,j) = ( S31_C(k,i,j) & ! dw/dx
               + 0.5_RP * ( VELX_C(k+1,i,j) - VELX_C(k-1,i,j) ) / ( FDZ(k) + FDZ(k-1) ) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, S31_C(KS,i,j) )
       call CHECK( __LINE__, VELX_C(KS+1,i,j) )
       call CHECK( __LINE__, VELX_C(KS,i,j) )
       call CHECK( __LINE__, RFDZ(KS) )
#endif
          S31_C(KS,i,j) = ( S31_C(KS,i,j) &
               + 0.5_RP * ( VELX_C(KS+1,i,j) - VELX_C(KS,i,j) ) * RFDZ(KS) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, S31_C(KE,i,j) )
       call CHECK( __LINE__, VELX_C(KE,i,j) )
       call CHECK( __LINE__, VELX_C(KE-1,i,j) )
       call CHECK( __LINE__, RFDZ(KE-1) )
#endif
          S31_C(KE,i,j) = ( S31_C(KE,i,j) &
               + 0.5_RP * ( VELX_C(KE,i,j) - VELX_C(KE-1,i,j) ) * RFDZ(KE-1) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (y edge; u,y,w)
       !$omp parallel do
       do j = JJS  , JJE
       do i = IIS-1, IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S31_Y(k,i,j) )
       call CHECK( __LINE__, VELX_YZ(k+1,i,j) )
       call CHECK( __LINE__, VELX_YZ(k,i,j) )
       call CHECK( __LINE__, RFDZ(k) )
#endif
          S31_Y(k,i,j) = ( S31_Y(k,i,j) & ! dw/dx
               + 0.5_RP * ( VELX_YZ(k+1,i,j) - VELX_YZ(k,i,j) ) * RFDZ(k) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * du/dy
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELX_C(k,i,j+1) )
       call CHECK( __LINE__, VELX_C(k,i,j-1) )
#endif
          S12_C(k,i,j) = 0.5_RP * ( &
                 ( VELX_C(k,i,j+1) - VELX_C(k,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_C(KS,i,j+1) )
       call CHECK( __LINE__, VELX_C(KS,i,j-1) )
       call CHECK( __LINE__, VELX_C(KS+1,i,j) )
       call CHECK( __LINE__, VELX_C(KS,i,j) )
       call CHECK( __LINE__, FDY(j) )
       call CHECK( __LINE__, FDY(j-1) )
#endif
          S12_C(KS,i,j) = 0.5_RP * ( &
                 ( VELX_C(KS,i,j+1) - VELX_C(KS,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_C(KE,i,j+1) )
       call CHECK( __LINE__, VELX_C(KE,i,j-1) )
       call CHECK( __LINE__, VELX_C(KE,i,j) )
       call CHECK( __LINE__, VELX_C(KE-1,i,j) )
       call CHECK( __LINE__, FDY(j) )
       call CHECK( __LINE__, FDY(j-1) )
#endif
          S12_C(KE,i,j) = 0.5_RP * ( &
                 ( VELX_C(KE,i,j+1) - VELX_C(KE,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS
       if( BND_D ) KKS = KS+1
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (z edge; u,v,z)
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS-1, IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(k,i,j+1) )
       call CHECK( __LINE__, VELX_YZ(k,i,j) )
       call CHECK( __LINE__, RFDY(j) )
#endif
          S12_Z(k,i,j) = 0.5_RP * ( &
                 ( VELX_YZ(k,i,j+1) - VELX_YZ(k,i,j) ) * RFDY(j) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS-1, IIE
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(KS,i,j+1) )
       call CHECK( __LINE__, VELX_YZ(KS,i,j) )
       call CHECK( __LINE__, VELX_YZ(KS+1,i,j) )
       call CHECK( __LINE__, VELX_YZ(KS+1,i,j+1) )
#endif
          S12_Z(KS,i,j) = 0.25_RP * ( &
                 ( VELX_YZ(KS,i,j+1) - VELX_YZ(KS,i,j) ) * RFDY(j) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELX_YZ(KE,i,j+1) )
       call CHECK( __LINE__, VELX_YZ(KE,i,j) )
       call CHECK( __LINE__, VELX_YZ(KE-1,i,j) )
       call CHECK( __LINE__, VELX_YZ(KE-1,i,j+1) )
#endif
          S12_Z(KE,i,j) = 0.25_RP * ( &
                 ( VELX_YZ(KE,i,j+1) - VELX_YZ(KE,i,j) ) * RFDY(j) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       ! v
       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! dv/dy
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, VELY_ZX(k,i,j) )
       call CHECK( __LINE__, VELY_ZX(k,i,j-1) )
       call CHECK( __LINE__, RCDY(j) )
#endif
          S22_C(k,i,j) = ( &
                 ( VELY_ZX(k,i,j) - VELY_ZX(k,i,j-1) ) * RCDY(j) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, VELY_ZX(KS,i,j) )
       call CHECK( __LINE__, VELY_ZX(KS,i,j-1) )
       call CHECK( __LINE__, VELY_C(KS+1,i,j) )
       call CHECK( __LINE__, VELY_C(KS,i,j) )
       call CHECK( __LINE__, RCDY(j) )
#endif
          S22_C(KS,i,j) = ( &
                 ( VELY_ZX(KS,i,j) - VELY_ZX(KS,i,j-1) ) * RCDY(j) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, RCDY(j) )
       call CHECK( __LINE__, VELY_ZX(KE,i,j) )
       call CHECK( __LINE__, VELY_ZX(KE,i,j-1) )
       call CHECK( __LINE__, VELY_C(KE,i,j) )
       call CHECK( __LINE__, VELY_C(KE-1,i,j) )
#endif
          S22_C(KE,i,j) = ( &
                 ( VELY_ZX(KE,i,j) - VELY_ZX(KE,i,j-1) ) * RCDY(j) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * dv/dx
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S12_C(k,i,j) )
       call CHECK( __LINE__, VELY_C(k,i+1,j) )
       call CHECK( __LINE__, VELY_C(k,i-1,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S12_C(k,i,j) = ( S12_C(k,i,j) & ! du/dy
               + 0.5_RP * &
                     ( VELY_C(k,i+1,j) - VELY_C(k,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, S12_C(KS,i,j) )
       call CHECK( __LINE__, VELY_C(KS,i+1,j) )
       call CHECK( __LINE__, VELY_C(KS,i-1,j) )
       call CHECK( __LINE__, VELY_C(KS+1,i,j) )
       call CHECK( __LINE__, VELY_C(KS,i,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S12_C(KS,i,j) = ( S12_C(KS,i,j) & ! du/dy
               + 0.5_RP &
                     * ( VELY_C(KS,i+1,j) - VELY_C(KS,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, S12_C(KE,i,j) )
       call CHECK( __LINE__, VELY_C(KE,i+1,j) )
       call CHECK( __LINE__, VELY_C(KE,i-1,j) )
       call CHECK( __LINE__, VELY_C(KE,i,j) )
       call CHECK( __LINE__, VELY_C(KE-1,i,j) )
       call CHECK( __LINE__, FDX(i) )
       call CHECK( __LINE__, FDX(i-1) )
#endif
          S12_C(KE,i,j) = ( S12_C(KE,i,j) & ! du/dy
               + 0.5_RP &
                     * ( VELY_C(KE,i+1,j) - VELY_C(KE,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS
       if( BND_D ) KKS = KS+1
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (z edge; u,v,z)
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS-1, IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S12_Z(k,i,j) )
       call CHECK( __LINE__, VELY_ZX(k,i+1,j) )
       call CHECK( __LINE__, VELY_ZX(k,i,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
          S12_Z(k,i,j) = ( S12_Z(k,i,j) &
               + 0.5_RP &
                     * ( VELY_ZX(k,i+1,j) - VELY_ZX(k,i,j) ) * RFDX(i) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS-1, IIE
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, S12_Z(KS,i,j) )
       call CHECK( __LINE__, VELY_ZX(KS,i+1,j) )
       call CHECK( __LINE__, VELY_ZX(KS,i,j) )
       call CHECK( __LINE__, VELY_ZX(KS+1,i,j) )
       call CHECK( __LINE__, VELY_ZX(KS+1,i+1,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
          S12_Z(KS,i,j) = ( S12_Z(KS,i,j) &
               + 0.5_RP * &
                     ( VELY_ZX(KS,i+1,j) - VELY_ZX(KS,i,j) ) * RFDX(i) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, S12_Z(KE,i,j) )
       call CHECK( __LINE__, VELY_ZX(KE,i+1,j) )
       call CHECK( __LINE__, VELY_ZX(KE,i,j) )
       call CHECK( __LINE__, VELY_ZX(KE-1,i,j) )
       call CHECK( __LINE__, VELY_ZX(KE-1,i+1,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
          S12_Z(KE,i,j) = ( S12_Z(KE,i,j) &
               + 0.5_RP * &
                     ( VELY_ZX(KE,i+1,j) - VELY_ZX(KE,i,j) ) * RFDX(i) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! 1/2 * dv/dz
       ! (cell center; x,y,z)
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S23_C(k,i,j) )
       call CHECK( __LINE__, VELY_C(k+1,i,j) )
       call CHECK( __LINE__, VELY_C(k-1,i,j) )
       call CHECK( __LINE__, FDZ(k) )
       call CHECK( __LINE__, FDZ(k-1) )
#endif
          S23_C(k,i,j) = ( S23_C(k,i,j) & ! dw/dy
               + 0.5_RP * ( VELY_C(k+1,i,j) - VELY_C(k-1,i,j) ) / ( FDZ(k) + FDZ(k-1) ) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, S23_C(KS,i,j) )
       call CHECK( __LINE__, VELY_C(KS+1,i,j) )
       call CHECK( __LINE__, VELY_C(KS,i,j) )
       call CHECK( __LINE__, RFDZ(KS) )
#endif
          S23_C(KS,i,j) = ( S23_C(KS,i,j) &
               + 0.5_RP * ( VELY_C(KS+1,i,j) - VELY_C(KS,i,j) ) * RFDZ(KS) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, S23_C(KE,i,j) )
       call CHECK( __LINE__, VELY_C(KE,i,j) )
       call CHECK( __LINE__, VELY_C(KE-1,i,j) )
       call CHECK( __LINE__, RFDZ(KE-1) )
#endif
          S23_C(KE,i,j) = ( S23_C(KE,i,j) &
               + 0.5_RP * ( VELY_C(KE,i,j) - VELY_C(KE-1,i,j) ) * RFDZ(KE-1) &
               )
       endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (x edge; x,v,w)
       !$omp parallel do
       do j = JJS-1, JJE
       do i = IIS  , IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S23_X(k,i,j) )
       call CHECK( __LINE__, VELY_ZX(k+1,i,j) )
       call CHECK( __LINE__, VELY_ZX(k,i,j) )
       call CHECK( __LINE__, RFDZ(k) )
#endif
          S23_X(k,i,j) = ( S23_X(k,i,j) &
               + 0.5_RP * ( VELY_ZX(k+1,i,j) - VELY_ZX(k,i,j) ) * RFDZ(k) &
               )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif


       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE+1
       if( BND_U ) KKE = KE

       ! |S|^2 = 2*Sij*Sij
       ! (cell center)
       !$omp parallel do default(none)                                            &
       !$omp shared(JJS,JJE,IIS,IIE,KKS,KKE,S11_C,S22_C,S33_C,S31_C,S12_C,S23_C,S2) &
       !$omp private(i,j,k) OMP_SCHEDULE_ collapse(2)
       do j = JJS-1, JJE+1
       do i = IIS-1, IIE+1
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, S11_C(k,i,j) )
       call CHECK( __LINE__, S22_C(k,i,j) )
       call CHECK( __LINE__, S33_C(k,i,j) )
       call CHECK( __LINE__, S31_C(k,i,j) )
       call CHECK( __LINE__, S12_C(k,i,j) )
       call CHECK( __LINE__, S23_C(k,i,j) )
#endif
          S2(k,i,j) = 2.0_RP * ( S11_C(k,i,j)**2 + S22_C(k,i,j)**2 + S33_C(k,i,j)**2 ) &
                    + 4.0_RP * ( S31_C(k,i,j)**2 + S12_C(k,i,j)**2 + S23_C(k,i,j)**2 )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

    enddo
    enddo

    return
  end subroutine ATMOS_PHY_TB_calc_strain_tensor

  !-----------------------------------------------------------------------------
  subroutine ATMOS_PHY_TB_calc_flux_phi( &
       qflx_phi, &
       DENS, PHI, Kh, FACT, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       horizontal, &
       implicit, &
       a, b, c, dt, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ, &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    implicit none

    real(RP), intent(inout) :: qflx_phi(KA,IA,JA,3)
    real(RP), intent(in)    :: DENS    (KA,IA,JA)
    real(RP), intent(in)    :: PHI     (KA,IA,JA)
    real(RP), intent(in)    :: Kh      (KA,IA,JA)
    real(RP), intent(in)    :: FACT
    real(RP), intent(in)    :: GSQRT   (KA,IA,JA,7)
    real(RP), intent(in)    :: J13G    (KA,IA,JA,7)
    real(RP), intent(in)    :: J23G    (KA,IA,JA,7)
    real(RP), intent(in)    :: J33G
    real(RP), intent(in)    :: MAPF    (IA,JA,2,4)
    logical,  intent(in)    :: horizontal
    logical,  intent(in)    :: implicit
    real(RP), intent(in)    :: a       (KA,IA,JA)
    real(RP), intent(in)    :: b       (KA,IA,JA)
    real(RP), intent(in)    :: c       (KA,IA,JA)
    real(DP), intent(in)    :: dt
    integer,  intent(in)    :: IIS
    integer,  intent(in)    :: IIE
    integer,  intent(in)    :: JJS
    integer,  intent(in)    :: JJE
    logical,  intent(in)    :: BND_D
    logical,  intent(in)    :: BND_U

    real(RP) :: TEND(KA,IA,JA)
    real(RP) :: d(KA)
    integer :: KKS, KKE
    integer :: k, i, j

    ! (x-y plane; x,y,w)
    if ( horizontal ) then
!XFILL
       qflx_phi(:,:,:,ZDIR) = 0.0_RP
    else

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JJS,JJE,IIS,IIE,KKS,KKE,DENS,Kh,FACT,PHI,qflx_phi,GSQRT,I_XYW,RFDZ,J33G,BND_D,BND_U)
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KKS, KKE
#ifdef DEBUG
          call CHECK( __LINE__, DENS(k,i,j) )
          call CHECK( __LINE__, DENS(k+1,i,j) )
          call CHECK( __LINE__, Kh(k,i,j) )
          call CHECK( __LINE__, Kh(k+1,i,j) )
          call CHECK( __LINE__, PHI(k+1,i,j) )
          call CHECK( __LINE__, PHI(k,i,j) )
          call CHECK( __LINE__, RFDZ(k) )
#endif
          qflx_phi(k,i,j,ZDIR) = - 0.25_RP & ! 1/2/2
               * ( DENS(k,i,j)+DENS(k+1,i,j) ) &
               * ( Kh(k,i,j) + Kh(k+1,i,j) ) * FACT &
               * ( PHI(k+1,i,j)-PHI(k,i,j) ) * RFDZ(k)
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       !$omp parallel do
       do j = JJS, JJE
       do i = IIS, IIE
          if( BND_D ) then
             qflx_phi(KS-1,i,j,ZDIR) = 0.0_RP
          endif
          if( BND_U ) then
             qflx_phi(KE  ,i,j,ZDIR) = 0.0_RP
          endif
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    end if

    KKS = KS
    if( BND_D ) KKS = KS+1
    KKE = KE
    if( BND_U ) KKE = KE-1

    ! (y-z plane; u,y,z)
    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JJS,JJE,IIS,IIE,KKS,KKE,DENS,Kh,FACT,PHI,qflx_phi,GSQRT,I_XYZ,RFDX,J13G,I_UYZ) &
    !$omp shared(RCDZ)
    do j = JJS,   JJE
    do i = IIS-1, IIE
    do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i+1,j) )
       call CHECK( __LINE__, Kh(k,i,j) )
       call CHECK( __LINE__, Kh(k,i+1,j) )
       call CHECK( __LINE__, PHI(k,i+1,j) )
       call CHECK( __LINE__, PHI(k,i,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
       qflx_phi(k,i,j,XDIR) = - 0.25_RP & ! 1/2/2
               * ( DENS(k,i,j) + DENS(k,i+1,j) ) &
               * ( Kh  (k,i,j) + Kh  (k,i+1,j) ) * FACT &
               * ( &
                   ( PHI(k,i+1,j) &
                   - PHI(k,i  ,j) ) * RFDX(i) &
               )
    enddo
    enddo
    enddo
#ifdef DEBUG
    i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JJS,   JJE
    do i = IIS-1, IIE
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, DENS(KS,i,j) )
       call CHECK( __LINE__, DENS(KS,i+1,j) )
       call CHECK( __LINE__, Kh(KS,i,j) )
       call CHECK( __LINE__, Kh(KS,i+1,j) )
       call CHECK( __LINE__, PHI(KS,i+1,j) )
       call CHECK( __LINE__, PHI(KS,i,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
       qflx_phi(KS,i,j,XDIR) = - 0.25_RP & ! 1/2/2
               * ( DENS(KS,i,j) + DENS(KS,i+1,j) ) &
               * ( Kh  (KS,i,j) + Kh  (KS,i+1,j) ) * FACT &
               * ( &
                   ( PHI(KS,i+1,j) &
                   - PHI(KS,i  ,j) ) * RFDX(i) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, DENS(KE,i,j) )
       call CHECK( __LINE__, DENS(KE,i+1,j) )
       call CHECK( __LINE__, Kh(KE,i,j) )
       call CHECK( __LINE__, Kh(KE,i+1,j) )
       call CHECK( __LINE__, PHI(KE,i+1,j) )
       call CHECK( __LINE__, PHI(KE,i,j) )
       call CHECK( __LINE__, RFDX(i) )
#endif
       qflx_phi(KE,i,j,XDIR) = - 0.25_RP & ! 1/2/2
               * ( DENS(KE,i,j) + DENS(KE,i+1,j) ) &
               * ( Kh  (KE,i,j) + Kh  (KE,i+1,j) ) * FACT &
               * ( &
                   ( PHI(KE,i+1,j) &
                   - PHI(KE,i  ,j) ) * RFDX(i) &
               )
       endif
    enddo
    enddo
#ifdef DEBUG
    i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    ! (z-x plane; x,v,z)
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(JJS,JJE,IIS,IIE,KKS,KKE,Kh,FACT,PHI,RFDY,DENS,qflx_phi,GSQRT,I_XYZ,J23G,I_XVZ,RCDZ) &
    !$omp shared(MAPF,I_XV)
    do j = JJS-1, JJE
    do i = IIS,   IIE
    do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j+1) )
       call CHECK( __LINE__, Kh(k,i,j) )
       call CHECK( __LINE__, Kh(k,i,j+1) )
       call CHECK( __LINE__, PHI(k,i,j+1) )
       call CHECK( __LINE__, PHI(k,i,j) )
       call CHECK( __LINE__, RFDY(j) )
#endif
       qflx_phi(k,i,j,YDIR) = - 0.25_RP &
               * ( DENS(k,i,j) + DENS(k,i,j+1) ) &
               * ( Kh  (k,i,j) + Kh  (k,i,j+1) ) * FACT &
               * ( &
                     ( PHI(k,i,j+1) &
                     - PHI(k,i,j  ) ) * RFDY(j) &
               )
    enddo
    enddo
    enddo
#ifdef DEBUG
    i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
    !$omp parallel do
    do j = JJS-1, JJE
    do i = IIS,   IIE
       if( BND_D ) then
#ifdef DEBUG
       call CHECK( __LINE__, DENS(KS,i,j) )
       call CHECK( __LINE__, DENS(KS,i,j+1) )
       call CHECK( __LINE__, Kh(KS,i,j) )
       call CHECK( __LINE__, Kh(KS,i,j+1) )
       call CHECK( __LINE__, PHI(KS,i,j+1) )
       call CHECK( __LINE__, PHI(KS,i,j) )
       call CHECK( __LINE__, RFDY(j) )
#endif
       qflx_phi(KS,i,j,YDIR) = - 0.25_RP &
               * ( DENS(KS,i,j) + DENS(KS,i,j+1) ) &
               * ( Kh  (KS,i,j) + Kh  (KS,i,j+1) ) * FACT &
               * ( &
                     ( PHI(KS,i,j+1) &
                     - PHI(KS,i,j  ) ) * RFDY(j) &
               )
       endif
       if( BND_U ) then
#ifdef DEBUG
       call CHECK( __LINE__, DENS(KE,i,j) )
       call CHECK( __LINE__, DENS(KE,i,j+1) )
       call CHECK( __LINE__, Kh(KE,i,j) )
       call CHECK( __LINE__, Kh(KE,i,j+1) )
       call CHECK( __LINE__, PHI(KE,i,j+1) )
       call CHECK( __LINE__, PHI(KE,i,j) )
       call CHECK( __LINE__, RFDY(j) )
#endif
       qflx_phi(KE,i,j,YDIR) = - 0.25_RP &
               * ( DENS(KE,i,j) + DENS(KE,i,j+1) ) &
               * ( Kh  (KE,i,j) + Kh  (KE,i,j+1) ) * FACT &
               * ( &
                     ( PHI(KE,i,j+1) &
                     - PHI(KE,i,j  ) ) * RFDY(j) &
               )
       endif
    enddo
    enddo
#ifdef DEBUG
    i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

    if ( (.not. horizontal) .and. implicit ) then
       call ATMOS_PHY_TB_calc_tend_phi( TEND, & ! (out)
                                        qflx_phi, & ! (in)
                                        GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                                        IIS, IIE, JJS, JJE, & ! (in)
                                        BND_D, BND_U ) ! (in)

       !$omp parallel do &
       !$omp private(d)
       do j = JJS, JJE
       do i = IIS, IIE

          do k = KS, KE
             d(k) = TEND(k,i,j)
          end do

          call ATMOS_PHY_TB_diffusion_solver( &
                  TEND(:,i,j),                & ! (out)
                  a(:,i,j), b(:,i,j), c(:,i,j), d, & ! (in)
                  KE                               ) ! (in)

          do k = KS, KE-1
             qflx_phi(k,i,j,ZDIR) = qflx_phi(k,i,j,ZDIR) &
                     - 0.25_RP & ! 1/2/2
                     * ( DENS(k,i,j)+DENS(k+1,i,j) ) &
                     * ( Kh(k,i,j) + Kh(k+1,i,j) ) * FACT &
                     * dt * ( TEND(k+1,i,j)-TEND(k,i,j) ) * RFDZ(k)
          end do

       end do
       end do

    end if

    return
  end subroutine ATMOS_PHY_TB_calc_flux_phi

  !-----------------------------------------------------------------------------
!OCL SERIAL
  subroutine ATMOS_PHY_TB_diffusion_solver( &
       phi, &
       a, b, c, d, &
       KE_TB )
    implicit none
    real(RP), intent(out) :: phi(KA)
    real(RP), intent(in)  :: a(KA)
    real(RP), intent(in)  :: b(KA)
    real(RP), intent(in)  :: c(KA)
    real(RP), intent(in)  :: d(KA)
    integer,  intent(in)  :: KE_TB
    real(RP) :: e(KA)
    real(RP) :: f(KA)
    real(RP) :: denom
    integer :: k

    e(KS) = - a(KS) / b(KS)
    f(KS) =   d(KS) / b(KS)
    do k = KS+1, KE_TB-1
       denom = b(k) + c(k)*e(k-1)
       e(k) = - a(k) / denom
       f(k) = ( d(k) - c(k)*f(k-1) ) / denom
    end do

    ! flux at the top boundary is zero
    phi(KE_TB) = ( d(KE_TB) - c(KE_TB)*f(KE_TB-1) ) / ( b(KE_TB) + c(KE_TB)*e(KE_TB-1) ) ! = f(KE_PBL)

    do k = KE_TB-1, KS, -1
       phi(k) = e(k) * phi(k+1) + f(k)
    end do
    do k = 1, KS-1
       phi(k) = 0.0_RP
    end do
    do k = KE_TB+1, KA
       phi(k) = 0.0_RP
    end do

    return
  end subroutine ATMOS_PHY_TB_diffusion_solver

  !-----------------------------------------------------------------------------
  subroutine ATMOS_PHY_TB_calc_tend_MOMZ( &
       MOMZ_t_TB, &
       QFLX_MOMZ, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ
    implicit none

    real(RP), intent(out) :: MOMZ_t_TB(KA,IA,JA)

    real(RP), intent(in)  :: QFLX_MOMZ(KA,IA,JA,3)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)  :: J13G(KA,IA,JA,7)
    real(RP), intent(in)  :: J23G(KA,IA,JA,7)
    real(RP), intent(in)  :: J33G
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)
    integer , intent(in)  :: IIS
    integer , intent(in)  :: IIE
    integer , intent(in)  :: JJS
    integer , intent(in)  :: JJE
    logical , intent(in)  :: BND_D
    logical , intent(in)  :: BND_U
    real(RP) :: fluxZ(KA)
    integer  :: k, i, j
    integer  :: KKS, KKE

    KKS = KS
    if( BND_D ) KKS = KS
    KKE = KE
    if( BND_U ) KKE = KE-1

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k, &
    !$omp         fluxZ) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,KKS,KKE,I_XYZ,I_XYW,I_UYW,I_XVW,I_XY,I_XV,I_UY, &
    !$omp        MOMZ_t_TB,QFLX_MOMZ,GSQRT,J13G,J23G,J33G,MAPF,RFDZ,RCDX,RCDY,BND_D,BND_U)
    do j = JJS, JJE
    do i = IIS, IIE
       do k = KS, KE+1
          fluxZ(k) = QFLX_MOMZ(k,i,j,ZDIR)
       end do
       if( BND_D ) then
          fluxZ(KS) = 0.0_RP
       endif
       if( BND_U ) then
          fluxZ(KE) = 0.0_RP
       endif
       do k = KKS, KKE
          MOMZ_t_TB(k,i,j) = &
            - ( ( ( QFLX_MOMZ(k,i  ,j,XDIR) &
                  - QFLX_MOMZ(k,i-1,j,XDIR) ) * RCDX(i) &
                + ( QFLX_MOMZ(k,i,j  ,YDIR) &
                  - QFLX_MOMZ(k,i,j-1,YDIR) ) * RCDY(j) &
                ) &
              + ( fluxZ(k+1) - fluxZ(k) ) * RFDZ(k) &
              )
       enddo
       if( BND_U ) then
          MOMZ_t_TB(KE,i,j) = 0.0_RP
       endif
    enddo
    enddo

    return
  end subroutine ATMOS_PHY_TB_calc_tend_MOMZ

  subroutine ATMOS_PHY_TB_calc_tend_MOMX( &
       MOMX_t_TB, &
       QFLX_MOMX, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDX => ATMOS_GRID_CARTESC_RFDX
    implicit none
    real(RP), intent(out) :: MOMX_t_TB(KA,IA,JA)

    real(RP), intent(in)  :: QFLX_MOMX(KA,IA,JA,3)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)
    real(RP), intent(in)  :: J13G(KA,IA,JA,7)
    real(RP), intent(in)  :: J23G(KA,IA,JA,7)
    real(RP), intent(in)  :: J33G
    integer , intent(in)  :: IIS
    integer , intent(in)  :: IIE
    integer , intent(in)  :: JJS
    integer , intent(in)  :: JJE
    logical , intent(in)  :: BND_D
    logical , intent(in)  :: BND_U
    real(RP) :: fluxZ(KA)
    integer  :: k, i, j

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k, &
    !$omp        fluxZ) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,I_XYZ,I_UYZ,I_UVZ,I_UYW,I_UY,I_XY,I_UV, &
    !$omp        MOMX_t_TB,QFLX_MOMX,GSQRT,J13G,J23G,J33G,MAPF,RCDZ,RFDX,RCDY,BND_D,BND_U)
    do j = JJS, JJE
    do i = IIS, IIE
       do k = KS-1, KE
          fluxZ(k) = QFLX_MOMX(k,i,j,ZDIR)
       end do
       if( BND_D ) then
          fluxZ(KS-1) = 0.0_RP
       endif
       if( BND_U ) then
          fluxZ(KE  ) = 0.0_RP
       endif
       do k = KS, KE
          MOMX_t_TB(k,i,j) = &
               - ( ( ( QFLX_MOMX(k,i+1,j,XDIR) &
                     - QFLX_MOMX(k,i  ,j,XDIR) ) * RFDX(i) &
                   + ( QFLX_MOMX(k,i,j  ,YDIR) &
                     - QFLX_MOMX(k,i,j-1,YDIR) ) * RCDY(j) &
                   ) &
                 + ( fluxZ(k) - fluxZ(k-1) ) * RCDZ(k) &
                 )
       enddo
    enddo
    enddo

    return
  end subroutine ATMOS_PHY_TB_calc_tend_MOMX

  subroutine ATMOS_PHY_TB_calc_tend_MOMY( &
       MOMY_t_TB, &
       QFLX_MOMY, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    implicit none

    real(RP), intent(out) :: MOMY_t_TB(KA,IA,JA)

    real(RP), intent(in)  :: QFLX_MOMY(KA,IA,JA,3)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)
    real(RP), intent(in)  :: J13G(KA,IA,JA,7)
    real(RP), intent(in)  :: J23G(KA,IA,JA,7)
    real(RP), intent(in)  :: J33G
    integer , intent(in)  :: IIS
    integer , intent(in)  :: IIE
    integer , intent(in)  :: JJS
    integer , intent(in)  :: JJE
    logical , intent(in)  :: BND_D
    logical , intent(in)  :: BND_U
    real(RP) :: fluxZ(KA)
    integer  :: k, i, j

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k, &
    !$omp         fluxZ) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,I_XVZ,I_UVZ,I_XYZ,I_XVW,I_XV,I_UV,I_XY, &
    !$omp        MOMY_t_TB,QFLX_MOMY,GSQRT,J13G,J23G,J33G,MAPF,RCDZ,RCDX,RFDY,BND_D,BND_U)
    do j = JJS, JJE
    do i = IIS, IIE
       do k = KS-1, KE
          fluxZ(k) = QFLX_MOMY(k,i,j,ZDIR)
       end do
       if( BND_D ) then
          fluxZ(KS-1) = 0.0_RP
       endif
       if( BND_U ) then
          fluxZ(KE  ) = 0.0_RP
       endif
       do k = KS, KE
          MOMY_t_TB(k,i,j) = &
               - ( ( ( QFLX_MOMY(k,i  ,j,XDIR) &
                     - QFLX_MOMY(k,i-1,j,XDIR) ) * RCDX(i) &
                   + ( QFLX_MOMY(k,i,j+1,YDIR) &
                     - QFLX_MOMY(k,i,j  ,YDIR) ) * RFDY(j) &
                   ) &
                 + ( fluxZ(k) - fluxZ(k-1) ) * RCDZ(k) &
                 )
       enddo
    enddo
    enddo

    return
  end subroutine ATMOS_PHY_TB_calc_tend_MOMY

  subroutine ATMOS_PHY_TB_calc_tend_phi( &
       phi_t_TB, &
       QFLX_phi, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U )
    use scale_atmos_grid_cartesC, only: &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       FDZ  => ATMOS_GRID_CARTESC_FDZ
    implicit none

    real(RP), intent(out) :: phi_t_TB(KA,IA,JA)

    real(RP), intent(in)  :: QFLX_phi(KA,IA,JA,3)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)  :: J13G(KA,IA,JA,7)
    real(RP), intent(in)  :: J23G(KA,IA,JA,7)
    real(RP), intent(in)  :: J33G
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)
    integer , intent(in)  :: IIS
    integer , intent(in)  :: IIE
    integer , intent(in)  :: JJS
    integer , intent(in)  :: JJE
    logical , intent(in)  :: BND_D
    logical , intent(in)  :: BND_U
    real(RP) :: fluxZ(0:KA)
    integer  :: k, i, j

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k, &
    !$omp         fluxZ) &
    !$omp shared(JJS,JJE,IIS,IIE,KS,KE,I_XYZ,I_UYZ,I_XVZ,I_XYW,I_XY,I_UY,I_XV, &
    !$omp        phi_t_TB,QFLX_phi,GSQRT,MAPF, &
    !$omp        J13G,J23G,J33G,RCDZ,RCDX,RCDY,BND_D,BND_U)
    do j = JJS, JJE
    do i = IIS, IIE
       do k = KS-1, KE
          fluxZ(k) = QFLX_phi(k,i,j,ZDIR)
       end do
       if( BND_D ) then
          fluxZ(KS-1) = 0.0_RP
       endif
       if( BND_U ) then
          fluxZ(KE  ) = 0.0_RP
       endif
       do k = KS, KE
          phi_t_TB(k,i,j) = &
               - ( ( ( QFLX_phi(k,i  ,j,XDIR) &
                     - QFLX_phi(k,i-1,j,XDIR) ) * RCDX(i) &
                   + ( QFLX_phi(k,i,j  ,YDIR) &
                     - QFLX_phi(k,i,j-1,YDIR) ) * RCDY(j) &
                   ) &
                 + ( fluxZ(k) - fluxZ(k-1) ) * RCDZ(k) &
                 )
       enddo
    enddo
    enddo

    return
  end subroutine ATMOS_PHY_TB_calc_tend_phi

end module scale_atmos_phy_tb_common
