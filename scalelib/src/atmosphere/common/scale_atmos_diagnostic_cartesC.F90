!-------------------------------------------------------------------------------
!> module atmosphere / diagnostic / CartesianC
!!
!! @par Description
!!          Calculate diagnostic variables for Cartesian-C grid
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_diagnostic_cartesC
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DIAGNOSTIC_CARTESC_get_vel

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
  !> ATMOS_DIAGNOSTIC_CARTESC_get_vel
  !! W, U, V
  !<
  subroutine ATMOS_DIAGNOSTIC_CARTESC_get_vel( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       DENS, &
       MOMZ, &
       MOMX, &
       MOMY, &
       W,    &
       U,    &
       V     )
    use scale_prc_cartesC, only: &
       PRC_TwoD, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_atmos_grid_cartesC_metric, only: &
       GSQRT => ATMOS_GRID_CARTESC_METRIC_GSQRT, &
       J13G  => ATMOS_GRID_CARTESC_METRIC_J13G,  &
       J23G  => ATMOS_GRID_CARTESC_METRIC_J23G
    use scale_atmos_grid_cartesC_index, only: &
       I_XYZ, &
       I_XYW
    integer,  intent(in)  :: KA, KS, KE
    integer,  intent(in)  :: IA, IS, IE
    integer,  intent(in)  :: JA, JS, JE

    real(RP), intent(in)  :: DENS(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA)
    real(RP), intent(in)  :: MOMX(KA,IA,JA)
    real(RP), intent(in)  :: MOMY(KA,IA,JA)

    real(RP), intent(out) :: W   (KA,IA,JA)
    real(RP), intent(out) :: U   (KA,IA,JA)
    real(RP), intent(out) :: V   (KA,IA,JA)

    real(RP) :: momws

    integer :: k, i, j
    !---------------------------------------------------------------------------
!$acc data copy(W, U, V) copyin(DENS, MOMZ, MOMX, MOMY) async

    ! Note: W(KS,:,:) is filled because the values at i=1 or j=1 are not calculated below.
!OCL XFILL
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       W(k,i,j) = 0.5_RP * ( MOMZ(k-1,i,j)+MOMZ(k,i,j) ) / DENS(k,i,j)
    enddo
    enddo
    enddo
    if( .NOT. PRC_HAS_D ) then
    if ( PRC_TwoD ) then
!OCL XFILL
       !$omp parallel do OMP_SCHEDULE_ &
       !$omp private(j,momws)
       !$acc parallel loop async collapse(1) default(present) private(momws)
       do j = max(2,JS), JE
          ! at KS+1/2
          momws = MOMZ(KS,IS,j) &
                + J23G(KS,IS,j,I_XYW) * ( MOMY(KS,IS,j) + MOMY(KS,IS,j-1) + MOMY(KS+1,IS,j) + MOMY(KS+1,IS,j-1) ) &
                * 0.25_RP / GSQRT(KS,IS,j,I_XYW)
          ! at KS
          ! momws at the surface is assumed to be zero
          W(KS,IS,j) = ( momws * 0.5_RP                                            &
                       - J23G(KS,IS,j,I_XYZ) * ( MOMY(KS,IS,j) + MOMY(KS,IS,j-1) ) &
                         * 0.5_RP / GSQRT(KS,IS,j,I_XYZ)                           &
                      ) / DENS(KS,IS,j)
       enddo
    else
!OCL XFILL
       !$omp parallel do OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,momws)
       !$acc parallel loop async collapse(2) default(present) private(momws)
       do j = max(2,JS), JE
       do i = max(2,IS), IE
          ! at KS+1/2
          momws = MOMZ(KS,i,j) &
                + ( J13G(KS,i,j,I_XYW) * ( MOMX(KS,i,j) + MOMX(KS,i-1,j) + MOMX(KS+1,i,j) + MOMX(KS+1,i-1,j) ) &
                + J23G(KS,i,j,I_XYW) * ( MOMY(KS,i,j) + MOMY(KS,i,j-1) + MOMY(KS+1,i,j) + MOMY(KS+1,i,j-1) ) ) &
                * 0.25_RP / GSQRT(KS,i,j,I_XYW)
          ! at KS
          ! momws at the surface is assumed to be zero
          W(KS,i,j) = ( momws * 0.5_RP                                               &
                       - ( J13G(KS,i,j,I_XYZ) * ( MOMX(KS,i,j) + MOMX(KS,i-1,j) )    &
                         + J23G(KS,i,j,I_XYZ) * ( MOMY(KS,i,j) + MOMY(KS,i,j-1) ) )  &
                         * 0.5_RP / GSQRT(KS,i,j,I_XYZ)                              &
                      ) / DENS(KS,i,j)
       enddo
       enddo
    end if
    endif
    if( .NOT. PRC_HAS_U ) then
!OCL XFILL
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(2) default(present)
    do j = JS, JE
    do i = IS, IE
       W(KE,i,j) = 0.5_RP * ( MOMZ(KE-1,i,j) ) / DENS(KE,i,j)
    enddo
    enddo
    endif
    if ( PRC_TwoD ) then
!OCL XFILL
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc parallel loop async collapse(2) default(present)
       do j = JS, JE
       do k = KS, KE
          U(k,IS,j) = MOMX(k,IS,j) / DENS(k,IS,j)
       enddo
       enddo
    else
!OCL XFILL
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = max(2,IS), IE
       do k = KS, KE
          U(k,i,j) = 0.5_RP * ( MOMX(k,i-1,j)+MOMX(k,i,j) ) / DENS(k,i,j)
       enddo
       enddo
       enddo
!OCL XFILL
       !$omp parallel do private(j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS, JE
       do k = KS, KE
          U(k,1,j) = MOMX(k,1,j) / DENS(k,1,j)
       enddo
       enddo
    end if

   !OCL XFILL
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present)
    do j = max(2,JS), JE
    do i = IS, IE
    do k = KS, KE
       V(k,i,j) = 0.5_RP * ( MOMY(k,i,j-1)+MOMY(k,i,j) ) / DENS(k,i,j)
    enddo
    enddo
    enddo
!OCL XFILL
    !$omp parallel do private(i,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(2) default(present)
    do i = IS, IE
    do k = KS, KE
       V(k,i,1) = MOMY(k,i,1) / DENS(k,i,1)
    enddo
    enddo

    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(2) default(present) private(k)
    do j  = JS, JE
    do i  = IS, IE
       do k = 1, KS-1
          W(k,i,j) = W(KS,i,j)
       enddo
       do k = 1, KS-1
          U(k,i,j) = U(KS,i,j)
       enddo
       do k = 1, KS-1
          V(k,i,j) = V(KS,i,j)
       enddo
       do k = KE+1, KA
          W(k,  i,j) = W(KE,i,j)
       enddo
       do k = KE+1, KA
          U(k,  i,j) = U(KE,i,j)
       enddo
       do k = KE+1, KA
          V(k,  i,j) = V(KE,i,j)
       enddo
    enddo
    enddo

    !$acc end data

    return
  end subroutine ATMOS_DIAGNOSTIC_CARTESC_get_vel

end module scale_atmos_diagnostic_cartesC
