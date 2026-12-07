!-------------------------------------------------------------------------------
!> module atmosphere / diagnostic
!!
!! @par Description
!!          Calculate diagnostic variables
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_diagnostic
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
#ifdef _OPENACC
  use openacc, only: &
     acc_is_present,      &
     acc_get_cuda_stream, &
     acc_async_noval
#endif
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_DIAGNOSTIC_get_therm_rhot
  public :: ATMOS_DIAGNOSTIC_get_therm_rhoe
  public :: ATMOS_DIAGNOSTIC_get_phyd
  public :: ATMOS_DIAGNOSTIC_get_potv
  public :: ATMOS_DIAGNOSTIC_get_teml
  public :: ATMOS_DIAGNOSTIC_get_n2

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
  !> ATMOS_DIAGNOSTIC_get_therm_rhot
  !! potential temperature, temperature, pressure
  !<
  subroutine ATMOS_DIAGNOSTIC_get_therm_rhot( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       DENS, RHOT,             &
       Rtot, CVtot, CPtot,     &
       POTT, TEMP, PRES, EXNER )
    use scale_atmos_thermodyn, only: &
       THERMODYN_rhot2temp_pres => ATMOS_THERMODYN_rhot2temp_pres
    integer,  intent(in)  :: KA, KS, KE
    integer,  intent(in)  :: IA, IS, IE
    integer,  intent(in)  :: JA, JS, JE

    real(RP), intent(in)  :: DENS (KA,IA,JA)
    real(RP), intent(in)  :: RHOT (KA,IA,JA)
    real(RP), intent(in)  :: Rtot (KA,IA,JA)
    real(RP), intent(in)  :: CVtot(KA,IA,JA)
    real(RP), intent(in)  :: CPtot(KA,IA,JA)

    real(RP), intent(out) :: POTT (KA,IA,JA)
    real(RP), intent(out) :: TEMP (KA,IA,JA)
    real(RP), intent(out) :: PRES (KA,IA,JA)
    real(RP), intent(out) :: EXNER(KA,IA,JA)

    integer :: k, i, j
    !---------------------------------------------------------------------------
!$acc data copy(POTT, TEMP, PRES, EXNER) copyin(DENS, RHOT, Rtot, CVtot, CPtot) async

    call THERMODYN_rhot2temp_pres( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                   DENS(:,:,:), RHOT(:,:,:),                & ! (in)
                                   Rtot(:,:,:), CVtot(:,:,:), CPtot(:,:,:), & ! (in)
                                   TEMP(:,:,:), PRES(:,:,:)                 ) ! (out)


!OCL XFILL
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(POTT,EXNER,RHOT,DENS,TEMP) &
    !$omp shared(KS,KE,IS,IE,JS,JE)
    !$acc parallel loop async collapse(3) default(present)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       POTT (k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
       EXNER(k,i,j) = TEMP(k,i,j) / POTT(k,i,j)
    enddo
    enddo
    enddo

    !$acc end data

    return
  end subroutine ATMOS_DIAGNOSTIC_get_therm_rhot

  !-----------------------------------------------------------------------------
  !> ATMOS_DIAGNOSTIC_get_therm_rhoe
  !! potential temperature, temperature, pressure
  !<
  subroutine ATMOS_DIAGNOSTIC_get_therm_rhoe( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         DENS, RHOE, Rtot, CPtot, CVtot, & ! (in)
         TEMP, POTT, PRES, EXNER         ) ! (out)
    use scale_const, only: &
       PRE00 => CONST_PRE00
    implicit none
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in) :: DENS (KA,IA,JA)
    real(RP), intent(in) :: RHOE (KA,IA,JA)
    real(RP), intent(in) :: Rtot (KA,IA,JA)
    real(RP), intent(in) :: CPtot(KA,IA,JA)
    real(RP), intent(in) :: CVtot(KA,IA,JA)

    real(RP), intent(out) :: POTT (KA,IA,JA)
    real(RP), intent(out) :: TEMP (KA,IA,JA)
    real(RP), intent(out) :: PRES (KA,IA,JA)
    real(RP), intent(out) :: EXNER(KA,IA,JA)

    integer :: i, j, k

    !$omp parallel do
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       TEMP (k,i,j) = RHOE(k,i,j) / ( CVtot(k,i,j) * DENS(k,i,j) )
       PRES (k,i,j) = DENS(k,i,j) * Rtot(k,i,j) * TEMP(k,i,j)
       EXNER(k,i,j) = ( PRES(k,i,j) / PRE00 )**( Rtot(k,i,j) / CPtot(k,i,j) )
       POTT (k,i,j) = TEMP(k,i,j) / EXNER(k,i,j)
    end do
    end do
    end do

    return
  end subroutine ATMOS_DIAGNOSTIC_get_therm_rhoe

  !-----------------------------------------------------------------------------
  !> ATMOS_DIAGNOSTIC_get_phyd
  !! hydrostatic pressure
  !<
  subroutine ATMOS_DIAGNOSTIC_get_phyd( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       DENS, PRES, &
       CZ, FZ,     &
       PHYD,       &
       PHYDH       )
    use scale_const, only: &
       EPS  => CONST_EPS, &
       GRAV => CONST_GRAV
    implicit none

    integer,  intent(in)  :: KA, KS, KE
    integer,  intent(in)  :: IA, IS, IE
    integer,  intent(in)  :: JA, JS, JE
    real(RP), intent(in)  :: DENS (  KA,IA,JA)
    real(RP), intent(in)  :: PRES (  KA,IA,JA)
    real(RP), intent(in)  :: CZ   (  KA,IA,JA)
    real(RP), intent(in)  :: FZ   (0:KA,IA,JA)
    real(RP), intent(out) :: PHYD (  KA,IA,JA)
    real(RP), intent(out) :: PHYDH(0:KA,IA,JA)

    real(RP) :: diff

    integer  :: k, i, j
#ifdef SCALE_CUDA
    interface
       subroutine atmos_diagnostic_get_phyd_cuda( KA, KS, KE, IA, IS, IE, JS, JE, GRAV, EPS, &
                                                  DENS, PRES, CZ, FZ, PHYD, PHYDH, stream ) bind(C)
         use iso_c_binding, only: c_int, c_double, c_intptr_t
         integer(c_int),      value :: KA, KS, KE, IA, IS, IE, JS, JE
         real(c_double),      value :: GRAV, EPS
         real(c_double), intent(in) :: DENS(*), PRES(*), CZ(*), FZ(*)
         real(c_double)             :: PHYD(*), PHYDH(*)
         integer(c_intptr_t), value :: stream
       end subroutine atmos_diagnostic_get_phyd_cuda
    end interface
#endif
    !---------------------------------------------------------------------------

#ifdef SCALE_CUDA
    ! on the GPU in CUDA C++ (one warp per column: the loop below reads memory KA elements apart)
    if ( RP == 8 .and. acc_is_present(DENS) .and. acc_is_present(PRES) .and. acc_is_present(CZ) &
         .and. acc_is_present(FZ) .and. acc_is_present(PHYD) .and. acc_is_present(PHYDH) ) then
       !$acc host_data use_device(DENS, PRES, CZ, FZ, PHYD, PHYDH)
       call atmos_diagnostic_get_phyd_cuda( KA, KS, KE, IA, IS, IE, JS, JE, GRAV, EPS, &
                                            DENS, PRES, CZ, FZ, PHYD, PHYDH, acc_get_cuda_stream(acc_async_noval) )
       !$acc end host_data
       return
    endif
#endif
!$acc data copy(PHYD, PHYDH) copyin(DENS, PRES, CZ, FZ) async

    !$omp parallel do default(none) OMP_SCHEDULE_ &
    !$omp private(i,j,k) &
    !$omp private(diff) &
    !$omp shared(PHYD,PHYDH,DENS,PRES,CZ,FZ,GRAV,EPS) &
    !$omp shared(KS,KE,IS,IE,JS,JE)
    !$acc parallel loop async collapse(2) default(present) private(k,diff)
    do j = JS, JE
    do i = IS, IE
       PHYDH(KE,i,j) = PRES(KE,i,j) - DENS(KE,i,j) * GRAV * ( FZ(KE,i,j) - CZ(KE,i,j) )
       do k = KE-1, KS-1, -1
          PHYDH(k,i,j) = PHYDH(k+1,i,j) + DENS(k+1,i,j) * GRAV * ( FZ(k+1,i,j) - FZ(k,i,j) )
       end do
       PHYD(KE,i,j) = PRES(KE,i,j)
       diff = 0.0_RP
       do k = KE-1, KS, -1
          PHYD(k,i,j) = PHYD(k+1,i,j) + ( DENS(k+1,i,j) + DENS(k,i,j) ) * GRAV * ( CZ(k+1,i,j) - CZ(k,i,j) ) * 0.5_RP
          diff = diff + ( PRES(k,i,j) - PHYD(k,i,j) ) * ( FZ(k,i,j) - FZ(k-1,i,j) )
       end do
       diff = diff / ( FZ(KE,i,j) - FZ(KS-1,i,j) )
       diff = max( diff, EPS - PHYDH(KE,i,j) )
       do k = KS-1, KE
          PHYDH(k,i,j) = PHYDH(k,i,j) + diff
       end do
       do k = KS, KE
          PHYD(k,i,j) = PHYD(k,i,j) + diff
       end do
    enddo
    enddo

    !$acc end data

    return
  end subroutine ATMOS_DIAGNOSTIC_get_phyd

  !-----------------------------------------------------------------------------
  !> ATMOS_DIAGNOSTIC_get_n2
  !! N^2
  !<
  subroutine ATMOS_DIAGNOSTIC_get_n2( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       POTT, Rtot,  &
       CZ, FZ, F2H, &
       BND_D, BND_U, &
       N2           )
    use scale_const, only: &
       GRAV => CONST_GRAV
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: POTT(KA,IA,JA)
    real(RP), intent(in)  :: Rtot(KA,IA,JA)

    real(RP), intent(in)  :: CZ (  KA,IA,JA)
    real(RP), intent(in)  :: FZ (0:KA,IA,JA)
    real(RP), intent(in)  :: F2H(KA,2,IA,JA)
    logical,  intent(in)  :: BND_D, BND_U

    real(RP), intent(out) :: N2  (KA,IA,JA)

    real(RP) :: RPT(KA) !> Rtot * PT (= Rdry * virtual potential temperature)
    real(RP) :: RPT_h(KA)
    real(RP) :: r0, rup, rdn, hp, hm

    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------
!$acc data copy(N2) copyin(POTT, Rtot, CZ, FZ, F2H) async

#ifdef _OPENACC
    ! pointwise on the GPU: per-column work arrays would be private arrays, allocated at every launch
    !$acc parallel loop async collapse(3) default(present) private(r0, rup, rdn, hp, hm)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       r0 = Rtot(k,i,j) * POTT(k,i,j)
       if ( BND_D .and. k == KS ) then
          rup = Rtot(k+1,i,j) * POTT(k+1,i,j)
          hp = f2h(k,1,i,j) * rup + f2h(k,2,i,j) * r0
          N2(k,i,j) = GRAV * ( hp - r0 ) / ( ( FZ(k,i,j) - CZ(k,i,j) ) * r0 )
       else if ( BND_U .and. k == KE ) then
          rdn = Rtot(k-1,i,j) * POTT(k-1,i,j)
          hm = f2h(k-1,1,i,j) * r0 + f2h(k-1,2,i,j) * rdn
          N2(k,i,j) = GRAV * ( r0 - hm ) / ( ( CZ(k,i,j) - FZ(k-1,i,j) ) * r0 )
       else
          rup = Rtot(k+1,i,j) * POTT(k+1,i,j)
          rdn = Rtot(k-1,i,j) * POTT(k-1,i,j)
          hp = f2h(k,1,i,j) * rup + f2h(k,2,i,j) * r0
          hm = f2h(k-1,1,i,j) * r0 + f2h(k-1,2,i,j) * rdn
          N2(k,i,j) = GRAV * ( hp - hm ) / ( ( FZ(k,i,j) - FZ(k-1,i,j) ) * r0 )
       endif
    end do
    end do
    end do
#else

    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp private(RPT,RPT_h,KKS,KKE) &
    !$omp shared(N2,POTT,Rtot,CZ,FZ,F2H,GRAV) &
    !$omp shared(KS,KE,IS,IE,JS,JE,BND_D,BND_U)
    do j = JS, JE
    do i = IS, IE

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE+1
       if( BND_U ) KKE = KE

       do k = KKS, KKE
          RPT(k) = Rtot(k,i,j) * POTT(k,i,j)
       end do

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       do k = KKS, KKE
          RPT_h(k) = f2h(k,1,i,j) * RPT(k+1) + f2h(k,2,i,j) * RPT(k)
       end do

       KKS = KS
       if( BND_D ) KKS = KS+1
       KKE = KE
       if( BND_U ) KKE = KE-1

       do k = KKS, KKE
          N2(k,i,j) = GRAV * ( RPT_h(k) - RPT_h(k-1) ) / ( ( FZ(k,i,j) - FZ(k-1,i,j) ) * RPT(k) )
       end do
       if( BND_D ) then
          N2(KS,i,j) = GRAV * ( RPT_h(KS) - RPT(KS) ) / ( ( FZ(KS,i,j) - CZ(KS,i,j) ) * RPT(KS) )
       endif
       if( BND_U ) then
          N2(KE,i,j) = GRAV * ( RPT(KE) - RPT_h(KE-1) ) / ( ( CZ(KE,i,j) - FZ(KE-1,i,j) ) * RPT(KE) )
       endif
    end do
    end do
#endif

    !$acc end data

    return
  end subroutine ATMOS_DIAGNOSTIC_get_n2

  !-----------------------------------------------------------------------------
  !> ATMOS_DIAGNOSTIC_get_potv
  !! virtual potential temperature
  !<
  subroutine ATMOS_DIAGNOSTIC_get_potv( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       POTT, &
       Rtot, &
       POTV  )
    use scale_const, only: &
       Rdry => CONST_Rdry
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: POTT(KA,IA,JA)
    real(RP), intent(in)  :: Rtot(KA,IA,JA)

    real(RP), intent(out) :: POTV(KA,IA,JA)

    integer  :: k, i, j
    !---------------------------------------------------------------------------

!OCL XFILL
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(POTV,POTT,Rtot,Rdry) &
    !$omp shared(KS,KE,IS,IE,JS,JE)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       POTV(k,i,j) = POTT(k,i,j) * Rtot(k,i,j) / Rdry
    end do
    end do
    end do

    return
  end subroutine ATMOS_DIAGNOSTIC_get_potv

  !-----------------------------------------------------------------------------
  !> ATMOS_DIAGNOSTIC_get_teml
  !! liqued water temperature
  !<
  subroutine ATMOS_DIAGNOSTIC_get_teml( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       TEMP,     &
       LHV, LHS, &
       QC, QI,   &
       CPtot,    &
       TEML      )
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in)  :: TEMP (KA,IA,JA)
    real(RP), intent(in)  :: LHV  (KA,IA,JA)
    real(RP), intent(in)  :: LHS  (KA,IA,JA)
    real(RP), intent(in)  :: QC   (KA,IA,JA)
    real(RP), intent(in)  :: QI   (KA,IA,JA)
    real(RP), intent(in)  :: CPtot(KA,IA,JA)

    real(RP), intent(out) :: TEML(KA,IA,JA)

    integer  :: k, i, j
    !---------------------------------------------------------------------------

!OCL XFILL
    !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
    !$omp private(i,j,k) &
    !$omp shared(TEML,TEMP,LHV,LHS,QC,QI,CPtot) &
    !$omp shared(KS,KE,IS,IE,JS,JE)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       TEML(k,i,j) = TEMP(k,i,j) &
                   - ( LHV(k,i,j) * QC(k,i,j) + LHS(k,i,j) * QI(k,i,j) ) / CPtot(k,i,j)
    end do
    end do
    end do

    return
  end subroutine ATMOS_DIAGNOSTIC_get_teml

end module scale_atmos_diagnostic
