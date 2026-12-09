!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics common
!!
!! @par Description
!!          common subroutines for Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_common
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_index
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
  public :: ATMOS_DYN_wdamp_setup
  public :: ATMOS_DYN_fill_halo
  public :: ATMOS_DYN_Copy_boundary
  public :: ATMOS_DYN_Copy_boundary_tracer
  public :: ATMOS_DYN_divergence
  public :: ATMOS_DYN_prep_pres_linearization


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
  !> Setup
  subroutine ATMOS_DYN_wdamp_setup( &
       wdamp_coef,              &
       wdamp_tau, wdamp_height, &
       FZG, BND_D, BND_U         )
    use scale_const, only: &
       PI  => CONST_PI, &
       EPS => CONST_EPS
    implicit none

    real(RP), intent(inout) :: wdamp_coef(KA)
    real(RP), intent(in)    :: wdamp_tau
    real(RP), intent(in)    :: wdamp_height
    real(RP), intent(in)    :: FZG(0:KAG)
    logical,  intent(in)    :: BND_D
    logical,  intent(in)    :: BND_U
    real(RP) :: alpha, sw

    integer :: KKS, KKE
    integer :: k, kk
    !---------------------------------------------------------------------------

    if ( wdamp_height < 0.0_RP ) then
       wdamp_coef(:) = 0.0_RP
    elseif( FZG(KEG)-wdamp_height < EPS ) then
       wdamp_coef(:) = 0.0_RP
    else
       alpha = 1.0_RP / wdamp_tau

       KKS = 1
       if( BND_D ) KKS = KS
       KKE = KA
       if( BND_U ) KKE = KE

       do k = KKS, KKE
          kk = k - KS + KS_inG
          sw = 0.5_RP + sign( 0.5_RP, FZG(kk)-wdamp_height )

          wdamp_coef(k) = alpha * sw &
                        * 0.5_RP * ( 1.0_RP - cos( PI * (FZG(kk)-wdamp_height) / (FZG(KEG)-wdamp_height)) )
       enddo
       if( BND_D ) then
       wdamp_coef(   1:KS-1) = wdamp_coef(KS)
       endif
       if( BND_U ) then
       wdamp_coef(KE+1:KA  ) = wdamp_coef(KE)
       endif

       LOG_NEWLINE
       LOG_INFO("ATMOS_DYN_wdamp_setup",*)                          'Setup Rayleigh damping coefficient'
       LOG_INFO_CONT('(1x,A)')                   '|=== Rayleigh Damping Coef ===|'
       LOG_INFO_CONT('(1x,A)')                   '|     k     zh[m]    coef[/s] |'
       do k = KA, KE+1, -1
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' |'
       enddo
       if( BND_U ) then
       k = KE
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' | KE = TOA'
       else
       k = KE
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' | KE'
       endif
       do k = KE-1, KS, -1
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' |'
       enddo
       if( BND_D ) then
       k = KS-1
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' | KS-1 = surface'
       else
       k = KS-1
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' | KS-1'
       endif
       do k = KS-2, 1, -1
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,ES12.4,A)') '| ',k, FZG(kk), wdamp_coef(k),' |'
       enddo
       k = 0
       kk = k - KS + KS_inG
       LOG_INFO_CONT('(1x,A,I5,F10.2,12x,A)')    '| ',k, FZG(kk),               ' |'
       LOG_INFO_CONT('(1x,A)')                   '|=============================|'
    endif

    return
  end subroutine ATMOS_DYN_wdamp_setup

  !-----------------------------------------------------------------------------

  subroutine ATMOS_DYN_fill_halo( var,             &
      fill_constval, lateral_halo, top_bottom_halo )
   implicit none

   real(RP), intent(inout) :: var(KA,IA,JA)
   real(RP), intent(in) :: fill_constval
   logical, intent(in) :: lateral_halo
   logical, intent(in) :: top_bottom_halo

   integer :: i, j, k
   !----------------------------
!$acc data copy(var)
   !$acc kernels
   if (lateral_halo) then
!OCL XFILL
      do j = 1, JA
      do i = 1, ISB-1
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      do i = IEB+1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
!OCL XFILL
      do j = 1, JSB-1
      do i = 1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
!OCL XFILL
      do j = JEB+1, JA
      do i = 1, IA
      do k = 1, KA
         var(k,i,j) = fill_constval
      enddo
      enddo
      enddo
   end if

   if (top_bottom_halo) then
   !OCL XFILL
      do j = JS, JE
      do i = IS, IE
         var(   1:KS-1,i,j) = fill_constval
         var(KE+1:KA  ,i,j) = fill_constval
      enddo
      enddo
   end if
   !$acc end kernels

    !$acc end data

   return
  end subroutine ATMOS_DYN_fill_halo

  subroutine ATMOS_DYN_Copy_boundary( &
       DENS,  MOMZ,  MOMX,  MOMY,  RHOT,  PROG, &
       DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, PROG0, &
       BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: DENS (KA,IA,JA)
    real(RP), intent(inout) :: MOMZ (KA,IA,JA)
    real(RP), intent(inout) :: MOMX (KA,IA,JA)
    real(RP), intent(inout) :: MOMY (KA,IA,JA)
    real(RP), intent(inout) :: RHOT (KA,IA,JA)
    real(RP), intent(inout) :: PROG (KA,IA,JA,VA)
    real(RP), intent(in)    :: DENS0(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ0(KA,IA,JA)
    real(RP), intent(in)    :: MOMX0(KA,IA,JA)
    real(RP), intent(in)    :: MOMY0(KA,IA,JA)
    real(RP), intent(in)    :: RHOT0(KA,IA,JA)
    real(RP), intent(in)    :: PROG0(KA,IA,JA,VA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: k, i, j, iv

!$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, PROG) copyin(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, PROG0)
    if ( BND_W .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,IS,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present) private(iv)
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,IE,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present) private(iv)
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$omp parallel do private(j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
       !$acc parallel loop async collapse(2) default(present)
       do j = 1, JA
       do k = KS, KE
          MOMX(k,IE,j) = MOMX0(k,IE,j)
       enddo
       enddo
    end if
    if ( BND_S ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JS,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present) private(iv)
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
    end if
    if ( BND_N ) then
       !$omp parallel do default(none) private(j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,iv) &
       !$omp shared(JA,JE,IA,KS,KE,DENS,DENS0,MOMZ,MOMZ0,MOMX,MOMX0,MOMY,MOMY0,RHOT,RHOT0,VA,PROG,PROG0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present) private(iv)
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          DENS(k,i,j) = DENS0(k,i,j)
          MOMZ(k,i,j) = MOMZ0(k,i,j)
          MOMX(k,i,j) = MOMX0(k,i,j)
          MOMY(k,i,j) = MOMY0(k,i,j)
          RHOT(k,i,j) = RHOT0(k,i,j)
          do iv = 1, VA
             PROG(k,i,j,iv) = PROG0(k,i,j,iv)
          end do
       enddo
       enddo
       enddo
       !$omp parallel do private(i,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
       !$acc parallel loop async collapse(2) default(present)
       do i = 1, IA
       do k = KS, KE
          MOMY(k,i,JE) = MOMY0(k,i,JE)
       enddo
       enddo
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_Copy_boundary

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Copy_boundary_tracer( &
       QTRC, QTRC0, &
       BND_W, BND_E, BND_S, BND_N, TwoD )
    implicit none
    real(RP), intent(inout) :: QTRC (KA,IA,JA)
    real(RP), intent(in)    :: QTRC0(KA,IA,JA)
    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: TwoD

    integer :: k, i, j

!$acc data copy(QTRC) copyin(QTRC0)
    if ( BND_W .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IS,KS,KE,QTRC,QTRC0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present)
       do j = 1, JA
       do i = 1, IS-1
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
    end if
    if ( BND_E .and. (.not. TwoD) ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,IE,IA,KS,KE,QTRC,QTRC0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present)
       do j = 1, JA
       do i = IE+1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
    end if
    if ( BND_S ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JS,IA,KS,KE,QTRC,QTRC0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present)
       do j = 1, JS-1
       do i = 1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
    end if
    if ( BND_N ) then
       !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
       !$omp shared(JA,JE,IA,KS,KE,QTRC,QTRC0)
!OCL XFILL
       !$acc parallel loop async collapse(3) default(present)
       do j = JE+1, JA
       do i = 1, IA
       do k = KS, KE
          QTRC(k,i,j) = QTRC0(k,i,j)
       enddo
       enddo
       enddo
    end if

    !$acc end data

    return
  end subroutine ATMOS_DYN_Copy_boundary_tracer

  !-----------------------------------------------------------------------------

  subroutine ATMOS_DYN_divergence( &
       DDIV, &
       MOMZ, MOMX, MOMY, &
       GSQRT, J13G, J23G, J33G, MAPF, &
       BND_D, BND_U, TwoD, &
       RCDZ, RCDX, RCDY, RFDZ, FDZ )
    implicit none
    real(RP), intent(out) :: DDIV(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA)
    real(RP), intent(in)  :: MOMX(KA,IA,JA)
    real(RP), intent(in)  :: MOMY(KA,IA,JA)
    real(RP), intent(in)  :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)  :: J13G(KA,IA,JA,7)
    real(RP), intent(in)  :: J23G(KA,IA,JA,7)
    real(RP), intent(in)  :: J33G
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)
    logical,  intent(in)  :: TwoD
    real(RP), intent(in)  :: RCDZ(KA)
    real(RP), intent(in)  :: RCDX(IA)
    real(RP), intent(in)  :: RCDY(JA)
    real(RP), intent(in)  :: RFDZ(KA-1)
    real(RP), intent(in)  :: FDZ(KA-1)
    logical,  intent(in)  :: BND_D
    logical,  intent(in)  :: BND_U
    integer :: k, i, j

    ! asynchronous (no synchronisation inside a CUDA graph): the large step keeps the arrays on the device, so the
    ! data region moves nothing
!$acc data copy(DDIV) copyin(MOMZ, MOMX, MOMY, GSQRT, J13G, J23G, MAPF, RCDZ, RCDX, RCDY, RFDZ, FDZ) async
    call PROF_rapstart("DYN_divercence", 2)

    ! 3D divergence at the levels that the divergence damping uses (KS to KE+1)

    if ( TwoD ) then
       !$omp parallel do private(j,k) OMP_SCHEDULE_
       !$acc parallel loop async collapse(2) default(present)
       do j = JS, JE+1
       do k = KS, KE+1
          DDIV(k,IS,j) = ( MOMZ(k,IS,j) - MOMZ(k-1,IS,j) ) * RCDZ(k) &
                       + ( MOMY(k,IS,j  ) - MOMY(k,IS,j-1) ) * RCDY(j)
       enddo
       enddo
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(j) OMP_SCHEDULE_
       !$acc parallel loop async collapse(1) default(present)
       do j = JS, JE+1
          if( BND_D ) then
          DDIV(KS,IS,j) = ( MOMZ(KS,IS,j) ) * RCDZ(KS) &
                        + ( MOMY(KS,IS,j  ) - MOMY(KS,IS,j-1) ) * RCDY(j)
          endif
          if( BND_U ) then
          DDIV(KE,IS,j) = ( - MOMZ(KE-1,IS,j  ) ) * RCDZ(KE) &
                        + ( MOMY(KE,IS,j  ) - MOMY(KE,IS,j-1) ) * RCDY(j)
          endif
       enddo
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    else
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE+1
       do i = IS, IE+1
       do k = KS, KE+1
          DDIV(k,i,j) = ( MOMZ(k,i,j) - MOMZ(k-1,i  ,j  ) ) * RCDZ(k) &
                      + ( MOMX(k,i  ,j  ) - MOMX(k,i-1,j  ) ) * RCDX(i) &
                      + ( MOMY(k,i  ,j  ) - MOMY(k,i,  j-1) ) * RCDY(j)
       enddo
       enddo
       enddo
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS, JE+1
       do i = IS, IE+1
          if( BND_D ) then
          DDIV(KS,i,j) = ( MOMZ(KS,i,j) ) * RCDZ(KS) &
                       + ( MOMX(KS,i  ,j  ) - MOMX(KS,i-1,j  ) ) * RCDX(i) &
                       + ( MOMY(KS,i  ,j  ) - MOMY(KS,i,  j-1) ) * RCDY(j)
          endif
          if( BND_U ) then
          DDIV(KE,i,j) = ( - MOMZ(KE-1,i  ,j  ) ) * RCDZ(KE) &
                       + ( MOMX(KE,i  ,j  ) - MOMX(KE,i-1,j  ) ) * RCDX(i) &
                       + ( MOMY(KE,i  ,j  ) - MOMY(KE,i,  j-1) ) * RCDY(j)
          endif
       enddo
       enddo
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
    end if
    call PROF_rapend  ("DYN_divercence", 2)

    !$acc end data

    return
  end subroutine ATMOS_DYN_divergence


   !------------------------------------------------------------------------
   ! prepare thermodynamical data
   !   specific heat
   !   pressure data ( linearization )
   !
   ! pres = P0 * ( R * rhot / P0 )**(CP/CV)
   ! d pres / d rhot ~ CP*R/CV * ( R * rhot / P0 )**(R/CV)
   !                 = CP*R/CV * ( pres / P0 )**(R/CP)
   !                 = CP*R/CV * temp / pott
   !                 = CP/CV * pres / rhot
   ! pres ~ P0 * ( R * rhot0 / P0 ) ** (CP/CV) + CV*R/CP * ( pres / P0 )**(R/CP) * rhot'
   !------------------------------------------------------------------------

  subroutine ATMOS_DYN_prep_pres_linearization( &
   DPRES, RT2P, REF_rhot,                            & ! (out)
   RHOT, QTRC, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS, &
   BND_D, BND_U ) ! (in)
   use scale_const, only: &
      P0     => CONST_PRE00, &
      Rdry   => CONST_Rdry,  &
      CVdry  => CONST_CVdry, &
      CPdry  => CONST_CPdry
   implicit none

   real(RP), intent(out) :: DPRES(KA,IA,JA)
   real(RP), intent(out) :: RT2P(KA,IA,JA)
   real(RP), intent(out) :: REF_rhot(KA,IA,JA)
   real(RP), intent(in) :: RHOT(KA,IA,JA)
   real(RP), intent(in) :: QTRC(KA,IA,JA,QA)
   real(RP), intent(in) :: REF_pres(KA,IA,JA)
   real(RP), intent(in) :: AQ_R(QA)
   real(RP), intent(in) :: AQ_CV(QA)
   real(RP), intent(in) :: AQ_CP(QA)
   real(RP), intent(in) :: AQ_MASS(QA)
   logical,  intent(in) :: BND_D
   logical,  intent(in) :: BND_U

   integer :: KKS, KKE
   integer :: i, j, k
   integer :: iq
   real(RP) :: QDRY (KA) ! dry air
   real(RP) :: Rtot (KA) ! total R
   real(RP) :: CVtot(KA) ! total CV
   real(RP) :: CPtot(KA) ! total CP
#ifdef _OPENACC
   real(RP), allocatable, save :: Rtot_w(:,:,:), CVtot_w(:,:,:), CPtot_w(:,:,:), QDRY_w(:,:,:)
#endif
   real(RP) :: PRES      ! pressure

#ifdef DRY
   real(RP) :: CPovCV
#endif

   !--------------------------------------
!$acc data copy(DPRES, RT2P, REF_rhot) copyin(RHOT, QTRC, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS) async

#ifdef DRY
   CPovCV = CPdry / CVdry
#endif

   KKS = KS
   if( BND_D ) KKS = KS
   KKE = KE+1
   if( BND_U ) KKE = KE

!OCL XFILL
   !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
   !$omp shared(JA,IA,KS,KE,KKS,KKE,BND_D,BND_U) &
   !$omp shared(P0,Rdry,RHOT,AQ_R,AQ_CV,AQ_CP,QTRC,AQ_MASS,REF_rhot,REF_pres,CPdry,CVdry,QA,RT2P,DPRES) &
#ifdef DRY
   !$omp shared(CPovCV) &
#endif
   !$omp private(i,j,k,iq) &
   !$omp private(PRES,Rtot,CVtot,CPtot,QDRY)
#ifdef _OPENACC
   ! the per-column work arrays are kept on the device as 3-D arrays (private arrays would be
   ! allocated at every launch); same loops and operations as below
   if ( .not. allocated(Rtot_w) ) then
      allocate( Rtot_w(KA,IA,JA), CVtot_w(KA,IA,JA), CPtot_w(KA,IA,JA), QDRY_w(KA,IA,JA) )
      !$acc enter data create(Rtot_w, CVtot_w, CPtot_w, QDRY_w)
   end if
   !$acc parallel loop async collapse(2) default(present) private(k,iq,PRES)
   do j = 1, JA
   do i = 1, IA
      do k = KKS, KKE
         Rtot_w(k,i,j) = 0.0_RP
         CVtot_w(k,i,j) = 0.0_RP
         CPtot_w(k,i,j) = 0.0_RP
         QDRY_w(k,i,j) = 1.0_RP
      end do
      do iq = 1, QA
         do k = KKS, KKE
            Rtot_w(k,i,j) = Rtot_w(k,i,j) + AQ_R (iq) * QTRC(k,i,j,iq)
            CVtot_w(k,i,j) = CVtot_w(k,i,j) + AQ_CV(iq) * QTRC(k,i,j,iq)
            CPtot_w(k,i,j) = CPtot_w(k,i,j) + AQ_CP(iq) * QTRC(k,i,j,iq)
            QDRY_w(k,i,j) = QDRY_w(k,i,j) - QTRC(k,i,j,iq) * AQ_MASS(iq)
         enddo
      end do
      do k = KKS, KKE
         Rtot_w(k,i,j) = Rtot_w(k,i,j) + Rdry  * QDRY_w(k,i,j)
         CVtot_w(k,i,j) = CVtot_w(k,i,j) + CVdry * QDRY_w(k,i,j)
         CPtot_w(k,i,j) = CPtot_w(k,i,j) + CPdry * QDRY_w(k,i,j)
      end do
      do k = KKS, KKE
        PRES = P0 * ( Rtot_w(k,i,j) * RHOT(k,i,j) / P0 )**( CPtot_w(k,i,j) / CVtot_w(k,i,j) )
        RT2P(k,i,j) = CPtot_w(k,i,j) / CVtot_w(k,i,j) * PRES / RHOT(k,i,j)
        DPRES(k,i,j) = PRES - REF_pres(k,i,j)
        REF_rhot(k,i,j) = RHOT(k,i,j)
      end do
      if( BND_D ) &
      DPRES(KS-1,i,j) = DPRES(KS+1,i,j) + ( REF_pres(KS+1,i,j) - REF_pres(KS-1,i,j) )
      if( BND_U ) &
      DPRES(KE+1,i,j) = DPRES(KE-1,i,j) + ( REF_pres(KE-1,i,j) - REF_pres(KE+1,i,j) )
   end do
   end do
#else
   do j = 1, JA
   do i = 1, IA
      do k = KKS, KKE
         Rtot (k) = 0.0_RP
         CVtot(k) = 0.0_RP
         CPtot(k) = 0.0_RP
         QDRY (k) = 1.0_RP
      end do
      do iq = 1, QA
         do k = KKS, KKE
            Rtot (k) = Rtot (k) + AQ_R (iq) * QTRC(k,i,j,iq)
            CVtot(k) = CVtot(k) + AQ_CV(iq) * QTRC(k,i,j,iq)
            CPtot(k) = CPtot(k) + AQ_CP(iq) * QTRC(k,i,j,iq)
            QDRY (k) = QDRY (k) - QTRC(k,i,j,iq) * AQ_MASS(iq)
         enddo
      end do
      do k = KKS, KKE
         Rtot (k) = Rtot (k) + Rdry  * QDRY(k)
         CVtot(k) = CVtot(k) + CVdry * QDRY(k)
         CPtot(k) = CPtot(k) + CPdry * QDRY(k)
      end do
      do k = KKS, KKE
        PRES = P0 * ( Rtot(k) * RHOT(k,i,j) / P0 )**( CPtot(k) / CVtot(k) )
        RT2P(k,i,j) = CPtot(k) / CVtot(k) * PRES / RHOT(k,i,j)
        DPRES(k,i,j) = PRES - REF_pres(k,i,j)
        REF_rhot(k,i,j) = RHOT(k,i,j)
      end do
      if( BND_D ) &
      DPRES(KS-1,i,j) = DPRES(KS+1,i,j) + ( REF_pres(KS+1,i,j) - REF_pres(KS-1,i,j) )
      if( BND_U ) &
      DPRES(KE+1,i,j) = DPRES(KE-1,i,j) + ( REF_pres(KE-1,i,j) - REF_pres(KE+1,i,j) )
   end do
   end do
#endif

    !$acc end data

   return
 end subroutine ATMOS_DYN_prep_pres_linearization

end module scale_atmos_dyn_common
