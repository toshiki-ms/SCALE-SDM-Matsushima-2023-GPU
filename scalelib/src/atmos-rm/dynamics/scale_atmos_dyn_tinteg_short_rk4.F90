!-------------------------------------------------------------------------------
!> module Atmosphere / Dyn Tinteg
!!
!! @par Description
!!          Temporal integration in Dynamical core for Atmospheric process
!!          four stage Runge-Kutta scheme
!!
!! @author Team SCALE
!!
!! This module provides a 4th order and 4 stage classical runge=kutta method which is widely used.
!!   y_n+1 = y_n + (k1 + 2*k2 + 2*k3 + k4)/6
!!  where
!!   k1 = h f(xn,yn),
!!   k2 = h f(xn +  h/2, yn + k1/2),
!!   k3 = h f(xn +  h/2, yn + k2/2),
!!   k4 = h f(xn +  h  , yn + k3  ).
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tinteg_short_rk4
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
#if defined DEBUG || defined QUICKDEBUG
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
  public :: ATMOS_DYN_Tinteg_short_rk4_setup
  public :: ATMOS_DYN_Tinteg_short_rk4_finalize
  public :: ATMOS_DYN_Tinteg_short_rk4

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
  real(RP), private, allocatable :: DENS_RK1(:,:,:) ! prognostic variables (registers for stage2)
  real(RP), private, allocatable :: MOMZ_RK1(:,:,:)
  real(RP), private, allocatable :: MOMX_RK1(:,:,:)
  real(RP), private, allocatable :: MOMY_RK1(:,:,:)
  real(RP), private, allocatable :: RHOT_RK1(:,:,:)
  real(RP), private, allocatable :: DENS_RK2(:,:,:) ! prognostic variables (registers for stage3)
  real(RP), private, allocatable :: MOMZ_RK2(:,:,:)
  real(RP), private, allocatable :: MOMX_RK2(:,:,:)
  real(RP), private, allocatable :: MOMY_RK2(:,:,:)
  real(RP), private, allocatable :: RHOT_RK2(:,:,:)
  real(RP), private, allocatable :: DENS_RK3(:,:,:) ! prognostic variables (registers for stage4)
  real(RP), private, allocatable :: MOMZ_RK3(:,:,:)
  real(RP), private, allocatable :: MOMX_RK3(:,:,:)
  real(RP), private, allocatable :: MOMY_RK3(:,:,:)
  real(RP), private, allocatable :: RHOT_RK3(:,:,:)

  ! for communication
!!$  integer :: I_COMM_DENS_RK1 = 1
!!$  integer :: I_COMM_MOMZ_RK1 = 2
!!$  integer :: I_COMM_MOMX_RK1 = 3
!!$  integer :: I_COMM_MOMY_RK1 = 4
!!$  integer :: I_COMM_RHOT_RK1 = 5
!!$
!!$  integer :: I_COMM_DENS_RK2 = 1
!!$  integer :: I_COMM_MOMZ_RK2 = 2
!!$  integer :: I_COMM_MOMX_RK2 = 3
!!$  integer :: I_COMM_MOMY_RK2 = 4
!!$  integer :: I_COMM_RHOT_RK2 = 5
!!$
!!$  integer :: I_COMM_DENS_RK3 = 1
!!$  integer :: I_COMM_MOMZ_RK3 = 2
!!$  integer :: I_COMM_MOMX_RK3 = 3
!!$  integer :: I_COMM_MOMY_RK3 = 4
!!$  integer :: I_COMM_RHOT_RK3 = 5

  logical :: dir_dens(26)
  logical :: dir_momz(26)
  logical :: dir_momx(26)
  logical :: dir_momy(26)
  logical :: dir_rhot(26)

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tinteg_short_rk4_setup( &
       tinteg_type )
    use scale_prc, only: &
       PRC_abort
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_prc_cartesC, only: &
       PRC_D,    &
       PRC_U,    &
       PRC_W,    PRC_WD,    PRC_WU,  &
       PRC_N,    PRC_ND,    PRC_NU,  &
       PRC_E,    PRC_ED,    PRC_EU,  &
       PRC_S,    PRC_SD,    PRC_SU,  &
       PRC_NW,   PRC_NWD,   PRC_NWU, &
       PRC_NE,   PRC_NED,   PRC_NEU, &
       PRC_SW,   PRC_SWD,   PRC_SWU, &
       PRC_SE,   PRC_SED,   PRC_SEU
    use scale_comm_cartesC, only: &
       COMM_vars_init, &
       COMM_vars8_init
    implicit none

    character(len=*) :: tinteg_type

    integer :: iv
    !---------------------------------------------------------------------------

    if ( tinteg_type /= 'RK4' ) then
       LOG_ERROR("ATMOS_DYN_Tinteg_short_rk4_setup",*) 'TINTEG_TYPE is not RK4. Check!'
       call PRC_abort
    end if

    allocate( DENS_RK1(KA,IA,JA) )
    allocate( MOMZ_RK1(KA,IA,JA) )
    allocate( MOMX_RK1(KA,IA,JA) )
    allocate( MOMY_RK1(KA,IA,JA) )
    allocate( RHOT_RK1(KA,IA,JA) )

    allocate( DENS_RK2(KA,IA,JA) )
    allocate( MOMZ_RK2(KA,IA,JA) )
    allocate( MOMX_RK2(KA,IA,JA) )
    allocate( MOMY_RK2(KA,IA,JA) )
    allocate( RHOT_RK2(KA,IA,JA) )

    allocate( DENS_RK3(KA,IA,JA) )
    allocate( MOMZ_RK3(KA,IA,JA) )
    allocate( MOMX_RK3(KA,IA,JA) )
    allocate( MOMY_RK3(KA,IA,JA) )
    allocate( RHOT_RK3(KA,IA,JA) )

    ! communication pattern
    dir_dens = .true.
    dir_dens(PRC_NWD) = .false.
    dir_dens(PRC_NED) = .false.
    dir_dens(PRC_SWD) = .false.
    dir_dens(PRC_SED) = .false.
    dir_dens(PRC_NWU) = .false.
    dir_dens(PRC_NEU) = .false.
    dir_dens(PRC_SWU) = .false.
    dir_dens(PRC_SEU) = .false.

    dir_momz = .false.
    dir_momz(PRC_N) = .true.
    dir_momz(PRC_W) = .true.
    dir_momz(PRC_S) = .true.
    dir_momz(PRC_E) = .true.
    dir_momz(PRC_D) = .true.
    dir_momz(PRC_U) = .true.
    dir_momz(PRC_ED) = .true.
    dir_momz(PRC_ND) = .true.

    dir_momx = .false.
    dir_momx(PRC_N) = .true.
    dir_momx(PRC_W) = .true.
    dir_momx(PRC_S) = .true.
    dir_momx(PRC_E) = .true.
    dir_momx(PRC_D) = .true.
    dir_momx(PRC_U) = .true.
    dir_momx(PRC_WU) = .true.
    dir_momx(PRC_NW) = .true.

    dir_momy = .false.
    dir_momy(PRC_N) = .true.
    dir_momy(PRC_W) = .true.
    dir_momy(PRC_S) = .true.
    dir_momy(PRC_E) = .true.
    dir_momy(PRC_D) = .true.
    dir_momy(PRC_U) = .true.
    dir_momy(PRC_SU) = .true.
    dir_momy(PRC_SE) = .true.

    dir_rhot = .false.
    dir_rhot(PRC_N) = .true.
    dir_rhot(PRC_W) = .true.
    dir_rhot(PRC_S) = .true.
    dir_rhot(PRC_E) = .true.
    dir_rhot(PRC_D) = .true.
    dir_rhot(PRC_U) = .true.

!!$    I_COMM_DENS_RK1 = 1
!!$    I_COMM_MOMZ_RK1 = 2
!!$    I_COMM_MOMX_RK1 = 3
!!$    I_COMM_MOMY_RK1 = 4
!!$    I_COMM_RHOT_RK1 = 5
!!$    call COMM_vars_init( 'DENS_RK1', DENS_RK1, I_COMM_DENS_RK1, recv_dir = dir_dens )
!!$    call COMM_vars_init( 'MOMZ_RK1', MOMZ_RK1, I_COMM_MOMZ_RK1, recv_dir = dir_momz )
!!$    call COMM_vars_init( 'MOMX_RK1', MOMX_RK1, I_COMM_MOMX_RK1, recv_dir = dir_momx )
!!$    call COMM_vars_init( 'MOMY_RK1', MOMY_RK1, I_COMM_MOMY_RK1, recv_dir = dir_momy )
!!$    call COMM_vars_init( 'RHOT_RK1', RHOT_RK1, I_COMM_RHOT_RK1, recv_dir = dir_rhot )
!!$
!!$    I_COMM_DENS_RK2 = 1
!!$    I_COMM_MOMZ_RK2 = 2
!!$    I_COMM_MOMX_RK2 = 3
!!$    I_COMM_MOMY_RK2 = 4
!!$    I_COMM_RHOT_RK2 = 5
!!$    call COMM_vars_init( 'DENS_RK2', DENS_RK2, I_COMM_DENS_RK2, recv_dir = dir_dens )
!!$    call COMM_vars_init( 'MOMZ_RK2', MOMZ_RK2, I_COMM_MOMZ_RK2, recv_dir = dir_momz )
!!$    call COMM_vars_init( 'MOMX_RK2', MOMX_RK2, I_COMM_MOMX_RK2, recv_dir = dir_momx )
!!$    call COMM_vars_init( 'MOMY_RK2', MOMY_RK2, I_COMM_MOMY_RK2, recv_dir = dir_momy )
!!$    call COMM_vars_init( 'RHOT_RK2', RHOT_RK2, I_COMM_RHOT_RK2, recv_dir = dir_rhot )
!!$
!!$    I_COMM_DENS_RK3 = 1
!!$    I_COMM_MOMZ_RK3 = 2
!!$    I_COMM_MOMX_RK3 = 3
!!$    I_COMM_MOMY_RK3 = 4
!!$    I_COMM_RHOT_RK3 = 5
!!$    call COMM_vars_init( 'DENS_RK3', DENS_RK3, I_COMM_DENS_RK3, recv_dir = dir_dens )
!!$    call COMM_vars_init( 'MOMZ_RK3', MOMZ_RK3, I_COMM_MOMZ_RK3, recv_dir = dir_momz )
!!$    call COMM_vars_init( 'MOMX_RK3', MOMX_RK3, I_COMM_MOMX_RK3, recv_dir = dir_momx )
!!$    call COMM_vars_init( 'MOMY_RK3', MOMY_RK3, I_COMM_MOMY_RK3, recv_dir = dir_momy )
!!$    call COMM_vars_init( 'RHOT_RK3', RHOT_RK3, I_COMM_RHOT_RK3, recv_dir = dir_rhot )

    DENS_RK1(:,:,:) = UNDEF
    MOMZ_RK1(:,:,:) = UNDEF
    MOMX_RK1(:,:,:) = UNDEF
    MOMY_RK1(:,:,:) = UNDEF
    RHOT_RK1(:,:,:) = UNDEF

    DENS_RK2(:,:,:) = UNDEF
    MOMZ_RK2(:,:,:) = UNDEF
    MOMX_RK2(:,:,:) = UNDEF
    MOMY_RK2(:,:,:) = UNDEF
    RHOT_RK2(:,:,:) = UNDEF

    DENS_RK3(:,:,:) = UNDEF
    MOMZ_RK3(:,:,:) = UNDEF
    MOMX_RK3(:,:,:) = UNDEF
    MOMY_RK3(:,:,:) = UNDEF
    RHOT_RK3(:,:,:) = UNDEF

    !$acc enter data copyin(DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, &
    !$acc                   DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, &
    !$acc                   DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3)

    return
  end subroutine ATMOS_DYN_Tinteg_short_rk4_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_tinteg_short_rk4_finalize

    !$acc exit data delete(DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, &
    !$acc                  DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, &
    !$acc                  DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3)

    deallocate( DENS_RK1 )
    deallocate( MOMZ_RK1 )
    deallocate( MOMX_RK1 )
    deallocate( MOMY_RK1 )
    deallocate( RHOT_RK1 )

    deallocate( DENS_RK2 )
    deallocate( MOMZ_RK2 )
    deallocate( MOMX_RK2 )
    deallocate( MOMY_RK2 )
    deallocate( RHOT_RK2 )

    deallocate( DENS_RK3 )
    deallocate( MOMZ_RK3 )
    deallocate( MOMX_RK3 )
    deallocate( MOMY_RK3 )
    deallocate( RHOT_RK3 )

    return
  end subroutine ATMOS_DYN_tinteg_short_rk4_finalize
  !-----------------------------------------------------------------------------
  !> RK3
  subroutine ATMOS_DYN_tinteg_short_rk4( &
       DENS, MOMZ, MOMX, MOMY, RHOT, PROG,             &
       mflx_hi,  tflx_hi,                              &
       DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,         &
       DPRES0, CVtot, CORIOLI,                         &
       num_diff, wdamp_coef, divdmp_coef, DDIV,        &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T,                  &
       FLAG_FCT_ALONG_STREAM,                          &
       CDZ, FDZ, FDX, FDY,                             &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,             &
       REF_pres, REF_dens,                             &
       BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD, &
       dt, last,                                       &
       I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT )
    use scale_comm_cartesC, only: &
       COMM_vars, &
       COMM_vars8, &
       COMM_wait, &
       COMM_unpack, &
       COMM_wait_multi
    use scale_atmos_dyn_tstep_short_fvm_heve, only: &
       ATMOS_DYN_tstep_short_fvm_heve_comp, &
       ATMOS_DYN_tstep_short_fvm_heve_comp_comm
    use scale_atmos_dyn_tstep_short, only: &
       ATMOS_DYN_tstep => ATMOS_DYN_Tstep_short
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_Copy_boundary
    implicit none

    real(RP), intent(inout) :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ(KA,IA,JA)
    real(RP), intent(inout) :: MOMX(KA,IA,JA)
    real(RP), intent(inout) :: MOMY(KA,IA,JA)
    real(RP), intent(inout) :: RHOT(KA,IA,JA)
    real(RP), intent(inout) :: PROG(KA,IA,JA,VA)

    real(RP), intent(inout) :: mflx_hi(KA,IA,JA,3)
    real(RP), intent(out)   :: tflx_hi(KA,IA,JA,3)

    real(RP), intent(in)    :: DENS_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_t(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_t(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_t(KA,IA,JA)

    real(RP), intent(in)    :: DPRES0(KA,IA,JA)
    real(RP), intent(in)    :: CVtot(KA,IA,JA)
    real(RP), intent(in)    :: CORIOLI(IA,JA)
    real(RP), intent(in)    :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)    :: wdamp_coef(KA)
    real(RP), intent(in)    :: divdmp_coef
    real(RP), intent(in)    :: DDIV(KA,IA,JA)

    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM

    real(RP), intent(in)    :: CDZ (KA)
    real(RP), intent(in)    :: FDZ (KA-1)
    real(RP), intent(in)    :: FDX (IA-1)
    real(RP), intent(in)    :: FDY (JA-1)
    real(RP), intent(in)    :: RCDZ(KA)
    real(RP), intent(in)    :: RCDX(IA)
    real(RP), intent(in)    :: RCDY(JA)
    real(RP), intent(in)    :: RFDZ(KA-1)
    real(RP), intent(in)    :: RFDX(IA-1)
    real(RP), intent(in)    :: RFDY(JA-1)

    real(RP), intent(in)    :: PHI  (KA,IA,JA)   !< geopotential
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)    :: J13G (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)    :: J23G (KA,IA,JA,7) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)    :: J33G              !< (3,3) element of Jacobian matrix
    real(RP), intent(in)    :: MAPF (IA,JA,2,4)  !< map factor

    real(RP), intent(in)    :: REF_pres(KA,IA,JA)   !< reference pressure
    real(RP), intent(in)    :: REF_dens(KA,IA,JA)

    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: BND_D
    logical,  intent(in)    :: BND_U
    logical,  intent(in)    :: TwoD

    real(RP), intent(in)    :: dt
    logical,  intent(in)    :: last
    integer,  intent(in)    :: I_COMM_DENS
    integer,  intent(in)    :: I_COMM_MOMZ
    integer,  intent(in)    :: I_COMM_MOMX
    integer,  intent(in)    :: I_COMM_MOMY
    integer,  intent(in)    :: I_COMM_RHOT

#ifdef _OPENACC
    ! work arrays kept on the device between calls (arrays created per call are released by NVHPC
    ! only after the queue has drained, so the call would end with a wait)
    real(RP), allocatable, save :: DENS0(:,:,:), MOMZ0(:,:,:), MOMX0(:,:,:), MOMY0(:,:,:), RHOT0(:,:,:)
    real(RP), allocatable, save :: mflx_hi_RK(:,:,:,:,:), tflx_hi_RK(:,:,:,:,:)
#else
    real(RP) :: DENS0(KA,IA,JA)
    real(RP) :: MOMZ0(KA,IA,JA)
    real(RP) :: MOMX0(KA,IA,JA)
    real(RP) :: MOMY0(KA,IA,JA)
    real(RP) :: RHOT0(KA,IA,JA)

    real(RP) :: mflx_hi_RK(KA,IA,JA,3,3)
    real(RP) :: tflx_hi_RK(KA,IA,JA,3,3)
#endif

    real(RP) :: dtrk

    integer :: KE_OFF
    integer  :: i, j, k, iv, n
    logical :: unpack
#ifdef _OPENACC
    integer :: I_COMM5(5)
    logical :: dir5(26,5)
#endif
    !---------------------------------------------------------------------------

#ifdef _OPENACC
    if ( .not. allocated(DENS0) ) then
       allocate( DENS0(KA,IA,JA), MOMZ0(KA,IA,JA), MOMX0(KA,IA,JA), MOMY0(KA,IA,JA), RHOT0(KA,IA,JA) )
       allocate( mflx_hi_RK(KA,IA,JA,3,3), tflx_hi_RK(KA,IA,JA,3,3) )
       !$acc enter data create(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, mflx_hi_RK, tflx_hi_RK)
    endif
#endif
    !$acc data create(DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, mflx_hi_RK, tflx_hi_RK) async

#ifdef _OPENACC
    ! the five variables of every stage are exchanged together (one unpack kernel)
    I_COMM5 = (/ I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /)
    dir5(:,1) = dir_dens; dir5(:,2) = dir_momz; dir5(:,3) = dir_momx; dir5(:,4) = dir_momy; dir5(:,5) = dir_rhot
#endif

    call PROF_rapstart("DYN_RK4_Prep",3)

#ifdef DEBUG
    DENS_RK1(:,:,:) = UNDEF
    MOMZ_RK1(:,:,:) = UNDEF
    MOMX_RK1(:,:,:) = UNDEF
    MOMY_RK1(:,:,:) = UNDEF
    RHOT_RK1(:,:,:) = UNDEF

    DENS_RK2(:,:,:) = UNDEF
    MOMZ_RK2(:,:,:) = UNDEF
    MOMX_RK2(:,:,:) = UNDEF
    MOMY_RK2(:,:,:) = UNDEF
    RHOT_RK2(:,:,:) = UNDEF

    DENS_RK3(:,:,:) = UNDEF
    MOMZ_RK3(:,:,:) = UNDEF
    MOMX_RK3(:,:,:) = UNDEF
    MOMY_RK3(:,:,:) = UNDEF
    RHOT_RK3(:,:,:) = UNDEF

    mflx_hi_RK(:,:,:,:,:) = UNDEF
    tflx_hi_RK(:,:,:,:,:) = UNDEF
#endif

#ifdef QUICKDEBUG
    mflx_hi(   1:KS-1,:,:,:) = UNDEF
    mflx_hi(KE+1:KA  ,:,:,:) = UNDEF
#endif

#ifdef _OPENACC
    !$acc parallel loop async collapse(3) default(present)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       DENS0(k,i,j) = DENS(k,i,j)
       MOMZ0(k,i,j) = MOMZ(k,i,j)
       MOMX0(k,i,j) = MOMX(k,i,j)
       MOMY0(k,i,j) = MOMY(k,i,j)
       RHOT0(k,i,j) = RHOT(k,i,j)
    enddo
    enddo
    enddo
#else
    !$omp parallel

    !OCL ZFILL
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
       do i = 1, IA
          do k = 1, KA
             DENS0(k,i,j) = DENS(k,i,j)
          enddo
       enddo
    enddo
    !$omp end do nowait

    !OCL ZFILL
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
       do i = 1, IA
          do k = 1, KA
             MOMZ0(k,i,j) = MOMZ(k,i,j)
          enddo
       enddo
    enddo
    !$omp end do nowait

    !OCL ZFILL
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
       do i = 1, IA
          do k = 1, KA
             MOMX0(k,i,j) = MOMX(k,i,j)
          enddo
       enddo
    enddo
    !$omp end do nowait

    !OCL ZFILL
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
       do i = 1, IA
          do k = 1, KA
             MOMY0(k,i,j) = MOMY(k,i,j)
          enddo
       enddo
    enddo
    !$omp end do nowait

    !OCL ZFILL
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
       do i = 1, IA
          do k = 1, KA
             RHOT0(k,i,j) = RHOT(k,i,j)
          enddo
       enddo
    enddo
    !$omp end do nowait

    !$omp end parallel
#endif

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    call PROF_rapend  ("DYN_RK4_Prep",3)

    !------------------------------------------------------------------------
    ! Start RK
    !------------------------------------------------------------------------

    !##### RK1 : PROG0,PROG->PROG_RK1 #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt / 2.0_RP

    call ATMOS_DYN_tstep_short_fvm_heve_comp_comm( DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, & ! [OUT]
                          mflx_hi_RK(:,:,:,:,1), tflx_hi_RK(:,:,:,:,1),     & ! [INOUT,OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          DPRES0, CVtot, CORIOLI,                  & ! [IN]
                          num_diff, wdamp_coef, divdmp_coef, DDIV, & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_pres, REF_dens,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,   & ! [IN]
                          dtrk,                                    &
                          I_COMM_DENS, I_COMM_MOMZ,                 &
                          I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT  )

    call PROF_rapend  ("DYN_RK4",3)

    unpack = .false.

#ifdef _OPENACC
    call COMM_wait_multi( I_COMM5, DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, FILL_BND=.false., recv_dir=dir5 )
#else
    call COMM_wait ( DENS_RK1(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens, unpack=unpack )
    call COMM_wait ( MOMZ_RK1(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz, unpack=unpack )
    call COMM_wait ( MOMX_RK1(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx, unpack=unpack )
    call COMM_wait ( MOMY_RK1(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy, unpack=unpack )
    call COMM_wait ( RHOT_RK1(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot, unpack=unpack )

    if( .not. unpack ) then

       !$omp parallel
       call COMM_unpack ( DENS_RK1(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens )
       call COMM_unpack ( MOMZ_RK1(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz )
       call COMM_unpack ( MOMX_RK1(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx )
       call COMM_unpack ( MOMY_RK1(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy )
       call COMM_unpack ( RHOT_RK1(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot )
       !$omp end parallel

    endif
#endif

    !##### RK2 : PROG0,PROG_RK1->PROG_RK2 #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt / 2.0_RP

    call ATMOS_DYN_tstep_short_fvm_heve_comp_comm( DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, & ! [OUT]
                          mflx_hi_RK(:,:,:,:,2), tflx_hi_RK(:,:,:,:,2),     & ! [INOUT,OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK1, MOMZ_RK1, MOMX_RK1, MOMY_RK1, RHOT_RK1, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          DPRES0, CVtot, CORIOLI,                  & ! [IN]
                          num_diff, wdamp_coef, divdmp_coef, DDIV, & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_pres, REF_dens,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,   & ! [IN]
                          dtrk,                                    & ! [IN]
                          I_COMM_DENS, I_COMM_MOMZ,                 &
                          I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT )

    call PROF_rapend  ("DYN_RK4",3)

#ifdef _OPENACC
    call COMM_wait_multi( I_COMM5, DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, FILL_BND=.false., recv_dir=dir5 )
#else
    call COMM_wait ( DENS_RK2(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens, unpack=unpack )
    call COMM_wait ( MOMZ_RK2(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz, unpack=unpack )
    call COMM_wait ( MOMX_RK2(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx, unpack=unpack )
    call COMM_wait ( MOMY_RK2(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy, unpack=unpack )
    call COMM_wait ( RHOT_RK2(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot, unpack=unpack )

    if( .not. unpack ) then

       !$omp parallel
       call COMM_unpack ( DENS_RK2(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens )
       call COMM_unpack ( MOMZ_RK2(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz )
       call COMM_unpack ( MOMX_RK2(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx )
       call COMM_unpack ( MOMY_RK2(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy )
       call COMM_unpack ( RHOT_RK2(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot )
       !$omp end parallel

    endif
#endif

    !##### RK3 : PROG0,PROG_RK2->PROG_RK3 #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt

    call ATMOS_DYN_tstep_short_fvm_heve_comp_comm( DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [OUT]
                          mflx_hi_RK(:,:,:,:,3), tflx_hi_RK(:,:,:,:,3),     & ! [INOUT,OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK2, MOMZ_RK2, MOMX_RK2, MOMY_RK2, RHOT_RK2, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          DPRES0, CVtot, CORIOLI,                  & ! [IN]
                          num_diff, wdamp_coef, divdmp_coef, DDIV, & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_pres, REF_dens,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,   & ! [IN]
                          dtrk,                                    &
                          I_COMM_DENS, I_COMM_MOMZ,                 &
                          I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT )

    call PROF_rapend  ("DYN_RK4",3)

#ifdef _OPENACC
    call COMM_wait_multi( I_COMM5, DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, FILL_BND=.false., recv_dir=dir5 )
#else
    call COMM_wait ( DENS_RK3(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens, unpack=unpack )
    call COMM_wait ( MOMZ_RK3(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz, unpack=unpack )
    call COMM_wait ( MOMX_RK3(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx, unpack=unpack )
    call COMM_wait ( MOMY_RK3(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy, unpack=unpack )
    call COMM_wait ( RHOT_RK3(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot, unpack=unpack )

    if( .not. unpack ) then

       !$omp parallel
       call COMM_unpack ( DENS_RK3(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens )
       call COMM_unpack ( MOMZ_RK3(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz )
       call COMM_unpack ( MOMX_RK3(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx )
       call COMM_unpack ( MOMY_RK3(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy )
       call COMM_unpack ( RHOT_RK3(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot )
       !$omp end parallel

    endif
#endif


    !##### RK4 : PROG0,PROG_RK3->PROG #####

    call PROF_rapstart("DYN_RK4",3)

    dtrk = dt

    if( .not. last ) then

    call ATMOS_DYN_tstep_short_fvm_heve_comp_comm( DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! [OUT]
                          mflx_hi,  tflx_hi,                                & ! [INOUT,OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          DPRES0, CVtot, CORIOLI,                  & ! [IN]
                          num_diff, wdamp_coef, divdmp_coef, DDIV, & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_pres, REF_dens,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,   & ! [IN]
                          dtrk,                                     & ! [IN]
                          I_COMM_DENS, I_COMM_MOMZ,                         &
                          I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT             )


#ifdef _OPENACC
    call COMM_wait_multi( I_COMM5, DENS, MOMZ, MOMX, MOMY, RHOT, FILL_BND=.false., recv_dir=dir5 )
#else
    call COMM_wait ( DENS(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens, unpack=unpack )
    call COMM_wait ( MOMZ(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz, unpack=unpack )
    call COMM_wait ( MOMX(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx, unpack=unpack )
    call COMM_wait ( MOMY(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy, unpack=unpack )
    call COMM_wait ( RHOT(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot, unpack=unpack )

    if( .not. unpack ) then

       !$omp parallel
       call COMM_unpack ( DENS(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens )
       call COMM_unpack ( MOMZ(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz )
       call COMM_unpack ( MOMX(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx )
       call COMM_unpack ( MOMY(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy )
       call COMM_unpack ( RHOT(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot )
       !$omp end parallel

    endif
#endif


    else

    call ATMOS_DYN_tstep_short_fvm_heve_comp( DENS,     MOMZ,     MOMX,     MOMY,     RHOT,     & ! [OUT]
                          mflx_hi,  tflx_hi,                                & ! [INOUT,OUT]
                          DENS0,    MOMZ0,    MOMX0,    MOMY0,    RHOT0,    & ! [IN]
                          DENS_RK3, MOMZ_RK3, MOMX_RK3, MOMY_RK3, RHOT_RK3, & ! [IN]
                          DENS_t,   MOMZ_t,   MOMX_t,   MOMY_t,   RHOT_t,   & ! [IN]
                          DPRES0, CVtot, CORIOLI,                  & ! [IN]
                          num_diff, wdamp_coef, divdmp_coef, DDIV, & ! [IN]
                          CDZ, FDZ, FDX, FDY,                               & ! [IN]
                          RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,               & ! [IN]
                          PHI, GSQRT, J13G, J23G, J33G, MAPF,               & ! [IN]
                          REF_pres, REF_dens,                               & ! [IN]
                          BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,   & ! [IN]
                          dtrk                                      )

    endif


#ifdef _OPENACC
    !$acc parallel loop async collapse(3) default(present)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       DENS(k,i,j) = ( DENS_RK1(k,i,j) * 2.0_RP &
                     + DENS_RK2(k,i,j) * 4.0_RP &
                     + DENS_RK3(k,i,j) * 2.0_RP &
                     + DENS    (k,i,j)          &
                     - DENS0   (k,i,j) * 3.0_RP ) / 6.0_RP

       RHOT(k,i,j) = ( RHOT_RK1(k,i,j) * 2.0_RP &
                     + RHOT_RK2(k,i,j) * 4.0_RP &
                     + RHOT_RK3(k,i,j) * 2.0_RP &
                     + RHOT    (k,i,j)          &
                     - RHOT0   (k,i,j) * 3.0_RP ) / 6.0_RP

       mflx_hi(k,i,j,1) = ( MOMZ0(k,i,j) &
                          + MOMZ_RK1(k,i,j) * 2.0_RP &
                          + MOMZ_RK2(k,i,j) * 2.0_RP &
                          + MOMZ_RK3(k,i,j) ) / 6.0_RP

       MOMZ(k,i,j) = ( MOMZ_RK1(k,i,j) * 2.0_RP &
                     + MOMZ_RK2(k,i,j) * 4.0_RP &
                     + MOMZ_RK3(k,i,j) * 2.0_RP &
                     + MOMZ    (k,i,j)          &
                     - MOMZ0   (k,i,j) * 3.0_RP ) / 6.0_RP

       mflx_hi(k,i,j,2) = ( MOMX0(k,i,j) &
                          + MOMX_RK1(k,i,j) * 2.0_RP &
                          + MOMX_RK2(k,i,j) * 2.0_RP &
                          + MOMX_RK3(k,i,j) ) / 6.0_RP

       MOMX(k,i,j) = ( MOMX_RK1(k,i,j) * 2.0_RP &
                     + MOMX_RK2(k,i,j) * 4.0_RP &
                     + MOMX_RK3(k,i,j) * 2.0_RP &
                     + MOMX    (k,i,j)          &
                     - MOMX0   (k,i,j) * 3.0_RP ) / 6.0_RP

       mflx_hi(k,i,j,3) = ( MOMY0(k,i,j) &
                          + MOMY_RK1(k,i,j) * 2.0_RP &
                          + MOMY_RK2(k,i,j) * 2.0_RP &
                          + MOMY_RK3(k,i,j) ) / 6.0_RP

       MOMY(k,i,j) = ( MOMY_RK1(k,i,j) * 2.0_RP &
                     + MOMY_RK2(k,i,j) * 4.0_RP &
                     + MOMY_RK3(k,i,j) * 2.0_RP &
                     + MOMY    (k,i,j)          &
                     - MOMY0   (k,i,j) * 3.0_RP ) / 6.0_RP

       if ( k >= KS .and. k <= KE .and. i >= IS .and. i <= IE .and. j >= JS .and. j <= JE ) then
          tflx_hi(k,i,j,1) = ( tflx_hi_RK(k,i,j,1,1) &
                             + tflx_hi_RK(k,i,j,1,2) * 2.0_RP &
                             + tflx_hi_RK(k,i,j,1,3) * 2.0_RP &
                             + tflx_hi   (k,i,j,1  ) ) / 6.0_RP
          tflx_hi(k,i,j,2) = ( tflx_hi_RK(k,i,j,2,1) &
                             + tflx_hi_RK(k,i,j,2,2) * 2.0_RP &
                             + tflx_hi_RK(k,i,j,2,3) * 2.0_RP &
                             + tflx_hi   (k,i,j,2  ) ) / 6.0_RP
          tflx_hi(k,i,j,3) = ( tflx_hi_RK(k,i,j,3,1) &
                             + tflx_hi_RK(k,i,j,3,2) * 2.0_RP &
                             + tflx_hi_RK(k,i,j,3,3) * 2.0_RP &
                             + tflx_hi   (k,i,j,3  ) ) / 6.0_RP
       endif
    enddo
    enddo
    enddo
#else
    !$omp parallel private(i,j,k)

    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       DENS(k,i,j) = ( DENS_RK1(k,i,j) * 2.0_RP &
                     + DENS_RK2(k,i,j) * 4.0_RP &
                     + DENS_RK3(k,i,j) * 2.0_RP &
                     + DENS    (k,i,j)          &
                     - DENS0   (k,i,j) * 3.0_RP ) / 6.0_RP

       RHOT(k,i,j) = ( RHOT_RK1(k,i,j) * 2.0_RP &
                     + RHOT_RK2(k,i,j) * 4.0_RP &
                     + RHOT_RK3(k,i,j) * 2.0_RP &
                     + RHOT    (k,i,j)          &
                     - RHOT0   (k,i,j) * 3.0_RP ) / 6.0_RP

    enddo
    enddo
    enddo
    !$omp end do nowait
    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       mflx_hi(k,i,j,1) = ( MOMZ0(k,i,j) &
                          + MOMZ_RK1(k,i,j) * 2.0_RP &
                          + MOMZ_RK2(k,i,j) * 2.0_RP &
                          + MOMZ_RK3(k,i,j) ) / 6.0_RP

       MOMZ(k,i,j) = ( MOMZ_RK1(k,i,j) * 2.0_RP &
                     + MOMZ_RK2(k,i,j) * 4.0_RP &
                     + MOMZ_RK3(k,i,j) * 2.0_RP &
                     + MOMZ    (k,i,j)          &
                     - MOMZ0   (k,i,j) * 3.0_RP ) / 6.0_RP

    enddo
    enddo
    enddo
    !$omp end do nowait

    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       mflx_hi(k,i,j,2) = ( MOMX0(k,i,j) &
                          + MOMX_RK1(k,i,j) * 2.0_RP &
                          + MOMX_RK2(k,i,j) * 2.0_RP &
                          + MOMX_RK3(k,i,j) ) / 6.0_RP

       MOMX(k,i,j) = ( MOMX_RK1(k,i,j) * 2.0_RP &
                     + MOMX_RK2(k,i,j) * 4.0_RP &
                     + MOMX_RK3(k,i,j) * 2.0_RP &
                     + MOMX    (k,i,j)          &
                     - MOMX0   (k,i,j) * 3.0_RP ) / 6.0_RP
    enddo
    enddo
    enddo
    !$omp end do nowait

    !$omp do collapse(2) OMP_SCHEDULE_
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       mflx_hi(k,i,j,3) = ( MOMY0(k,i,j) &
                          + MOMY_RK1(k,i,j) * 2.0_RP &
                          + MOMY_RK2(k,i,j) * 2.0_RP &
                          + MOMY_RK3(k,i,j) ) / 6.0_RP

       MOMY(k,i,j) = ( MOMY_RK1(k,i,j) * 2.0_RP &
                     + MOMY_RK2(k,i,j) * 4.0_RP &
                     + MOMY_RK3(k,i,j) * 2.0_RP &
                     + MOMY    (k,i,j)          &
                     - MOMY0   (k,i,j) * 3.0_RP ) / 6.0_RP
    enddo
    enddo
    enddo
    !$omp end do nowait

    !$omp do collapse(2) OMP_SCHEDULE_
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE

       tflx_hi(k,i,j,1) = ( tflx_hi_RK(k,i,j,1,1) &
                          + tflx_hi_RK(k,i,j,1,2) * 2.0_RP &
                          + tflx_hi_RK(k,i,j,1,3) * 2.0_RP &
                          + tflx_hi   (k,i,j,1  ) ) / 6.0_RP


       tflx_hi(k,i,j,2) = ( tflx_hi_RK(k,i,j,2,1) &
                          + tflx_hi_RK(k,i,j,2,2) * 2.0_RP &
                          + tflx_hi_RK(k,i,j,2,3) * 2.0_RP &
                          + tflx_hi   (k,i,j,2  ) ) / 6.0_RP


       tflx_hi(k,i,j,3) = ( tflx_hi_RK(k,i,j,3,1) &
                          + tflx_hi_RK(k,i,j,3,2) * 2.0_RP &
                          + tflx_hi_RK(k,i,j,3,3) * 2.0_RP &
                          + tflx_hi   (k,i,j,3  ) ) / 6.0_RP

    enddo
    enddo
    enddo
    !$omp end do nowait

    !$omp end parallel
#endif

    call PROF_rapend  ("DYN_RK4",3)

    !$acc end data

    return
  end subroutine ATMOS_DYN_tinteg_short_rk4

end module scale_atmos_dyn_tinteg_short_rk4
