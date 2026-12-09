!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics RK
!!
!! @par Description
!!          HEVE FVM scheme for Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_short_fvm_heve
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
  use scale_prc
#ifdef SCALE_CUDA
  use iso_c_binding, only: c_intptr_t
#endif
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
  public :: ATMOS_DYN_Tstep_short_fvm_heve_regist
  public :: ATMOS_DYN_Tstep_short_fvm_heve_setup
  public :: ATMOS_DYN_Tstep_short_fvm_heve
  public :: ATMOS_DYN_Tstep_short_fvm_heve_comp
  public :: ATMOS_DYN_Tstep_short_fvm_heve_comp_comm
  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
#if 1
#define F2H(k,p,idx) (CDZ(k+p-1)/(CDZ(k)+CDZ(k+1)))
#else
#define F2H(k,p,idx) 0.5_RP
#endif

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer, parameter :: VA_FVM_HEVE = 0
  logical :: dir_dens(26)
  logical :: dir_momz(26)
  logical :: dir_momx(26)
  logical :: dir_momy(26)
  logical :: dir_rhot(26)

  ! one stage of ATMOS_DYN_Tstep_short_fvm_heve_comp_comm in CUDA C++ (scale_atmos_dyn_tstep_short_fvm_heve_cuda.cu);
  ! the switches are items of PARAM_ATMOS_DYN (read by mod_atmos_dyn_driver)
#ifdef SCALE_CUDA
  logical, public :: ATMOS_DYN_use_cuda = .true.      !< use the CUDA version (UD5, walls at the bottom and the top, not TwoD)
#else
  logical, public :: ATMOS_DYN_use_cuda = .false.
#endif
  logical, public :: ATMOS_DYN_check_cuda = .false.   !< compute every stage with both versions and log the differences
  logical, public :: ATMOS_DYN_overlap_cuda = .true.  !< with other processes: compute the strips the halo exchange sends
                                                      !< first, start the exchange, then compute the inside while it runs
  logical :: cuda_ready = .false.
  logical :: cuda_split = .false.  !< ATMOS_DYN_overlap_cuda in use (some neighbour is another process)
  integer :: cuda_ncheck = 0

  ! the RK4 stages (comp_comm, comp) compute the Coriolis force only if the parameter is not zero everywhere; the
  ! parameter is fixed during the run, so this is checked once (per run: the setup clears cor_set)
  logical :: cor_set = .false. !< cor_on is set
  logical :: cor_on            !< the Coriolis parameter is not zero somewhere
#ifdef SCALE_CUDA
  integer(c_intptr_t) :: cuda_stream  !< the OpenACC queue (see COMM_setup)
  real(RP), allocatable :: chk_DENS(:,:,:), chk_MOMZ(:,:,:), chk_MOMX(:,:,:), chk_MOMY(:,:,:)
  real(RP), allocatable :: chk_RHOT(:,:,:), chk_tflx(:,:,:,:)

  interface
     subroutine atmos_dyn_heve_stage_cuda( &
          KA, KS, KE, IA, IS, IE, JA, JS, JE, IEH, JEH, dtrk, J33G, GRAV, stream, part, &
          DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx,                    &
          DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, DENS, MOMZ, MOMX, MOMY, RHOT,      &
          DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, DPRES0, RT2P, wdamp_coef,     &
          CDZ, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, REF_dens, REF_rhot,                &
          lcd, ldiv, divdmp_coef, CORIOLI, DDIV, FDZ, FDX, FDY ) bind(C)
       use iso_c_binding, only: c_int, c_double, c_intptr_t
       integer(c_int),      value :: KA, KS, KE, IA, IS, IE, JA, JS, JE, IEH, JEH
       real(c_double),      value :: dtrk, J33G, GRAV
       integer(c_intptr_t), value :: stream
       integer(c_int),      value :: part
       real(c_double)             :: DENS_RK(*), MOMZ_RK(*), MOMX_RK(*), MOMY_RK(*), RHOT_RK(*), tflx(*)
       real(c_double), intent(in) :: DENS0(*), MOMZ0(*), MOMX0(*), MOMY0(*), RHOT0(*)
       real(c_double), intent(in) :: DENS(*), MOMZ(*), MOMX(*), MOMY(*), RHOT(*)
       real(c_double), intent(in) :: DENS_t(*), MOMZ_t(*), MOMX_t(*), MOMY_t(*), RHOT_t(*)
       real(c_double), intent(in) :: DPRES0(*), RT2P(*), wdamp_coef(*)
       real(c_double), intent(in) :: CDZ(*), RCDZ(*), RCDX(*), RCDY(*), RFDZ(*), RFDX(*), RFDY(*)
       real(c_double), intent(in) :: REF_dens(*), REF_rhot(*)
       integer(c_int),      value :: lcd, ldiv
       real(c_double),      value :: divdmp_coef
       real(c_double), intent(in) :: CORIOLI(*), DDIV(*), FDZ(*), FDX(*), FDY(*)
     end subroutine atmos_dyn_heve_stage_cuda
  end interface
#endif
  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Register
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_regist( &
       ATMOS_DYN_TYPE, &
       VA_out,         &
       VAR_NAME,       &
       VAR_DESC,       &
       VAR_UNIT        )
    use scale_prc, only: &
       PRC_abort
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
    implicit none

    character(len=*),       intent(in)  :: ATMOS_DYN_TYPE
    integer,                intent(out) :: VA_out         !< number of prognostic variables
    character(len=H_SHORT), intent(out) :: VAR_NAME(:)    !< name   of the variables
    character(len=H_MID),   intent(out) :: VAR_DESC(:)    !< desc.  of the variables
    character(len=H_SHORT), intent(out) :: VAR_UNIT(:)    !< unit   of the variables
    !---------------------------------------------------------------------------

    if ( ATMOS_DYN_TYPE /= 'FVM-HEVE' .AND. ATMOS_DYN_TYPE /= 'HEVE' ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_regist",*) 'ATMOS_DYN_TYPE is not FVM-HEVE. Check!'
       call PRC_abort
    endif

    VA_out      = VA_FVM_HEVE
    VAR_NAME(:) = ""
    VAR_DESC(:) = ""
    VAR_UNIT(:) = ""

    LOG_NEWLINE
    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_heve_regist",*) 'Register additional prognostic variables (HEVE)'
    if ( VA_out < 1 ) then
       LOG_INFO_CONT(*) '=> nothing.'
    endif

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


    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_regist

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_setup
    implicit none
    !---------------------------------------------------------------------------

    cor_set = .false.

#ifndef SCALE_CUDA
    if ( ATMOS_DYN_use_cuda .or. ATMOS_DYN_check_cuda ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_setup",*) 'ATMOS_DYN_use_cuda and ATMOS_DYN_check_cuda need the CUDA build ', &
                                                            '(SCALE_ENABLE_CUDA=T)'
       call PRC_abort
    endif
#endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_setup

#ifdef SCALE_CUDA
  !-----------------------------------------------------------------------------
  !> Checks of the configuration on the first call of the CUDA version
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda_init( BND_D, BND_U, TwoD )
    use openacc, only: &
       acc_get_cuda_stream, &
       acc_async_noval
    use scale_prc_cartesC, only: &
       PRC_NUM_X, &
       PRC_NUM_Y
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxZ_XYW
    use scale_atmos_dyn_fvm_flux_ud5, only: &
       ATMOS_DYN_FVM_fluxZ_XYW_ud5
    implicit none
    logical, intent(in) :: BND_D, BND_U, TwoD
    !---------------------------------------------------------------------------

    if ( .not. associated( ATMOS_DYN_FVM_fluxZ_XYW, ATMOS_DYN_FVM_fluxZ_XYW_ud5 ) ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_cuda_init",*) 'the CUDA version needs ATMOS_DYN_FVM_FLUX_TYPE = "UD5"; ', &
                                                                'set ATMOS_DYN_use_cuda = .false. and ', &
                                                                'ATMOS_DYN_check_cuda = .false. in PARAM_ATMOS_DYN'
       call PRC_abort
    endif
    if ( .not. ( BND_D .and. BND_U ) .or. TwoD ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_cuda_init",*) 'the CUDA version needs walls at the bottom and the top ', &
                                                                'and no TwoD; set ATMOS_DYN_use_cuda = .false. and ', &
                                                                'ATMOS_DYN_check_cuda = .false. in PARAM_ATMOS_DYN'
       call PRC_abort
    endif
    if ( RP /= 8 ) then
       LOG_ERROR("ATMOS_DYN_Tstep_short_fvm_heve_cuda_init",*) 'the CUDA version needs double precision'
       call PRC_abort
    endif
    cuda_stream = acc_get_cuda_stream( acc_async_noval )
    cuda_split = ATMOS_DYN_overlap_cuda .and. ( PRC_NUM_X > 1 .or. PRC_NUM_Y > 1 ) &
                 .and. IE - IS + 1 > 2 * ( IS - 1 ) .and. JE - JS + 1 > 2 * ( JS - 1 )

    if ( ATMOS_DYN_check_cuda ) then
       allocate( chk_DENS(KA,IA,JA), chk_MOMZ(KA,IA,JA), chk_MOMX(KA,IA,JA), chk_MOMY(KA,IA,JA) )
       allocate( chk_RHOT(KA,IA,JA), chk_tflx(KA,IA,JA,3) )
       !$acc enter data create(chk_DENS, chk_MOMZ, chk_MOMX, chk_MOMY, chk_RHOT, chk_tflx)
    endif

    LOG_INFO("ATMOS_DYN_Tstep_short_fvm_heve_cuda_init",*) 'CUDA version of the HEVE short step: use, check = ', &
                                                           ATMOS_DYN_use_cuda, ATMOS_DYN_check_cuda, ', strips first (overlap) = ', cuda_split
    cuda_ready = .true.

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda_init

  !-----------------------------------------------------------------------------
  !> One stage in CUDA C++ (launched on the OpenACC queue, no wait)
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,            &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,             &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,           &
       DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
       CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
       J33G, REF_dens, REF_rhot, dtrk, part                  )
    use scale_const, only: &
       GRAV => CONST_GRAV
    implicit none
    real(RP), intent(out) :: DENS_RK(KA,IA,JA), MOMZ_RK(KA,IA,JA), MOMX_RK(KA,IA,JA), MOMY_RK(KA,IA,JA)
    real(RP), intent(out) :: RHOT_RK(KA,IA,JA), tflx_hi(KA,IA,JA,3)
    real(RP), intent(in)  :: DENS0(KA,IA,JA), MOMZ0(KA,IA,JA), MOMX0(KA,IA,JA), MOMY0(KA,IA,JA), RHOT0(KA,IA,JA)
    real(RP), intent(in)  :: DENS (KA,IA,JA), MOMZ (KA,IA,JA), MOMX (KA,IA,JA), MOMY (KA,IA,JA), RHOT (KA,IA,JA)
    real(RP), intent(in)  :: DENS_t(KA,IA,JA), MOMZ_t(KA,IA,JA), MOMX_t(KA,IA,JA), MOMY_t(KA,IA,JA), RHOT_t(KA,IA,JA)
    real(RP), intent(in)  :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), wdamp_coef(KA)
    real(RP), intent(in)  :: CORIOLI(IA,JA), divdmp_coef, DDIV(KA,IA,JA)
    real(RP), intent(in)  :: CDZ(KA), FDZ(KA-1), FDX(IA-1), FDY(JA-1)
    real(RP), intent(in)  :: RCDZ(KA), RCDX(IA), RCDY(JA), RFDZ(KA-1), RFDX(IA-1), RFDY(JA-1)
    real(RP), intent(in)  :: J33G
    real(RP), intent(in)  :: REF_dens(KA,IA,JA), REF_rhot(KA,IA,JA)
    real(RP), intent(in)  :: dtrk
    integer,  intent(in)  :: part     !< 0: all points, 1: the strips along the lateral faces, 2: the inside

    logical :: ldiv, lcd
    !---------------------------------------------------------------------------

    ldiv = ( divdmp_coef > 0.0_RP )
    lcd  = ( cor_on .or. ldiv )

    !$acc host_data use_device(DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
    !$acc     DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, DENS, MOMZ, MOMX, MOMY, RHOT, &
    !$acc     DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, DPRES0, RT2P, wdamp_coef, &
    !$acc     CDZ, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, REF_dens, REF_rhot, &
    !$acc     CORIOLI, DDIV, FDZ, FDX, FDY)
    call atmos_dyn_heve_stage_cuda( KA, KS, KE, IA, IS, IE, JA, JS, JE, IEH, JEH, dtrk, J33G, GRAV, cuda_stream, &
                                    part,                                                                      &
                                    DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi,                      &
                                    DENS0, MOMZ0, MOMX0, MOMY0, RHOT0, DENS, MOMZ, MOMX, MOMY, RHOT,           &
                                    DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, DPRES0, RT2P, wdamp_coef,          &
                                    CDZ, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, REF_dens, REF_rhot,               &
                                    merge( 1, 0, lcd ), merge( 1, 0, ldiv ), divdmp_coef,                      &
                                    CORIOLI, DDIV, FDZ, FDX, FDY                                               )
    !$acc end host_data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda

  !-----------------------------------------------------------------------------
  !> ATMOS_DYN_check_cuda: compute the stage again with the CUDA version and log the largest differences
  !> to the OpenACC version (relative to the largest value of each field over the inner domain)
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda_compare( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,            &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,             &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,           &
       DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
       CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
       J33G, REF_dens, REF_rhot, dtrk                        )
    implicit none
    real(RP), intent(in) :: DENS_RK(KA,IA,JA), MOMZ_RK(KA,IA,JA), MOMX_RK(KA,IA,JA), MOMY_RK(KA,IA,JA)
    real(RP), intent(in) :: RHOT_RK(KA,IA,JA), tflx_hi(KA,IA,JA,3)
    real(RP), intent(in) :: DENS0(KA,IA,JA), MOMZ0(KA,IA,JA), MOMX0(KA,IA,JA), MOMY0(KA,IA,JA), RHOT0(KA,IA,JA)
    real(RP), intent(in) :: DENS (KA,IA,JA), MOMZ (KA,IA,JA), MOMX (KA,IA,JA), MOMY (KA,IA,JA), RHOT (KA,IA,JA)
    real(RP), intent(in) :: DENS_t(KA,IA,JA), MOMZ_t(KA,IA,JA), MOMX_t(KA,IA,JA), MOMY_t(KA,IA,JA), RHOT_t(KA,IA,JA)
    real(RP), intent(in) :: DPRES0(KA,IA,JA), RT2P(KA,IA,JA), wdamp_coef(KA)
    real(RP), intent(in) :: CORIOLI(IA,JA), divdmp_coef, DDIV(KA,IA,JA)
    real(RP), intent(in) :: CDZ(KA), FDZ(KA-1), FDX(IA-1), FDY(JA-1)
    real(RP), intent(in) :: RCDZ(KA), RCDX(IA), RCDY(JA), RFDZ(KA-1), RFDX(IA-1), RFDY(JA-1)
    real(RP), intent(in) :: J33G
    real(RP), intent(in) :: REF_dens(KA,IA,JA), REF_rhot(KA,IA,JA)
    real(RP), intent(in) :: dtrk

    real(RP) :: d1, d2, d3, d4, d5, d6, d7, d8
    real(RP) :: a1, a2, a3, a4, a5, a6, a7, a8
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    call ATMOS_DYN_Tstep_short_fvm_heve_cuda( chk_DENS, chk_MOMZ, chk_MOMX, chk_MOMY, chk_RHOT, chk_tflx, &
                                              DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,                        &
                                              DENS, MOMZ, MOMX, MOMY, RHOT,                             &
                                              DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,                   &
                                              DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
                                              CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
                                              J33G, REF_dens, REF_rhot, dtrk, 0                         )

    d1 = 0.0_RP; d2 = 0.0_RP; d3 = 0.0_RP; d4 = 0.0_RP; d5 = 0.0_RP; d6 = 0.0_RP; d7 = 0.0_RP; d8 = 0.0_RP
    a1 = 0.0_RP; a2 = 0.0_RP; a3 = 0.0_RP; a4 = 0.0_RP; a5 = 0.0_RP; a6 = 0.0_RP; a7 = 0.0_RP; a8 = 0.0_RP
    !$acc parallel loop collapse(3) default(present) &
    !$acc reduction(max:d1,d2,d3,d4,d5,d6,d7,d8,a1,a2,a3,a4,a5,a6,a7,a8)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       d1 = max( d1, abs( chk_DENS(k,i,j) - DENS_RK(k,i,j) ) ); a1 = max( a1, abs( DENS_RK(k,i,j) ) )
       d2 = max( d2, abs( chk_MOMZ(k,i,j) - MOMZ_RK(k,i,j) ) ); a2 = max( a2, abs( MOMZ_RK(k,i,j) ) )
       if ( i <= IEH ) then
          d3 = max( d3, abs( chk_MOMX(k,i,j) - MOMX_RK(k,i,j) ) ); a3 = max( a3, abs( MOMX_RK(k,i,j) ) )
       endif
       if ( j <= JEH ) then
          d4 = max( d4, abs( chk_MOMY(k,i,j) - MOMY_RK(k,i,j) ) ); a4 = max( a4, abs( MOMY_RK(k,i,j) ) )
       endif
       d5 = max( d5, abs( chk_RHOT(k,i,j) - RHOT_RK(k,i,j) ) ); a5 = max( a5, abs( RHOT_RK(k,i,j) ) )
       d6 = max( d6, abs( chk_tflx(k,i,j,1) - tflx_hi(k,i,j,1) ) ); a6 = max( a6, abs( tflx_hi(k,i,j,1) ) )
       d7 = max( d7, abs( chk_tflx(k,i,j,2) - tflx_hi(k,i,j,2) ) ); a7 = max( a7, abs( tflx_hi(k,i,j,2) ) )
       d8 = max( d8, abs( chk_tflx(k,i,j,3) - tflx_hi(k,i,j,3) ) ); a8 = max( a8, abs( tflx_hi(k,i,j,3) ) )
    enddo
    enddo
    enddo

    cuda_ncheck = cuda_ncheck + 1
    if ( cuda_ncheck <= 12 .or. mod(cuda_ncheck, 400) == 0 ) then
       LOG_INFO("ATMOS_DYN_Tstep_short_fvm_heve_cuda_compare",'(a,i8,a,8es10.2)') 'call', cuda_ncheck, &
          ' max|CUDA-OpenACC|/max|OpenACC| DENS MOMZ MOMX MOMY RHOT tflx(z,x,y):', &
          d1 / max(a1, tiny(a1)), d2 / max(a2, tiny(a2)), d3 / max(a3, tiny(a3)), d4 / max(a4, tiny(a4)), &
          d5 / max(a5, tiny(a5)), d6 / max(a6, tiny(a6)), d7 / max(a7, tiny(a7)), d8 / max(a8, tiny(a8))
    endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_cuda_compare
#endif

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_heve( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK,    &
       PROG_RK,                                        &
       mflx_hi, tflx_hi,                               &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,      &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,       &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,     &
       PROG0, PROG,                                    &
       DPRES0, RT2P, CORIOLI,                          &
       num_diff, wdamp_coef, divdmp_coef, DDIV,        &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T,                  &
       FLAG_FCT_ALONG_STREAM,                          &
       CDZ, FDZ, FDX, FDY,                             &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,             &
       REF_dens, REF_rhot,                             &
       BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD, &
       dtrk, last                                      )
    use scale_atmos_grid_cartesC_index
    use scale_const, only: &
       EPS    => CONST_EPS,   &
       GRAV   => CONST_GRAV,  &
       P00    => CONST_PRE00
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxZ_XYW_ud1, &
       ATMOS_DYN_FVM_fluxX_XYW_ud1, &
       ATMOS_DYN_FVM_fluxY_XYW_ud1, &
       ATMOS_DYN_FVM_fluxZ_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XYZ_ud1
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxZ_XYZ,   &
       ATMOS_DYN_FVM_fluxX_XYZ,   &
       ATMOS_DYN_FVM_fluxY_XYZ,   &
       ATMOS_DYN_FVM_fluxZ_XYW,   &
       ATMOS_DYN_FVM_fluxJ13_XYW, &
       ATMOS_DYN_FVM_fluxJ23_XYW, &
       ATMOS_DYN_FVM_fluxX_XYW,   &
       ATMOS_DYN_FVM_fluxY_XYW,   &
       ATMOS_DYN_FVM_fluxZ_UYZ,   &
       ATMOS_DYN_FVM_fluxJ13_UYZ, &
       ATMOS_DYN_FVM_fluxJ23_UYZ, &
       ATMOS_DYN_FVM_fluxX_UYZ,   &
       ATMOS_DYN_FVM_fluxY_UYZ,   &
       ATMOS_DYN_FVM_fluxZ_XVZ,   &
       ATMOS_DYN_FVM_fluxJ13_XVZ, &
       ATMOS_DYN_FVM_fluxJ23_XVZ, &
       ATMOS_DYN_FVM_fluxX_XVZ,   &
       ATMOS_DYN_FVM_fluxY_XVZ
#ifdef HIST_TEND
    use scale_file_history, only: &
       FILE_HISTORY_in
#endif
    implicit none

    real(RP), intent(out)        :: DENS_RK (KA,IA,JA)    ! prognostic variables
    real(RP), intent(out)        :: MOMZ_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMX_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMY_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: RHOT_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: PROG_RK (KA,IA,JA,VA) !

    real(RP), intent(inout)      :: mflx_hi (KA,IA,JA,3)  ! mass flux
    real(RP), intent(out)        :: tflx_hi (KA,IA,JA,3)  ! internal energy flux

    real(RP), intent(in), target :: DENS0   (KA,IA,JA)    ! prognostic variables at previous dynamical time step
    real(RP), intent(in), target :: MOMZ0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMX0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMY0   (KA,IA,JA)    !
    real(RP), intent(in), target :: RHOT0   (KA,IA,JA)    !
    real(RP), intent(in)         :: PROG0   (KA,IA,JA,VA)

    real(RP), intent(in)         :: DENS    (KA,IA,JA)    ! prognostic variables at previous RK step
    real(RP), intent(in)         :: MOMZ    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY    (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT    (KA,IA,JA)    !
    real(RP), intent(in)         :: PROG    (KA,IA,JA,VA)

    real(RP), intent(in)         :: DENS_t  (KA,IA,JA)    ! tendency
    real(RP), intent(in)         :: MOMZ_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT_t  (KA,IA,JA)    !

    real(RP), intent(in)         :: DPRES0  (KA,IA,JA)
    real(RP), intent(in)         :: RT2P    (KA,IA,JA)
    real(RP), intent(in)         :: CORIOLI (   IA,JA)
    real(RP), intent(in)         :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)         :: wdamp_coef(KA)
    real(RP), intent(in)         :: divdmp_coef
    real(RP), intent(in)         :: DDIV    (KA,IA,JA)

    logical,  intent(in)         :: FLAG_FCT_MOMENTUM
    logical,  intent(in)         :: FLAG_FCT_T
    logical,  intent(in)         :: FLAG_FCT_ALONG_STREAM

    real(RP), intent(in)         :: CDZ (KA)
    real(RP), intent(in)         :: FDZ (KA-1)
    real(RP), intent(in)         :: FDX (IA-1)
    real(RP), intent(in)         :: FDY (JA-1)
    real(RP), intent(in)         :: RCDZ(KA)
    real(RP), intent(in)         :: RCDX(IA)
    real(RP), intent(in)         :: RCDY(JA)
    real(RP), intent(in)         :: RFDZ(KA-1)
    real(RP), intent(in)         :: RFDX(IA-1)
    real(RP), intent(in)         :: RFDY(JA-1)

    real(RP), intent(in)         :: PHI     (KA,IA,JA)   !< geopotential
    real(RP), intent(in)         :: GSQRT   (KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)         :: J13G    (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)         :: J23G    (KA,IA,JA,7) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)         :: J33G                 !< (3,3) element of Jacobian matrix
    real(RP), intent(in)         :: MAPF    (IA,JA,2,4)  !< map factor
    real(RP), intent(in)         :: REF_dens(KA,IA,JA)   !< reference density
    real(RP), intent(in)         :: REF_rhot(KA,IA,JA)

    logical,  intent(in)         :: BND_W
    logical,  intent(in)         :: BND_E
    logical,  intent(in)         :: BND_S
    logical,  intent(in)         :: BND_N
    logical,  intent(in)         :: BND_D
    logical,  intent(in)         :: BND_U
    logical,  intent(in)         :: TwoD

    real(RP), intent(in)         :: dtrk
    logical,  intent(in)         :: last

    ! diagnostic variables
    real(RP) :: VELZ (KA,IA,JA) ! velocity w [m/s]
    real(RP) :: VELX (KA,IA,JA) ! velocity u [m/s]
    real(RP) :: VELY (KA,IA,JA) ! velocity v [m/s]
    real(RP) :: POTT (KA,IA,JA) ! potential temperature [K]
    real(RP) :: DPRES(KA,IA,JA) ! pressure - reference pressure

    real(RP) :: pgf     (KA,IA,JA)  ! pressure gradient force
    real(RP) :: buoy    (KA,IA,JA)  ! buoyancy force
    real(RP) :: cor     (KA,IA,JA)  ! Coriolis force

    ! flux
    real(RP) :: qflx_hi  (KA,IA,JA,3)
    real(RP) :: advch ! horizontal advection
    real(RP) :: advcv ! vertical advection
    real(RP) :: wdamp ! rayleight damping for W
    real(RP) :: div   ! divergence damping
#ifdef HIST_TEND
    real(RP) :: advch_t(KA,IA,JA,5)
    real(RP) :: advcv_t(KA,IA,JA,5)
    real(RP) :: wdmp_t(KA,IA,JA)
    real(RP) :: ddiv_t(KA,IA,JA,3)
    real(RP) :: pg_t(KA,IA,JA,3)
    real(RP) :: cf_t(KA,IA,JA,2)
    logical  :: lhist
#endif

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IFS_OFF, JFS_OFF, KE_OFF
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

#ifdef DEBUG
    VELZ(:,:,:) = UNDEF
    VELX(:,:,:) = UNDEF
    VELY(:,:,:) = UNDEF
    POTT(:,:,:) = UNDEF

    DPRES(:,:,:) = UNDEF

#endif

#if defined DEBUG || defined QUICKDEBUG
    DENS_RK(   1:KS-1,:,:)   = UNDEF
    DENS_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMZ_RK(   1:KS-1,:,:)   = UNDEF
    MOMZ_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMX_RK(   1:KS-1,:,:)   = UNDEF
    MOMX_RK(KE+1:KA  ,:,:)   = UNDEF
    MOMY_RK(   1:KS-1,:,:)   = UNDEF
    MOMY_RK(KE+1:KA  ,:,:)   = UNDEF
    RHOT_RK(   1:KS-1,:,:)   = UNDEF
    RHOT_RK(KE+1:KA  ,:,:)   = UNDEF
    PROG_RK(   1:KS-1,:,:,:) = UNDEF
    PROG_RK(KE+1:KA  ,:,:,:) = UNDEF
#endif

#ifdef HIST_TEND
    advch_t = 0.0_RP
    advcv_t = 0.0_RP
    wdmp_t = 0.0_RP
    ddiv_t = 0.0_RP
    pg_t = 0.0_RP
    cf_t = 0.0_RP

    lhist = last
#endif

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       ! pressure, pott. temp.

       !$omp parallel private(i,j,k,KKS,KKE)

       KKS = KS
       if( BND_D ) KKS = KS
       KKE = KE+1
       if( BND_U ) KKE = KE

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS-1, JJE+1
       do i = max(IIS-1,1), min(IIE+1,IA)
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, DPRES0(k,i,j) )
             call CHECK( __LINE__, RT2P(k,i,j) )
             call CHECK( __LINE__, RHOT(k,i,j) )
             call CHECK( __LINE__, REF_rhot(k,i,j) )
#endif
             DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT(k,i,j) - REF_rhot(k,i,j) )
          enddo
          if( BND_D ) then
             DPRES(KS-1,i,j) = DPRES0(KS-1,i,j) - DENS(KS,i,j) * ( PHI(KS-1,i,j) - PHI(KS+1,i,j) )
          endif
          if( BND_U ) then
             DPRES(KE+1,i,j) = DPRES0(KE+1,i,j) - DENS(KE,i,j) * ( PHI(KE+1,i,j) - PHI(KE-1,i,j) )
          endif
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       KKS = 1
       if( BND_D ) KKS = KS
       KKE = KA
       if( BND_U ) KKE = KE

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS-JHALO, JJE+JHALO
       do i = IIS-IHALO, IIE+IHALO
       do k = KKS, KKE
#ifdef DEBUG
          call CHECK( __LINE__, RHOT(k,i,j) )
          call CHECK( __LINE__, DENS(k,i,j) )
#endif
          POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
       enddo
       enddo
       enddo
       !$omp end do nowait

       !$omp end parallel
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !########################################################################
       ! continuity equation (total rho)
       !########################################################################

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       !$omp parallel private(i,j,k,advcv,advch)

       !-----< high order flux >-----

       ! at (x, y, w)

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, MOMZ(k+1,i,j) )
             call CHECK( __LINE__, MOMZ(k  ,i,j) )
             call CHECK( __LINE__, MOMZ(k-1,i,j) )
             call CHECK( __LINE__, num_diff(k,i,j,I_DENS,ZDIR) )
#endif
             mflx_hi(k,i,j,ZDIR) = MOMZ(k,i,j) &
                                 + num_diff(k,i,j,I_DENS,ZDIR)
          enddo
          enddo
          enddo
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, MOMZ(k+1,i,j) )
             call CHECK( __LINE__, MOMZ(k  ,i,j) )
             call CHECK( __LINE__, MOMZ(k-1,i,j) )
             call CHECK( __LINE__, num_diff(k,i,j,I_DENS,ZDIR) )
#endif
             mflx_hi(k,i,j,ZDIR) = MOMZ(k,i,j) &
                                 + num_diff(k,i,j,I_DENS,ZDIR)
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif
       if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS, JJE
       do i = IIS, IIE
          if( BND_D ) then
             mflx_hi(KS-1,i,j,ZDIR) = 0.0_RP
          endif
          if( BND_U ) then
             mflx_hi(KE  ,i,j,ZDIR) = 0.0_RP
          endif
       enddo
       enddo
       !$omp end do nowait
       endif
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       ! at (u, y, z)

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS-IFS_OFF, min(IIE,IEH)
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMX(k,i+1,j) )
             call CHECK( __LINE__, MOMX(k,i  ,j) )
             call CHECK( __LINE__, MOMX(k,i-1,j) )
             call CHECK( __LINE__, num_diff(k,i,j,I_DENS,XDIR) )
#endif
             mflx_hi(k,i,j,XDIR) = MOMX(k,i,j) + num_diff(k,i,j,I_DENS,XDIR)
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       ! at (x, v, z)

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS-JFS_OFF, min(JJE,JEH)
       do i = IIS  , IIE
       do k = KS, KE
#ifdef DEBUG
          call CHECK( __LINE__, MOMY(k,i,j+1) )
          call CHECK( __LINE__, MOMY(k,i,j  ) )
          call CHECK( __LINE__, MOMY(k,i,j-1) )
          call CHECK( __LINE__, num_diff(k,i,j,I_DENS,YDIR) )
#endif
          mflx_hi(k,i,j,YDIR) = MOMY(k,i,j) + num_diff(k,i,j,I_DENS,YDIR)
       enddo
       enddo
       enddo
       !$omp end do
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !-----< update density >-----

       if ( twoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, DENS0(k,IS,j) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, DENS_t(k,IS,j) )
#endif
             advcv = - ( mflx_hi(k,IS,j,ZDIR)-mflx_hi(k-1,IS,j,  ZDIR) ) * RCDZ(k)
             advch = - ( mflx_hi(k,IS,j,YDIR)-mflx_hi(k  ,IS,j-1,YDIR) ) * RCDY(j)
             DENS_RK(k,IS,j) = DENS0(k,IS,j) &
                             + dtrk * ( ( advcv + advch ) &
                                      + DENS_t(k,IS,j) )
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,IS,j,I_DENS) = advcv
                advch_t(k,IS,j,I_DENS) = advch
             endif
#endif
          enddo
          enddo
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, DENS0(k,i,j) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, mflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, DENS_t(k,i,j) )
#endif
             advcv = - ( mflx_hi(k,i,j,ZDIR)-mflx_hi(k-1,i,  j,  ZDIR) ) * RCDZ(k)
             advch = - ( mflx_hi(k,i,j,XDIR)-mflx_hi(k  ,i-1,j,  XDIR) ) * RCDX(i) &
                     - ( mflx_hi(k,i,j,YDIR)-mflx_hi(k  ,i,  j-1,YDIR) ) * RCDY(j)
             DENS_RK(k,i,j) = DENS0(k,i,j) &
                            + dtrk * ( ( advcv + advch ) &
                                     + DENS_t(k,i,j) )
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,i,j,I_DENS) = advcv
                advch_t(k,i,j,I_DENS) = advch
             endif
#endif
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if

       !$omp end parallel

#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !########################################################################
       ! momentum equation (z)
       !########################################################################

       !-----< high order flux >-----

       ! at (x, y, z)
       ! note than z-index is added by -1
       call ATMOS_DYN_FVM_fluxZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
            MOMZ, MOMZ, DENS, & ! (in)
            GSQRT(:,:,:,I_XYZ), J33G, & ! (in)
            num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
            CDZ, FDZ, dtrk, &
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (u, y, w)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
            MOMX, MOMZ, DENS, & ! (in)
            GSQRT(:,:,:,I_UYW), MAPF(:,:,:,I_UY), & ! (in)
            num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (x, v, w)
       call ATMOS_DYN_FVM_fluxY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
            MOMY, MOMZ, DENS, & ! (in)
            GSQRT(:,:,:,I_XVW), MAPF(:,:,:,I_XV), & ! (in)
            num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)


       !$omp parallel private(i,j,k,advcv,advch,wdamp,div)

       ! pressure gradient force at (x, y, w)

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE-KE_OFF
          pgf(k,i,j) = ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * RFDZ(k) ! [x,y,z]
       enddo
       enddo
       enddo
       !$omp end do nowait

       ! buoyancy force at (x, y, w)

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE-KE_OFF
          ! use not density at the half level but mean density between CZ(k) and C(k+1)
          buoy(k,i,j) = GRAV &
               * 0.5_RP * ( ( DENS(k+1,i,j)-REF_dens(k+1,i,j) ) &
                          + ( DENS(k  ,i,j)-REF_dens(k  ,i,j) ) )
       enddo
       enddo
       enddo
       !$omp end do nowait

       !-----< update momentum (z) -----

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE-KE_OFF
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, DDIV(k  ,IS,j) )
             call CHECK( __LINE__, DDIV(k+1,IS,j) )
             call CHECK( __LINE__, MOMZ0(k,IS,j) )
             call CHECK( __LINE__, MOMZ_t(k,IS,j) )
#endif
             advcv = - ( qflx_hi (k,IS,j,ZDIR) - qflx_hi (k-1,IS,j  ,ZDIR) ) * RFDZ(k)
             advch = - ( qflx_hi(k,IS,j,YDIR) - qflx_hi(k,IS,j-1,YDIR) ) * RCDY(j)
             wdamp = - wdamp_coef(k) * MOMZ0(k,IS,j)
             div = divdmp_coef / dtrk * FDZ(k) * ( DDIV(k+1,IS,j)-DDIV(k,IS,j) ) ! divergence damping
             MOMZ_RK(k,IS,j) = MOMZ0(k,IS,j) &
                            + dtrk * ( ( advcv + advch         &
                                       - pgf (k,IS,j)          & ! pressure gradient force
                                       - buoy(k,IS,j)          & ! buoyancy force
                                       ) &
                                     + wdamp                   & ! Rayleigh damping
                                     + div                     &
                                     + MOMZ_t(k,IS,j) )        ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,IS,j,I_MOMZ) = advcv
                advch_t(k,IS,j,I_MOMZ) = advch
                pg_t(k,IS,j,1) = ( - pgf(k,IS,j) - buoy(k,IS,j) )
                wdmp_t(k,IS,j) = wdamp
                ddiv_t(k,IS,j,1) = div
             endif
#endif
          enddo
          enddo
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE-KE_OFF
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, DDIV(k  ,i,j) )
             call CHECK( __LINE__, DDIV(k+1,i,j) )
             call CHECK( __LINE__, MOMZ0(k,i,j) )
             call CHECK( __LINE__, MOMZ_t(k,i,j) )
#endif
             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) &
                       ) * RFDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k,i-1,j,XDIR) ) * RCDX(i) &
                     - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k,i,j-1,YDIR) ) * RCDY(j)
             wdamp = - wdamp_coef(k) * MOMZ0(k,i,j)
             div = divdmp_coef / dtrk * FDZ(k) * ( DDIV(k+1,i,j)-DDIV(k,i,j) ) ! divergence damping
             MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
                            + dtrk * ( ( advcv + advch        &
                                       - pgf (k,i,j)          & ! pressure gradient force
                                       - buoy(k,i,j)   )      & ! buoyancy force
                                     + wdamp                  & ! Rayleigh damping
                                     + div                    &
                                     + MOMZ_t(k,i,j) )        ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,i,j,I_MOMZ) = advcv
                advch_t(k,i,j,I_MOMZ) = advch
                pg_t(k,i,j,1) = ( - pgf(k,i,j) - buoy(k,i,j) )
                wdmp_t(k,i,j) = wdamp
                ddiv_t(k,i,j,1) = div
             endif
#endif
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS, JJE
       do i = IIS, IIE
          if( BND_D ) then
             MOMZ_RK(KS-1,i,j) = 0.0_RP
          endif
          if( BND_U ) then
             MOMZ_RK(KE  ,i,j) = 0.0_RP
#ifdef HIST_TEND
          if ( lhist ) then
             advcv_t(KE,i,j,I_MOMZ) = 0.0_RP
             advch_t(KE,i,j,I_MOMZ) = 0.0_RP
             pg_t(KE,i,j,1) = 0.0_RP
             wdmp_t(KE,i,j) = 0.0_RP
             ddiv_t(KE,i,j,1) = 0.0_RP
          endif
#endif
          endif
       enddo
       enddo
       !$omp end do nowait
       endif

       !$omp end parallel
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif


       !########################################################################
       ! momentum equation (x)
       !########################################################################

       !-----< high order flux >-----

       ! at (u, y, w)
       call ATMOS_DYN_FVM_fluxZ_UYZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            MOMZ, MOMX, DENS, & ! (in)
            GSQRT(:,:,:,I_UYW), J33G, & ! (in)
            num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (x, y, z)
       ! note that x-index is added by -1
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_UYZ( qflx_hi(:,:,:,XDIR), & ! (out)
            MOMX, MOMX, DENS, & ! (in)
            GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
            num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (u, v, z)
       call ATMOS_DYN_FVM_fluxY_UYZ( qflx_hi(:,:,:,YDIR), & ! (out)
            MOMY, MOMX, DENS, & ! (in)
            GSQRT(:,:,:,I_UVZ), MAPF(:,:,1,I_UV), & ! (in)
            num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)


       !$omp parallel private(i,j,k,advcv,advch,div)

       ! pressure gradient force at (u, y, z)

       if ( .not. TwoD ) then
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             pgf(k,i,j) = ( DPRES(k,i+1,j) - DPRES(k,i  ,j) & ! [x,y,z]
                            ) * RFDX(i)
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if

       ! coriolis force at (u, y, z)

       if ( twoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMY(k,IS,j  ) )
             call CHECK( __LINE__, MOMY(k,IS,j-1) )
#endif
             cor(k,IS,j) = 0.5_RP * CORIOLI(IS,j) * ( MOMY(k,IS,j) + MOMY(k,IS,j-1) )
          enddo
          enddo
          !$omp end do
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMY(k,i  ,j  ) )
             call CHECK( __LINE__, MOMY(k,i+1,j  ) )
             call CHECK( __LINE__, MOMY(k,i  ,j-1) )
             call CHECK( __LINE__, MOMY(k,i+1,j-1) )
#endif
             cor(k,i,j) = 0.125_RP * ( CORIOLI(  i+1,j  )+CORIOLI(  i,j  ) ) & ! [x,y,z->u,y,z]
                                   * ( MOMY   (k,i+1,j  )+MOMY   (k,i,j  ) &
                                     + MOMY   (k,i+1,j-1)+MOMY   (k,i,j-1) )   ! [x,v,z->u,y,z]
          enddo
          enddo
          enddo
          !$omp end do
       end if

       !-----< update momentum (x) >-----

       if ( twoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, MOMX0(k,IS,j) )
#endif
             ! advection
             advcv = - ( qflx_hi (k,IS,j,ZDIR) - qflx_hi (k-1,IS,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi (k,IS,j,YDIR) - qflx_hi (k  ,IS,j-1,YDIR) ) * RCDY(j)
             MOMX_RK(k,IS,j) = MOMX0(k,IS,j) &
                            + dtrk * ( ( advcv + advch )       & ! advection
                                       + cor(k,IS,j)           & ! coriolis force
                                       + div                   & ! divergence damping
                                       + MOMX_t(k,IS,j)        ) ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,IS,j,I_MOMX) = advcv
                advch_t(k,IS,j,I_MOMX) = advch
                pg_t(k,IS,j,2) = 0.0_RP
                cf_t(k,IS,j,1) = cor(k,i,j)
                ddiv_t(k,IS,j,2) = 0.0_RP
             endif
#endif
          enddo
          enddo
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, min(IIE, IEH)
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, DDIV(k,i+1,j) )
             call CHECK( __LINE__, DDIV(k,i  ,j) )
             call CHECK( __LINE__, MOMX0(k,i,j) )
#endif
             ! advection
             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RFDX(i) &
                     - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             div = divdmp_coef / dtrk * FDX(i) * ( DDIV(k,i+1,j)-DDIV(k,i,j) ) ! divergence damping
             MOMX_RK(k,i,j) = MOMX0(k,i,j) &
                            + dtrk * ( advcv + advch          & ! advection
                                       - pgf(k,i,j)           & ! pressure gradient force
                                       + cor(k,i,j)           & ! coriolis force
                                       + div                  & ! divergence damping
                                       + MOMX_t(k,i,j)        ) ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,i,j,I_MOMX) = advcv
                advch_t(k,i,j,I_MOMX) = advch
                pg_t(k,i,j,2) = - pgf(k,i,j)
                cf_t(k,i,j,1) = cor(k,i,j)
                ddiv_t(k,i,j,2) = div
             endif
#endif
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if

       !$omp end parallel
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

       !########################################################################
       ! momentum equation (y)
       !########################################################################

       !-----< high order flux >-----

       ! at (x, v, w)
       call ATMOS_DYN_FVM_fluxZ_XVZ( qflx_hi(:,:,:,ZDIR), & ! (out)
            MOMZ, MOMY, DENS, & ! (in)
            GSQRT(:,:,:,I_XVW), J33G, & ! (in)
            num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (u, v, z)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XVZ( qflx_hi(:,:,:,XDIR), & ! (out)
            MOMX, MOMY, DENS, & ! (in)
            GSQRT(:,:,:,I_UVZ), MAPF(:,:,:,I_UV), & ! (in)
            num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U) ! (in)

       ! at (x, y, z)
       ! note that y-index is added by -1
       call ATMOS_DYN_FVM_fluxY_XVZ( qflx_hi(:,:,:,YDIR), & ! (out)
            MOMY, MOMY, DENS, & ! (in)
            GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
            num_diff(:,:,:,I_MOMY,YDIR), & ! (in
            CDZ, TwoD, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)


       !$omp parallel private(i,j,k,advcv,advch,div)

       ! pressure gradient force at (x, v, z)

       !$omp do OMP_SCHEDULE_ collapse(2)
       do j = JJS, JJE
       do i = IIS, IIE
       do k = KS, KE
          pgf(k,i,j) = ( DPRES(k,i,j+1) - DPRES(k,i,j) & ! [x,y,z]
                         ) * RFDY(j)
       enddo
       enddo
       enddo
       !$omp end do nowait

       ! coriolis force at (x, v, z)

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMX(k,IS,j  ) )
             call CHECK( __LINE__, MOMX(k,IS,j+1) )
#endif
             cor(k,IS,j) = - 0.25_RP * ( CORIOLI(  IS,j+1)+CORIOLI(  IS,j) ) & ! [x,y,z->x,v,z]
                                     * ( MOMX   (k,IS,j+1)+MOMX   (k,IS,j) )
          enddo
          enddo
          !$omp end do
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, MOMX(k,i  ,j  ) )
             call CHECK( __LINE__, MOMX(k,i  ,j+1) )
             call CHECK( __LINE__, MOMX(k,i-1,j  ) )
             call CHECK( __LINE__, MOMX(k,i-1,j+1) )
#endif
             cor(k,i,j) = - 0.125_RP * ( CORIOLI(  i  ,j+1)+CORIOLI(  i  ,j) ) & ! [x,y,z->x,v,z]
                                     * ( MOMX   (k,i  ,j+1)+MOMX   (k,i  ,j) &
                                       + MOMX   (k,i-1,j+1)+MOMX   (k,i-1,j) )   ! [u,y,z->x,v,z]
          enddo
          enddo
          enddo
          !$omp end do
       end if

       !-----< update momentum (y) >-----

       if ( TwoD ) then
          !$omp do OMP_SCHEDULE_
          do j = JJS, min(JJE, JEH)
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, DDIV(k,IS,j+1) )
             call CHECK( __LINE__, DDIV(k,IS,j  ) )
             call CHECK( __LINE__, MOMY_t(k,IS,j) )
             call CHECK( __LINE__, MOMY0(k,IS,j) )
#endif
             advcv = - ( qflx_hi (k,IS,j,ZDIR) - qflx_hi (k-1,IS,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi (k,IS,j,YDIR) - qflx_hi (k  ,IS,j-1,YDIR) ) * RFDY(j)
             div = divdmp_coef / dtrk * FDY(j) * ( DDIV(k,IS,j+1)-DDIV(k,IS,j) )
             MOMY_RK(k,IS,j) = MOMY0(k,IS,j) &
                            + dtrk * ( advcv + advch           & ! advection
                                       - pgf(k,IS,j)           & ! pressure gradient force
                                       + cor(k,IS,j)           & ! coriolis force
                                       + div                   & ! divergence damping
                                       + MOMY_t(k,IS,j)        ) ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,IS,j,I_MOMY) = advcv
                advch_t(k,IS,j,I_MOMY) = advch
                pg_t(k,IS,j,3) = - pgf(k,i,j)
                cf_t(k,IS,j,2) = cor(k,IS,j)
                ddiv_t(k,IS,j,3) = div
             endif
#endif
          enddo
          enddo
          !$omp end do nowait
       else
          !$omp do OMP_SCHEDULE_ collapse(2)
          do j = JJS, min(JJE, JEH)
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, qflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, DDIV(k,i,j+1) )
             call CHECK( __LINE__, DDIV(k,i,j  ) )
             call CHECK( __LINE__, MOMY_t(k,i,j) )
             call CHECK( __LINE__, MOMY0(k,i,j) )
#endif
             advcv = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                     - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RFDY(j)
             div = divdmp_coef / dtrk * FDY(j) * ( DDIV(k,i,j+1)-DDIV(k,i,j) )
             MOMY_RK(k,i,j) = MOMY0(k,i,j) &
                            + dtrk * ( advcv + advch        & ! advection
                                       - pgf(k,i,j)         & ! pressure gradient force
                                       + cor(k,i,j)         & ! coriolis force
                                       + div                & ! divergence damping
                                       + MOMY_t(k,i,j)      ) ! physics tendency
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,i,j,I_MOMY) = advcv
                advch_t(k,i,j,I_MOMY) = advch
                pg_t(k,i,j,3) = - pgf(k,i,j)
                cf_t(k,i,j,2) = cor(k,i,j)
                ddiv_t(k,i,j,3) = div
             endif
#endif
          enddo
          enddo
          enddo
          !$omp end do nowait
       end if

       !$omp end parallel

#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif


       !########################################################################
       ! Thermodynamic equation
       !########################################################################

       !-----< high order flux >-----

       ! at (x, y, w)
       call ATMOS_DYN_FVM_fluxZ_XYZ( tflx_hi(:,:,:,ZDIR), & ! (out)
            mflx_hi(:,:,:,ZDIR), POTT, GSQRT(:,:,:,I_XYW), & ! (in)
            num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (u, y, z)
       if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYZ( tflx_hi(:,:,:,XDIR), & ! (out)
            mflx_hi(:,:,:,XDIR), POTT, GSQRT(:,:,:,I_UYZ), & ! (in)
            num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       ! at (x, v, z)
       call ATMOS_DYN_FVM_fluxY_XYZ( tflx_hi(:,:,:,YDIR), & ! (out)
            mflx_hi(:,:,:,YDIR), POTT, GSQRT(:,:,:,I_XVZ), & ! (in)
            num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
            CDZ, & ! (in)
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U ) ! (in)

       !-----< update rho*theta >-----

       if ( TwoD ) then
          !$omp parallel do private(i,j,k,advcv,advch) OMP_SCHEDULE_
          do j = JJS, JJE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,ZDIR) )
             call CHECK( __LINE__, tflx_hi(k-1,IS,j  ,ZDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,IS,j  ,YDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,IS,j-1,YDIR) )
             call CHECK( __LINE__, RHOT_t(k,IS,j) )
             call CHECK( __LINE__, RHOT0(k,IS,j) )
#endif
             advcv = - ( tflx_hi(k,IS,j,ZDIR) - tflx_hi(k-1,IS,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( tflx_hi(k,IS,j,YDIR) - tflx_hi(k  ,IS,j-1,YDIR) ) * RCDY(j)
             RHOT_RK(k,IS,j) = RHOT0(k,IS,j) &
                            + dtrk * ( ( advcv + advch )  &
                                     + RHOT_t(k,IS,j) )
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,IS,j,I_RHOT) = advcv
                advch_t(k,IS,j,I_RHOT) = advch
             endif
#endif
          enddo
          enddo
       else
          !$omp parallel do private(i,j,k,advcv,advch) OMP_SCHEDULE_ collapse(2)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
#ifdef DEBUG
             call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, tflx_hi(k-1,i  ,j  ,ZDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,XDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,i-1,j  ,XDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,i  ,j  ,YDIR) )
             call CHECK( __LINE__, tflx_hi(k  ,i  ,j-1,YDIR) )
             call CHECK( __LINE__, RHOT_t(k,i,j) )
             call CHECK( __LINE__, RHOT0(k,i,j) )
#endif
             advcv = - ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                     - ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             RHOT_RK(k,i,j) = RHOT0(k,i,j) &
                            + dtrk * ( ( advcv + advch ) &
                                     + RHOT_t(k,i,j) )
#ifdef HIST_TEND
             if ( lhist ) then
                advcv_t(k,i,j,I_RHOT) = advcv
                advch_t(k,i,j,I_RHOT) = advch
             endif
#endif
          enddo
          enddo
          enddo
       end if
#ifdef DEBUG
       k = IUNDEF; i = IUNDEF; j = IUNDEF
#endif

    enddo
    enddo


#ifdef HIST_TEND
    if ( lhist ) then
       call FILE_HISTORY_in(advcv_t(:,:,:,I_DENS), 'DENS_t_advcv', 'tendency of density    (vert. advection) (w/ HIST_TEND)',    'kg/m3/s'   )
       call FILE_HISTORY_in(advcv_t(:,:,:,I_MOMZ), 'MOMZ_t_advcv', 'tendency of momentum z (vert. advection) (w/ HIST_TEND)',    'kg/m2/s2', dim_type='ZHXY')
       call FILE_HISTORY_in(advcv_t(:,:,:,I_MOMX), 'MOMX_t_advcv', 'tendency of momentum x (vert. advection) (w/ HIST_TEND)',    'kg/m2/s2', dim_type='ZXHY')
       call FILE_HISTORY_in(advcv_t(:,:,:,I_MOMY), 'MOMY_t_advcv', 'tendency of momentum y (vert. advection) (w/ HIST_TEND)',    'kg/m2/s2', dim_type='ZXYH')
       call FILE_HISTORY_in(advcv_t(:,:,:,I_RHOT), 'RHOT_t_advcv', 'tendency of rho*theta  (vert. advection) (w/ HIST_TEND)',    'K kg/m3/s' )

       call FILE_HISTORY_in(advch_t(:,:,:,I_DENS), 'DENS_t_advch', 'tendency of density    (horiz. advection) (w/ HIST_TEND)',   'kg/m3/s'   )
       call FILE_HISTORY_in(advch_t(:,:,:,I_MOMZ), 'MOMZ_t_advch', 'tendency of momentum z (horiz. advection) (w/ HIST_TEND)',   'kg/m2/s2', dim_type='ZHXY')
       call FILE_HISTORY_in(advch_t(:,:,:,I_MOMX), 'MOMX_t_advch', 'tendency of momentum x (horiz. advection) (w/ HIST_TEND)',   'kg/m2/s2', dim_type='ZXHY')
       call FILE_HISTORY_in(advch_t(:,:,:,I_MOMY), 'MOMY_t_advch', 'tendency of momentum y (horiz. advection) (w/ HIST_TEND)',   'kg/m2/s2', dim_type='ZXYH')
       call FILE_HISTORY_in(advch_t(:,:,:,I_RHOT), 'RHOT_t_advch', 'tendency of rho*theta  (horiz. advection) (w/ HIST_TEND)',   'K kg/m3/s' )

       call FILE_HISTORY_in(pg_t   (:,:,:,1),      'MOMZ_t_pg',    'tendency of momentum z (pressure gradient) (w/ HIST_TEND)',  'kg/m2/s2', dim_type='ZHXY')
       if ( .not. TwoD ) &
       call FILE_HISTORY_in(pg_t   (:,:,:,2),      'MOMX_t_pg',    'tendency of momentum x (pressure gradient) (w/ HIST_TEND)',  'kg/m2/s2', dim_type='ZXHY')
       call FILE_HISTORY_in(pg_t   (:,:,:,3),      'MOMY_t_pg',    'tendency of momentum y (pressure gradient) (w/ HIST_TEND)',  'kg/m2/s2', dim_type='ZXYH')

       call FILE_HISTORY_in(wdmp_t (:,:,:),        'MOMZ_t_wdamp', 'tendency of momentum z (Rayleigh damping) (w/ HIST_TEND)',   'kg/m2/s2', dim_type='ZHXY')

       call FILE_HISTORY_in(ddiv_t (:,:,:,1),      'MOMZ_t_ddiv',  'tendency of momentum z (divergence damping) (w/ HIST_TEND)', 'kg/m2/s2', dim_type='ZHXY')
       if ( .not. TwoD ) &
       call FILE_HISTORY_in(ddiv_t (:,:,:,2),      'MOMX_t_ddiv',  'tendency of momentum x (divergence damping) (w/ HIST_TEND)', 'kg/m2/s2', dim_type='ZXHY')
       call FILE_HISTORY_in(ddiv_t (:,:,:,3),      'MOMY_t_ddiv',  'tendency of momentum y (divergence damping) (w/ HIST_TEND)', 'kg/m2/s2', dim_type='ZXYH')

       call FILE_HISTORY_in(cf_t   (:,:,:,1),      'MOMX_t_cf',    'tendency of momentum x (coliolis force) (w/ HIST_TEND)',     'kg/m2/s2', dim_type='ZXHY')
       call FILE_HISTORY_in(cf_t   (:,:,:,2),      'MOMY_t_cf',    'tendency of momentum y (coliolis force) (w/ HIST_TEND)',     'kg/m2/s2', dim_type='ZXYH')
    endif
#endif

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK,    &
       mflx_hi, tflx_hi,                               &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,      &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,       &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,     &
       DPRES0, RT2P, CORIOLI,                          &
       num_diff, wdamp_coef, divdmp_coef, DDIV,        &
       CDZ, FDZ, FDX, FDY,                             &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,             &
       REF_dens, REF_rhot,                             &
       BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD, &
       dtrk                                      )
    use scale_atmos_grid_cartesC_index
    use scale_const, only: &
       EPS    => CONST_EPS,   &
       GRAV   => CONST_GRAV,  &
       P00    => CONST_PRE00
    use scale_comm_cartesC, only: &
       COMM_pack, &
       COMM_vars, &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxZ_XYW_ud1, &
       ATMOS_DYN_FVM_fluxX_XYW_ud1, &
       ATMOS_DYN_FVM_fluxY_XYW_ud1, &
       ATMOS_DYN_FVM_fluxZ_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XYZ_ud1
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxZ_XYZ,   &
       ATMOS_DYN_FVM_fluxX_XYZ,   &
       ATMOS_DYN_FVM_fluxY_XYZ,   &
       ATMOS_DYN_FVM_fluxZ_XYW,   &
       ATMOS_DYN_FVM_fluxJ13_XYW, &
       ATMOS_DYN_FVM_fluxJ23_XYW, &
       ATMOS_DYN_FVM_fluxX_XYW,   &
       ATMOS_DYN_FVM_fluxY_XYW,   &
       ATMOS_DYN_FVM_fluxZ_UYZ,   &
       ATMOS_DYN_FVM_fluxJ13_UYZ, &
       ATMOS_DYN_FVM_fluxJ23_UYZ, &
       ATMOS_DYN_FVM_fluxX_UYZ,   &
       ATMOS_DYN_FVM_fluxY_UYZ,   &
       ATMOS_DYN_FVM_fluxZ_XVZ,   &
       ATMOS_DYN_FVM_fluxJ13_XVZ, &
       ATMOS_DYN_FVM_fluxJ23_XVZ, &
       ATMOS_DYN_FVM_fluxX_XVZ,   &
       ATMOS_DYN_FVM_fluxY_XVZ
#ifdef HIST_TEND
    use scale_file_history, only: &
       FILE_HISTORY_in
#endif
    implicit none

    real(RP), intent(out)        :: DENS_RK (KA,IA,JA)    ! prognostic variables
    real(RP), intent(out)        :: MOMZ_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMX_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMY_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: RHOT_RK (KA,IA,JA)    !

    real(RP), intent(inout)      :: mflx_hi (KA,IA,JA,3)  ! mass flux
    real(RP), intent(out)        :: tflx_hi (KA,IA,JA,3)  ! internal energy flux

    real(RP), intent(in), target :: DENS0   (KA,IA,JA)    ! prognostic variables at previous dynamical time step
    real(RP), intent(in), target :: MOMZ0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMX0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMY0   (KA,IA,JA)    !
    real(RP), intent(in), target :: RHOT0   (KA,IA,JA)    !

    real(RP), intent(in)         :: DENS    (KA,IA,JA)    ! prognostic variables at previous RK step
    real(RP), intent(in)         :: MOMZ    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY    (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT    (KA,IA,JA)    !

    real(RP), intent(in)         :: DENS_t  (KA,IA,JA)    ! tendency
    real(RP), intent(in)         :: MOMZ_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT_t  (KA,IA,JA)    !

    real(RP), intent(in)         :: DPRES0  (KA,IA,JA)
    real(RP), intent(in)         :: RT2P    (KA,IA,JA)
    real(RP), intent(in)         :: CORIOLI (   IA,JA)
    real(RP), intent(in)         :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)         :: wdamp_coef(KA)
    real(RP), intent(in)         :: divdmp_coef
    real(RP), intent(in)         :: DDIV    (KA,IA,JA)

    real(RP), intent(in)         :: CDZ (KA)
    real(RP), intent(in)         :: FDZ (KA-1)
    real(RP), intent(in)         :: FDX (IA-1)
    real(RP), intent(in)         :: FDY (JA-1)
    real(RP), intent(in)         :: RCDZ(KA)
    real(RP), intent(in)         :: RCDX(IA)
    real(RP), intent(in)         :: RCDY(JA)
    real(RP), intent(in)         :: RFDZ(KA-1)
    real(RP), intent(in)         :: RFDX(IA-1)
    real(RP), intent(in)         :: RFDY(JA-1)

    real(RP), intent(in)         :: PHI     (KA,IA,JA)   !< geopotential
    real(RP), intent(in)         :: GSQRT   (KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)         :: J13G    (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)         :: J23G    (KA,IA,JA,7) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)         :: J33G                 !< (3,3) element of Jacobian matrix
    real(RP), intent(in)         :: MAPF    (IA,JA,2,4)  !< map factor
    real(RP), intent(in)         :: REF_dens(KA,IA,JA)   !< reference density
    real(RP), intent(in)         :: REF_rhot(KA,IA,JA)

    logical,  intent(in)         :: BND_W
    logical,  intent(in)         :: BND_E
    logical,  intent(in)         :: BND_S
    logical,  intent(in)         :: BND_N
    logical,  intent(in)         :: BND_D
    logical,  intent(in)         :: BND_U
    logical,  intent(in)         :: TwoD

    real(RP), intent(in)         :: dtrk

    ! diagnostic variables
#ifdef _OPENACC
    real(RP), allocatable, save :: POTT(:,:,:)
#else
    real(RP) :: POTT(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: DPRES(:,:,:)
#else
    real(RP) :: DPRES(KA,IA,JA)
#endif

    real(RP) :: pgft  ! pressure gradient force
    real(RP) :: buoyt ! buoyancy force

    ! flux
#ifdef _OPENACC
    real(RP), allocatable, save :: qflx_hi(:,:,:,:)
#else
    real(RP) :: qflx_hi(KA,IA,JA,3)
#endif
    real(RP) :: advch ! horizontal advection
    real(RP) :: advcv ! vertical advection
    real(RP) :: wdamp ! rayleight damping for W
    real(RP) :: div   ! divergence damping
    real(RP) :: cor   ! Coriolis force
    logical  :: ldiv  ! divergence damping in use
    logical  :: lcd   ! Coriolis force or divergence damping in use

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IFS_OFF, JFS_OFF, KE_OFF
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    ! the Coriolis force and the divergence damping of ATMOS_DYN_Tstep_short_fvm_heve, when they are in use
    if ( .not. cor_set ) then
       cor_on  = any( CORIOLI(:,:) /= 0.0_RP )
       cor_set = .true.
    endif
    ldiv = ( divdmp_coef > 0.0_RP )
    lcd  = ( cor_on .or. ldiv )

#ifdef _OPENACC
    ! work arrays kept on the device between calls
    if ( allocated(POTT) ) then
       if ( lbound(POTT,1) /= 1 .or. ubound(POTT,1) /= KA .or. lbound(POTT,2) /= 1 .or. ubound(POTT,2) /= IA .or. lbound(POTT,3) /= 1 .or. ubound(POTT,3) /= JA ) then
          !$acc exit data delete(POTT)
          deallocate( POTT )
       endif
    endif
    if ( .not. allocated(POTT) ) then
       allocate( POTT(KA,IA,JA) )
       !$acc enter data create(POTT)
    endif
    if ( allocated(DPRES) ) then
       if ( lbound(DPRES,1) /= 1 .or. ubound(DPRES,1) /= KA .or. lbound(DPRES,2) /= 1 .or. ubound(DPRES,2) /= IA .or. lbound(DPRES,3) /= 1 .or. ubound(DPRES,3) /= JA ) then
          !$acc exit data delete(DPRES)
          deallocate( DPRES )
       endif
    endif
    if ( .not. allocated(DPRES) ) then
       allocate( DPRES(KA,IA,JA) )
       !$acc enter data create(DPRES)
    endif
    if ( allocated(qflx_hi) ) then
       if ( lbound(qflx_hi,1) /= 1 .or. ubound(qflx_hi,1) /= KA .or. lbound(qflx_hi,2) /= 1 .or. ubound(qflx_hi,2) /= IA .or. lbound(qflx_hi,3) /= 1 .or. ubound(qflx_hi,3) /= JA .or. lbound(qflx_hi,4) /= 1 .or. ubound(qflx_hi,4) /= 3 ) then
          !$acc exit data delete(qflx_hi)
          deallocate( qflx_hi )
       endif
    endif
    if ( .not. allocated(qflx_hi) ) then
       allocate( qflx_hi(KA,IA,JA,3) )
       !$acc enter data create(qflx_hi)
    endif
#endif
    !$acc data create(POTT, DPRES, qflx_hi)

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    JJS = JS
    JJE = JE
    IIS = IS
    IIE = IE

    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch)

    !########################################################################
    ! continuity equation (total rho)
    !########################################################################

    KKS = KS-1
    if( BND_D ) KKS = KS
    KKE = KE
    if( BND_U ) KKE = KE-1

    !-----< update density >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             advcv = - ( MOMZ(k,i,j)-MOMZ(k-1,i,  j) ) * RCDZ(k)
             advch = - ( MOMX(k,i,j)-MOMX(k  ,i-1,j) ) * RCDX(i) &
                - ( MOMY(k,i,j)-MOMY(k  ,i,  j-1) ) * RCDY(j)
             DENS_RK(k,i,j) = DENS0(k,i,j) &
                + dtrk * ( ( advcv + advch ) &
                + DENS_t(k,i,j) )
          enddo
       enddo
    enddo
    !$omp end do

    !call COMM_pack( DENS_RK(:,:,:), I_COMM_DENS_RK, recv_dir = dir_dens )

    !$omp end parallel

    !call COMM_vars( DENS_RK(:,:,:), I_COMM_DENS_RK, recv_dir = dir_dens, pack=.false. )

    !########################################################################
    ! momentum equation (z)
    !########################################################################

    !-----< high order flux >-----

    ! at (x, y, z)
    ! note than z-index is added by -1
    call ATMOS_DYN_FVM_fluxZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), J33G, & ! (in)
       num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
       CDZ, FDZ, dtrk, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, y, w)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_UYW), MAPF(:,:,:,I_UY), & ! (in)
       num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, v, w)
    call ATMOS_DYN_FVM_fluxY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_XVW), MAPF(:,:,:,I_XV), & ! (in)
       num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch,wdamp,div,pgft,buoyt)

    KKS = KS
    if( BND_D ) KKS = KS
    KKE = KE+1
    if( BND_U ) KKE = KE

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,wdamp,div,pgft,buoyt)
    do j = JJS-1, JJE+1
       do i = max(IIS-1,1), min(IIE+1,IA)
          do k = KKS, KKE
             DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT(k,i,j) - REF_rhot(k,i,j) )
          enddo
       enddo
    enddo
    !$omp end do

    !-----< update momentum (z) -----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,wdamp,div,pgft,buoyt)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE-KE_OFF
             ! pressure gradient force at (x, y, w)
             pgft = ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * RFDZ(k) ! [x,y,z]
             ! use not density at the half level but mean density between CZ(k) and C(k+1)
             buoyt = GRAV &
                * 0.5_RP * ( ( DENS(k+1,i,j)-REF_dens(k+1,i,j) ) &
                + ( DENS(k  ,i,j)-REF_dens(k  ,i,j) ) )

             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) &
                ) * RFDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k,i-1,j,XDIR) ) * RCDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k,i,j-1,YDIR) ) * RCDY(j)
             wdamp = - wdamp_coef(k) * MOMZ0(k,i,j)
             MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
                + dtrk * ( ( advcv + advch        &
                - pgft          & ! pressure gradient force
                - buoyt   )      & ! buoyancy force
                + wdamp                  & ! Rayleigh damping
                + MOMZ_t(k,i,j) )        ! physics tendency
             if ( ldiv ) then
                div = divdmp_coef / dtrk * FDZ(k) * ( DDIV(k+1,i,j)-DDIV(k,i,j) ) ! divergence damping
                MOMZ_RK(k,i,j) = MOMZ_RK(k,i,j) + dtrk * div
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present) private(k,advcv,advch,wdamp,div,pgft,buoyt)
       do j = JJS, JJE
          do i = IIS, IIE
             if( BND_D ) then
                MOMZ_RK(KS-1,i,j) = 0.0_RP
             endif
             if( BND_U ) then
                MOMZ_RK(KE  ,i,j) = 0.0_RP
             endif
          enddo
       enddo
       !$omp end do nowait
    endif

    !!$omp barrier
    !call COMM_pack( MOMZ_RK(:,:,:), I_COMM_MOMZ_RK, recv_dir = dir_momz )

    !$omp end parallel

    !call COMM_vars( MOMZ_RK(:,:,:), I_COMM_MOMZ_RK, recv_dir = dir_momz, pack=.false. )

    !########################################################################
    ! momentum equation (x)
    !########################################################################

    !-----< high order flux >-----

    ! at (u, y, w)
    call ATMOS_DYN_FVM_fluxZ_UYZ( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_UYW), J33G, & ! (in)
       num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, y, z)
    ! note that x-index is added by -1
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_UYZ( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
       num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, v, z)
    call ATMOS_DYN_FVM_fluxY_UYZ( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_UVZ), MAPF(:,:,1,I_UV), & ! (in)
       num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,advcv,advch,div,pgft,cor)

    !-----< update momentum (x) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,div,pgft,cor)
    do j = JJS, JJE
       do i = IIS, min(IIE, IEH)
          !OCL NORECURRENCE
          do k = KS, KE
             ! pressure gradient force at (u, y, z)
             pgft = ( DPRES(k,i+1,j) - DPRES(k,i  ,j) & ! [x,y,z]
                ) * RFDX(i)
             ! advection
             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RFDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             MOMX_RK(k,i,j) = MOMX0(k,i,j) &
                + dtrk * ( advcv + advch          & ! advection
                - pgft           & ! pressure gradient force
                + MOMX_t(k,i,j)        ) ! physics tendency
             if ( lcd ) then
                cor = 0.125_RP * ( CORIOLI(  i+1,j  )+CORIOLI(  i,j  ) ) & ! [x,y,z->u,y,z]
                               * ( MOMY   (k,i+1,j  )+MOMY   (k,i,j  ) &
                                 + MOMY   (k,i+1,j-1)+MOMY   (k,i,j-1) )   ! [x,v,z->u,y,z]
                div = divdmp_coef / dtrk * FDX(i) * ( DDIV(k,i+1,j)-DDIV(k,i,j) ) ! divergence damping
                MOMX_RK(k,i,j) = MOMX_RK(k,i,j) + dtrk * ( cor + div )
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    !!$omp barrier
    !call COMM_pack( MOMX_RK(:,:,:), I_COMM_MOMX_RK, recv_dir = dir_momx )

    !$omp end parallel

    !call COMM_vars( MOMX_RK(:,:,:), I_COMM_MOMX_RK, recv_dir = dir_momx, pack=.false. )

    !########################################################################
    ! momentum equation (y)
    !########################################################################

    !-----< high order flux >-----

    ! at (x, v, w)
    call ATMOS_DYN_FVM_fluxZ_XVZ( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_XVW), J33G, & ! (in)
       num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, v, z)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XVZ( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_UVZ), MAPF(:,:,:,I_UV), & ! (in)
       num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U) ! (in)

    ! at (x, y, z)
    ! note that y-index is added by -1
    call ATMOS_DYN_FVM_fluxY_XVZ( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
       num_diff(:,:,:,I_MOMY,YDIR), & ! (in
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,advcv,advch,div,pgft,cor)

    !-----< update momentum (y) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,div,pgft,cor)
    do j = JJS, min(JJE, JEH)
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             ! pressure gradient force at (x, v, z)
             pgft = ( DPRES(k,i,j+1) - DPRES(k,i,j) & ! [x,y,z]
                ) * RFDY(j)
             advcv = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RFDY(j)
             MOMY_RK(k,i,j) = MOMY0(k,i,j) &
                + dtrk * ( advcv + advch        & ! advection
                - pgft         & ! pressure gradient force
                + MOMY_t(k,i,j)      ) ! physics tendency
             if ( lcd ) then
                cor = - 0.125_RP * ( CORIOLI(  i  ,j+1)+CORIOLI(  i  ,j) ) & ! [x,y,z->x,v,z]
                                 * ( MOMX   (k,i  ,j+1)+MOMX   (k,i  ,j) &
                                   + MOMX   (k,i-1,j+1)+MOMX   (k,i-1,j) )   ! [u,y,z->x,v,z]
                div = divdmp_coef / dtrk * FDY(j) * ( DDIV(k,i,j+1)-DDIV(k,i,j) ) ! divergence damping
                MOMY_RK(k,i,j) = MOMY_RK(k,i,j) + dtrk * ( cor + div )
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    !!$omp barrier
    !call COMM_pack( MOMY_RK(:,:,:), I_COMM_MOMY_RK, recv_dir = dir_momy )

    !$omp end parallel

    !call COMM_vars( MOMY_RK(:,:,:), I_COMM_MOMY_RK, recv_dir = dir_momy, pack=.false. )

    !########################################################################
    ! Thermodynamic equation
    !########################################################################

    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch)

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS-JHALO, JJE+JHALO
       do i = IIS-IHALO, IIE+IHALO
          do k = KKS, KKE
             POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
          enddo
       enddo
    enddo
    !$omp end parallel

    !-----< high order flux >-----

    ! at (x, y, w)
    call ATMOS_DYN_FVM_fluxZ_XYZ( tflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ(:,:,:), POTT, GSQRT(:,:,:,I_XYW), & ! (in)
       num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, y, z)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYZ( tflx_hi(:,:,:,XDIR), & ! (out)
       MOMX(:,:,:), POTT, GSQRT(:,:,:,I_UYZ), & ! (in)
       num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, v, z)
    call ATMOS_DYN_FVM_fluxY_XYZ( tflx_hi(:,:,:,YDIR), & ! (out)
       MOMY(:,:,:), POTT, GSQRT(:,:,:,I_XVZ), & ! (in)
       num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    !-----< update rho*theta >-----

    !$omp parallel private(i,j,k,advcv,advch)

    !$omp do collapse(2) OMP_SCHEDULE_
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             advcv = - ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                - ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             RHOT_RK(k,i,j) = RHOT0(k,i,j) &
                + dtrk * ( ( advcv + advch ) &
                + RHOT_t(k,i,j) )
          enddo
       enddo
    enddo

    !!$omp barrier
    !call COMM_pack( RHOT_RK(:,:,:), I_COMM_RHOT_RK, recv_dir = dir_rhot )

    !$omp end parallel

    !call COMM_vars( RHOT_RK(:,:,:), I_COMM_RHOT_RK, recv_dir = dir_rhot, pack=.false. )

    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp_comm( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK,    &
       mflx_hi, tflx_hi,                               &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,      &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,       &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,     &
       DPRES0, RT2P, CORIOLI,                          &
       num_diff, wdamp_coef, divdmp_coef, DDIV,        &
       CDZ, FDZ, FDX, FDY,                             &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             &
       PHI, GSQRT, J13G, J23G, J33G, MAPF,             &
       REF_dens, REF_rhot,                             &
       BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD, &
       dtrk,                                     &
       I_COMM_DENS_RK, I_COMM_MOMZ_RK,                 &
       I_COMM_MOMX_RK, I_COMM_MOMY_RK, I_COMM_RHOT_RK  )
    use scale_atmos_grid_cartesC_index
    use scale_const, only: &
       EPS    => CONST_EPS,   &
       GRAV   => CONST_GRAV,  &
       P00    => CONST_PRE00
    use scale_comm_cartesC, only: &
       COMM_pack, &
       COMM_vars, &
       COMM_vars8, &
       COMM_wait, &
       COMM_vars_multi, &
       COMM_post_multi
    use scale_atmos_dyn_fvm_fct, only: &
       ATMOS_DYN_FVM_fct
    use scale_atmos_dyn_fvm_flux_ud1, only: &
       ATMOS_DYN_FVM_fluxZ_XYW_ud1, &
       ATMOS_DYN_FVM_fluxX_XYW_ud1, &
       ATMOS_DYN_FVM_fluxY_XYW_ud1, &
       ATMOS_DYN_FVM_fluxZ_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_UYZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XVZ_ud1, &
       ATMOS_DYN_FVM_fluxZ_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxX_XYZ_ud1, &
       ATMOS_DYN_FVM_fluxY_XYZ_ud1
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_fluxZ_XYZ,   &
       ATMOS_DYN_FVM_fluxX_XYZ,   &
       ATMOS_DYN_FVM_fluxY_XYZ,   &
       ATMOS_DYN_FVM_fluxZ_XYW,   &
       ATMOS_DYN_FVM_fluxJ13_XYW, &
       ATMOS_DYN_FVM_fluxJ23_XYW, &
       ATMOS_DYN_FVM_fluxX_XYW,   &
       ATMOS_DYN_FVM_fluxY_XYW,   &
       ATMOS_DYN_FVM_fluxZ_UYZ,   &
       ATMOS_DYN_FVM_fluxJ13_UYZ, &
       ATMOS_DYN_FVM_fluxJ23_UYZ, &
       ATMOS_DYN_FVM_fluxX_UYZ,   &
       ATMOS_DYN_FVM_fluxY_UYZ,   &
       ATMOS_DYN_FVM_fluxZ_XVZ,   &
       ATMOS_DYN_FVM_fluxJ13_XVZ, &
       ATMOS_DYN_FVM_fluxJ23_XVZ, &
       ATMOS_DYN_FVM_fluxX_XVZ,   &
       ATMOS_DYN_FVM_fluxY_XVZ
#ifdef HIST_TEND
    use scale_file_history, only: &
       FILE_HISTORY_in
#endif
    implicit none

    real(RP), intent(out)        :: DENS_RK (KA,IA,JA)    ! prognostic variables
    real(RP), intent(out)        :: MOMZ_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMX_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: MOMY_RK (KA,IA,JA)    !
    real(RP), intent(out)        :: RHOT_RK (KA,IA,JA)    !

    real(RP), intent(inout)      :: mflx_hi (KA,IA,JA,3)  ! mass flux
    real(RP), intent(out)        :: tflx_hi (KA,IA,JA,3)  ! internal energy flux

    real(RP), intent(in), target :: DENS0   (KA,IA,JA)    ! prognostic variables at previous dynamical time step
    real(RP), intent(in), target :: MOMZ0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMX0   (KA,IA,JA)    !
    real(RP), intent(in), target :: MOMY0   (KA,IA,JA)    !
    real(RP), intent(in), target :: RHOT0   (KA,IA,JA)    !

    real(RP), intent(in)         :: DENS    (KA,IA,JA)    ! prognostic variables at previous RK step
    real(RP), intent(in)         :: MOMZ    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX    (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY    (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT    (KA,IA,JA)    !

    real(RP), intent(in)         :: DENS_t  (KA,IA,JA)    ! tendency
    real(RP), intent(in)         :: MOMZ_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMX_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: MOMY_t  (KA,IA,JA)    !
    real(RP), intent(in)         :: RHOT_t  (KA,IA,JA)    !

    real(RP), intent(in)         :: DPRES0  (KA,IA,JA)
    real(RP), intent(in)         :: RT2P    (KA,IA,JA)
    real(RP), intent(in)         :: CORIOLI (   IA,JA)
    real(RP), intent(in)         :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)         :: wdamp_coef(KA)
    real(RP), intent(in)         :: divdmp_coef
    real(RP), intent(in)         :: DDIV    (KA,IA,JA)

    real(RP), intent(in)         :: CDZ (KA)
    real(RP), intent(in)         :: FDZ (KA-1)
    real(RP), intent(in)         :: FDX (IA-1)
    real(RP), intent(in)         :: FDY (JA-1)
    real(RP), intent(in)         :: RCDZ(KA)
    real(RP), intent(in)         :: RCDX(IA)
    real(RP), intent(in)         :: RCDY(JA)
    real(RP), intent(in)         :: RFDZ(KA-1)
    real(RP), intent(in)         :: RFDX(IA-1)
    real(RP), intent(in)         :: RFDY(JA-1)

    real(RP), intent(in)         :: PHI     (KA,IA,JA)   !< geopotential
    real(RP), intent(in)         :: GSQRT   (KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)         :: J13G    (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)         :: J23G    (KA,IA,JA,7) !< (2,3) element of Jacobian matrix
    real(RP), intent(in)         :: J33G                 !< (3,3) element of Jacobian matrix
    real(RP), intent(in)         :: MAPF    (IA,JA,2,4)  !< map factor
    real(RP), intent(in)         :: REF_dens(KA,IA,JA)   !< reference density
    real(RP), intent(in)         :: REF_rhot(KA,IA,JA)

    logical,  intent(in)         :: BND_W
    logical,  intent(in)         :: BND_E
    logical,  intent(in)         :: BND_S
    logical,  intent(in)         :: BND_N
    logical,  intent(in)         :: BND_D
    logical,  intent(in)         :: BND_U
    logical,  intent(in)         :: TwoD

    real(RP), intent(in)         :: dtrk

    integer,  intent(in)         :: I_COMM_DENS_RK
    integer,  intent(in)         :: I_COMM_MOMZ_RK
    integer,  intent(in)         :: I_COMM_MOMX_RK
    integer,  intent(in)         :: I_COMM_MOMY_RK
    integer,  intent(in)         :: I_COMM_RHOT_RK

    ! diagnostic variables
#ifdef _OPENACC
    real(RP), allocatable, save :: POTT(:,:,:)
#else
    real(RP) :: POTT(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: DPRES(:,:,:)
#else
    real(RP) :: DPRES(KA,IA,JA)
#endif

    real(RP) :: pgft  ! pressure gradient force
    real(RP) :: buoyt ! buoyancy force

    ! flux
#ifdef _OPENACC
    real(RP), allocatable, save :: qflx_hi(:,:,:,:)
#else
    real(RP) :: qflx_hi(KA,IA,JA,3)
#endif
    real(RP) :: advch ! horizontal advection
    real(RP) :: advcv ! vertical advection
    real(RP) :: wdamp ! rayleight damping for W
    real(RP) :: div   ! divergence damping
    real(RP) :: cor   ! Coriolis force
    logical  :: ldiv  ! divergence damping in use
    logical  :: lcd   ! Coriolis force or divergence damping in use

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IFS_OFF, JFS_OFF, KE_OFF
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    ! the Coriolis force and the divergence damping of ATMOS_DYN_Tstep_short_fvm_heve, when they are in use
    if ( .not. cor_set ) then
       cor_on  = any( CORIOLI(:,:) /= 0.0_RP )
       cor_set = .true.
    endif
    ldiv = ( divdmp_coef > 0.0_RP )
    lcd  = ( cor_on .or. ldiv )

#ifdef SCALE_CUDA
    if ( ( ATMOS_DYN_use_cuda .or. ATMOS_DYN_check_cuda ) .and. .not. cuda_ready ) &
       call ATMOS_DYN_Tstep_short_fvm_heve_cuda_init( BND_D, BND_U, TwoD )
    if ( ATMOS_DYN_use_cuda .and. .not. ATMOS_DYN_check_cuda ) then
       ! with other processes, the strips the exchange sends first; the inside after the exchange started
       call ATMOS_DYN_Tstep_short_fvm_heve_cuda( DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
                                                 DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,                  &
                                                 DENS, MOMZ, MOMX, MOMY, RHOT,                       &
                                                 DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,             &
                                                 DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
                                                 CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
                                                 J33G, REF_dens, REF_rhot, dtrk, merge( 1, 0, cuda_split ) )
       ! split: pack the strips, queue the inside, then start the exchange (it waits for the pack only)
       call COMM_vars_multi( (/ I_COMM_DENS_RK, I_COMM_MOMZ_RK, I_COMM_MOMX_RK, I_COMM_MOMY_RK, I_COMM_RHOT_RK /), &
                             reshape( (/ dir_dens, dir_momz, dir_momx, dir_momy, dir_rhot /), (/ 26, 5 /) ),    &
                             DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, post = .not. cuda_split               )
       if ( cuda_split ) then
          call ATMOS_DYN_Tstep_short_fvm_heve_cuda( DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
                                                    DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,                  &
                                                    DENS, MOMZ, MOMX, MOMY, RHOT,                       &
                                                    DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,             &
                                                    DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
                                                    CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
                                                    J33G, REF_dens, REF_rhot, dtrk, 2                   )
          call COMM_post_multi( (/ I_COMM_DENS_RK, I_COMM_MOMZ_RK, I_COMM_MOMX_RK, I_COMM_MOMY_RK, I_COMM_RHOT_RK /) )
       endif
       return
    endif
#endif

#ifdef _OPENACC
    ! work arrays kept on the device between calls
    if ( allocated(POTT) ) then
       if ( lbound(POTT,1) /= 1 .or. ubound(POTT,1) /= KA .or. lbound(POTT,2) /= 1 .or. ubound(POTT,2) /= IA .or. lbound(POTT,3) /= 1 .or. ubound(POTT,3) /= JA ) then
          !$acc exit data delete(POTT)
          deallocate( POTT )
       endif
    endif
    if ( .not. allocated(POTT) ) then
       allocate( POTT(KA,IA,JA) )
       !$acc enter data create(POTT)
    endif
    if ( allocated(DPRES) ) then
       if ( lbound(DPRES,1) /= 1 .or. ubound(DPRES,1) /= KA .or. lbound(DPRES,2) /= 1 .or. ubound(DPRES,2) /= IA .or. lbound(DPRES,3) /= 1 .or. ubound(DPRES,3) /= JA ) then
          !$acc exit data delete(DPRES)
          deallocate( DPRES )
       endif
    endif
    if ( .not. allocated(DPRES) ) then
       allocate( DPRES(KA,IA,JA) )
       !$acc enter data create(DPRES)
    endif
    if ( allocated(qflx_hi) ) then
       if ( lbound(qflx_hi,1) /= 1 .or. ubound(qflx_hi,1) /= KA .or. lbound(qflx_hi,2) /= 1 .or. ubound(qflx_hi,2) /= IA .or. lbound(qflx_hi,3) /= 1 .or. ubound(qflx_hi,3) /= JA .or. lbound(qflx_hi,4) /= 1 .or. ubound(qflx_hi,4) /= 3 ) then
          !$acc exit data delete(qflx_hi)
          deallocate( qflx_hi )
       endif
    endif
    if ( .not. allocated(qflx_hi) ) then
       allocate( qflx_hi(KA,IA,JA,3) )
       !$acc enter data create(qflx_hi)
    endif
#endif
    !$acc data create(POTT, DPRES, qflx_hi)

    IFS_OFF = 1
    JFS_OFF = 1
    if ( BND_W ) IFS_OFF = 0
    if ( BND_S ) JFS_OFF = 0

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    JJS = JS
    JJE = JE
    IIS = IS
    IIE = IE

    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch)

    !########################################################################
    ! continuity equation (total rho)
    !########################################################################

    KKS = KS-1
    if( BND_D ) KKS = KS
    KKE = KE
    if( BND_U ) KKE = KE-1

    !-----< update density >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             advcv = - ( MOMZ(k,i,j)-MOMZ(k-1,i,  j) ) * RCDZ(k)
             advch = - ( MOMX(k,i,j)-MOMX(k  ,i-1,j) ) * RCDX(i) &
                - ( MOMY(k,i,j)-MOMY(k  ,i,  j-1) ) * RCDY(j)
             DENS_RK(k,i,j) = DENS0(k,i,j) &
                + dtrk * ( ( advcv + advch ) &
                + DENS_t(k,i,j) )
          enddo
       enddo
    enddo
    !$omp end do

    call COMM_pack( DENS_RK(:,:,:), I_COMM_DENS_RK, recv_dir = dir_dens )

    !$omp end parallel

    call COMM_vars( DENS_RK(:,:,:), I_COMM_DENS_RK, recv_dir = dir_dens, pack=.false. )

    !########################################################################
    ! momentum equation (z)
    !########################################################################

    !-----< high order flux >-----

    ! at (x, y, z)
    ! note than z-index is added by -1
    call ATMOS_DYN_FVM_fluxZ_XYW( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), J33G, & ! (in)
       num_diff(:,:,:,I_MOMZ,ZDIR), & ! (in)
       CDZ, FDZ, dtrk, &
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, y, w)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYW( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_UYW), MAPF(:,:,:,I_UY), & ! (in)
       num_diff(:,:,:,I_MOMZ,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, v, w)
    call ATMOS_DYN_FVM_fluxY_XYW( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMZ, DENS, & ! (in)
       GSQRT(:,:,:,I_XVW), MAPF(:,:,:,I_XV), & ! (in)
       num_diff(:,:,:,I_MOMZ,YDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch,wdamp,div,pgft,buoyt)

    KKS = KS
    if( BND_D ) KKS = KS
    KKE = KE+1
    if( BND_U ) KKE = KE

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,wdamp,div,pgft,buoyt)
    do j = JJS-1, JJE+1
       do i = max(IIS-1,1), min(IIE+1,IA)
          do k = KKS, KKE
             DPRES(k,i,j) = DPRES0(k,i,j) + RT2P(k,i,j) * ( RHOT(k,i,j) - REF_rhot(k,i,j) )
          enddo
       enddo
    enddo
    !$omp end do

    !-----< update momentum (z) -----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,wdamp,div,pgft,buoyt)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE-KE_OFF
             ! pressure gradient force at (x, y, w)
             pgft = ( DPRES(k+1,i,j)-DPRES(k,i,j) ) * RFDZ(k) ! [x,y,z]
             ! buoyancy force at (x, y, w)
             buoyt = GRAV &
                * 0.5_RP * ( ( DENS(k+1,i,j)-REF_dens(k+1,i,j) ) &
                + ( DENS(k  ,i,j)-REF_dens(k  ,i,j) ) )

             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) &
                ) * RFDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k,i-1,j,XDIR) ) * RCDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k,i,j-1,YDIR) ) * RCDY(j)
             wdamp = - wdamp_coef(k) * MOMZ0(k,i,j)
             MOMZ_RK(k,i,j) = MOMZ0(k,i,j) &
                + dtrk * ( ( advcv + advch        &
                - pgft          & ! pressure gradient force
                - buoyt   )      & ! buoyancy force
                + wdamp                  & ! Rayleigh damping
                + MOMZ_t(k,i,j) )        ! physics tendency
             if ( ldiv ) then
                div = divdmp_coef / dtrk * FDZ(k) * ( DDIV(k+1,i,j)-DDIV(k,i,j) ) ! divergence damping
                MOMZ_RK(k,i,j) = MOMZ_RK(k,i,j) + dtrk * div
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present) private(k,advcv,advch,wdamp,div,pgft,buoyt)
       do j = JJS, JJE
          do i = IIS, IIE
             if( BND_D ) then
                MOMZ_RK(KS-1,i,j) = 0.0_RP
             endif
             if( BND_U ) then
                MOMZ_RK(KE  ,i,j) = 0.0_RP
             endif
          enddo
       enddo
       !$omp end do nowait
    endif

    !$omp barrier
    call COMM_pack( MOMZ_RK(:,:,:), I_COMM_MOMZ_RK, recv_dir = dir_momz )

    !$omp end parallel

    call COMM_vars( MOMZ_RK(:,:,:), I_COMM_MOMZ_RK, recv_dir = dir_momz, pack=.false. )

    !########################################################################
    ! momentum equation (x)
    !########################################################################

    !-----< high order flux >-----

    ! at (u, y, w)
    call ATMOS_DYN_FVM_fluxZ_UYZ( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_UYW), J33G, & ! (in)
       num_diff(:,:,:,I_MOMX,ZDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, y, z)
    ! note that x-index is added by -1
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_UYZ( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
       num_diff(:,:,:,I_MOMX,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, v, z)
    call ATMOS_DYN_FVM_fluxY_UYZ( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMX, DENS, & ! (in)
       GSQRT(:,:,:,I_UVZ), MAPF(:,:,1,I_UV), & ! (in)
       num_diff(:,:,:,I_MOMX,YDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,advcv,advch,div,pgft,cor)

    !-----< update momentum (x) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,div,pgft,cor)
    do j = JJS, JJE
       do i = IIS, min(IIE, IEH)
          !OCL NORECURRENCE
          do k = KS, KE
             ! pressure gradient force at (u, y, z)
             pgft = ( DPRES(k,i+1,j) - DPRES(k,i  ,j) & ! [x,y,z]
                ) * RFDX(i)
             ! advection
             advcv = - ( qflx_hi (k,i,j,ZDIR) - qflx_hi (k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RFDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             MOMX_RK(k,i,j) = MOMX0(k,i,j) &
                + dtrk * ( advcv + advch          & ! advection
                - pgft           & ! pressure gradient force
                + MOMX_t(k,i,j)        ) ! physics tendency
             if ( lcd ) then
                cor = 0.125_RP * ( CORIOLI(  i+1,j  )+CORIOLI(  i,j  ) ) & ! [x,y,z->u,y,z]
                               * ( MOMY   (k,i+1,j  )+MOMY   (k,i,j  ) &
                                 + MOMY   (k,i+1,j-1)+MOMY   (k,i,j-1) )   ! [x,v,z->u,y,z]
                div = divdmp_coef / dtrk * FDX(i) * ( DDIV(k,i+1,j)-DDIV(k,i,j) ) ! divergence damping
                MOMX_RK(k,i,j) = MOMX_RK(k,i,j) + dtrk * ( cor + div )
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    !$omp barrier
    call COMM_pack( MOMX_RK(:,:,:), I_COMM_MOMX_RK, recv_dir = dir_momx )

    !$omp end parallel

    call COMM_vars( MOMX_RK(:,:,:), I_COMM_MOMX_RK, recv_dir = dir_momx, pack=.false. )

    !########################################################################
    ! momentum equation (y)
    !########################################################################

    !-----< high order flux >-----

    ! at (x, v, w)
    call ATMOS_DYN_FVM_fluxZ_XVZ( qflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_XVW), J33G, & ! (in)
       num_diff(:,:,:,I_MOMY,ZDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, v, z)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XVZ( qflx_hi(:,:,:,XDIR), & ! (out)
       MOMX, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_UVZ), MAPF(:,:,:,I_UV), & ! (in)
       num_diff(:,:,:,I_MOMY,XDIR), & ! (in)
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U) ! (in)

    ! at (x, y, z)
    ! note that y-index is added by -1
    call ATMOS_DYN_FVM_fluxY_XVZ( qflx_hi(:,:,:,YDIR), & ! (out)
       MOMY, MOMY, DENS, & ! (in)
       GSQRT(:,:,:,I_XYZ), MAPF(:,:,:,I_XY), & ! (in)
       num_diff(:,:,:,I_MOMY,YDIR), & ! (in
       CDZ, TwoD, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)


    !$omp parallel private(i,j,k,advcv,advch,div,pgft,cor)

    !-----< update momentum (y) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch,div,pgft,cor)
    do j = JJS, min(JJE, JEH)
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             ! pressure gradient force at (x, v, z)
             pgft = ( DPRES(k,i,j+1) - DPRES(k,i,j) & ! [x,y,z]
                ) * RFDY(j)
             advcv = - ( qflx_hi(k,i,j,ZDIR) - qflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( qflx_hi(k,i,j,XDIR) - qflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                - ( qflx_hi(k,i,j,YDIR) - qflx_hi(k  ,i  ,j-1,YDIR) ) * RFDY(j)
             MOMY_RK(k,i,j) = MOMY0(k,i,j) &
                + dtrk * ( advcv + advch        & ! advection
                - pgft         & ! pressure gradient force
                + MOMY_t(k,i,j)      ) ! physics tendency
             if ( lcd ) then
                cor = - 0.125_RP * ( CORIOLI(  i  ,j+1)+CORIOLI(  i  ,j) ) & ! [x,y,z->x,v,z]
                                 * ( MOMX   (k,i  ,j+1)+MOMX   (k,i  ,j) &
                                   + MOMX   (k,i-1,j+1)+MOMX   (k,i-1,j) )   ! [u,y,z->x,v,z]
                div = divdmp_coef / dtrk * FDY(j) * ( DDIV(k,i,j+1)-DDIV(k,i,j) ) ! divergence damping
                MOMY_RK(k,i,j) = MOMY_RK(k,i,j) + dtrk * ( cor + div )
             endif
          enddo
       enddo
    enddo
    !$omp end do nowait

    !$omp barrier
    call COMM_pack( MOMY_RK(:,:,:), I_COMM_MOMY_RK, recv_dir = dir_momy )

    !$omp end parallel

    call COMM_vars( MOMY_RK(:,:,:), I_COMM_MOMY_RK, recv_dir = dir_momy, pack=.false. )

    !########################################################################
    ! Thermodynamic equation
    !########################################################################

    !$omp parallel private(i,j,k,KKS,KKE,advcv,advch)

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    !$omp do OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS-JHALO, JJE+JHALO
       do i = IIS-IHALO, IIE+IHALO
          do k = KKS, KKE
             POTT(k,i,j) = RHOT(k,i,j) / DENS(k,i,j)
          enddo
       enddo
    enddo
    !$omp end parallel

    !-----< high order flux >-----

    ! at (x, y, w)
    call ATMOS_DYN_FVM_fluxZ_XYZ( tflx_hi(:,:,:,ZDIR), & ! (out)
       MOMZ(:,:,:), POTT, GSQRT(:,:,:,I_XYW), & ! (in)
       num_diff(:,:,:,I_RHOT,ZDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (u, y, z)
    if ( .not. TwoD ) &
       call ATMOS_DYN_FVM_fluxX_XYZ( tflx_hi(:,:,:,XDIR), & ! (out)
       MOMX(:,:,:), POTT, GSQRT(:,:,:,I_UYZ), & ! (in)
       num_diff(:,:,:,I_RHOT,XDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    ! at (x, v, z)
    call ATMOS_DYN_FVM_fluxY_XYZ( tflx_hi(:,:,:,YDIR), & ! (out)
       MOMY(:,:,:), POTT, GSQRT(:,:,:,I_XVZ), & ! (in)
       num_diff(:,:,:,I_RHOT,YDIR), & ! (in)
       CDZ, & ! (in)
       IIS, IIE, JJS, JJE, &
       BND_D, BND_U ) ! (in)

    !-----< update rho*theta >-----

    !$omp parallel private(i,j,k,advcv,advch)

    !$omp do collapse(2) OMP_SCHEDULE_
    !$acc parallel loop async collapse(3) default(present) private(advcv,advch)
    do j = JJS, JJE
       do i = IIS, IIE
          !OCL NORECURRENCE
          do k = KS, KE
             advcv = - ( tflx_hi(k,i,j,ZDIR) - tflx_hi(k-1,i  ,j  ,ZDIR) ) * RCDZ(k)
             advch = - ( tflx_hi(k,i,j,XDIR) - tflx_hi(k  ,i-1,j  ,XDIR) ) * RCDX(i) &
                - ( tflx_hi(k,i,j,YDIR) - tflx_hi(k  ,i  ,j-1,YDIR) ) * RCDY(j)
             RHOT_RK(k,i,j) = RHOT0(k,i,j) &
                + dtrk * ( ( advcv + advch ) &
                + RHOT_t(k,i,j) )
          enddo
       enddo
    enddo

    !$omp barrier
    call COMM_pack( RHOT_RK(:,:,:), I_COMM_RHOT_RK, recv_dir = dir_rhot )

    !$omp end parallel

    call COMM_vars( RHOT_RK(:,:,:), I_COMM_RHOT_RK, recv_dir = dir_rhot, pack=.false. )

#ifdef SCALE_CUDA
    if ( ATMOS_DYN_check_cuda ) &
       call ATMOS_DYN_Tstep_short_fvm_heve_cuda_compare( DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK, tflx_hi, &
                                                         DENS0, MOMZ0, MOMX0, MOMY0, RHOT0,                  &
                                                         DENS, MOMZ, MOMX, MOMY, RHOT,                       &
                                                         DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,             &
                                                         DPRES0, RT2P, CORIOLI, wdamp_coef, divdmp_coef, DDIV, &
                                                         CDZ, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
                                                         J33G, REF_dens, REF_rhot, dtrk                      )
#endif

    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp_comm

end module scale_atmos_dyn_tstep_short_fvm_heve
