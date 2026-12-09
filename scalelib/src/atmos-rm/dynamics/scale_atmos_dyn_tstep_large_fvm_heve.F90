!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics
!!
!! @par Description
!!          HEVE FVM scheme for large time step in Atmospheric dynamical process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn_tstep_large_fvm_heve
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
  public :: ATMOS_DYN_Tstep_large_fvm_heve_setup
  public :: ATMOS_DYN_Tstep_large_fvm_heve_finalize
  public :: ATMOS_DYN_Tstep_large_fvm_heve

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
  ! tendency
  real(RP), private, allocatable :: DENS_t(:,:,:)
  real(RP), private, allocatable :: MOMZ_t(:,:,:)
  real(RP), private, allocatable :: MOMX_t(:,:,:)
  real(RP), private, allocatable :: MOMY_t(:,:,:)
  real(RP), private, allocatable :: RHOT_t(:,:,:)
  real(RP), private, allocatable, target :: RHOQ_t(:,:,:,:)
  real(RP), private, allocatable, target :: ZERO(:,:,:)
  real(RP), private, pointer     :: RHOQ_tn(:,:,:)

  real(RP), private, allocatable :: DENS_damp(:,:,:)

  ! flux
  real(RP), private, allocatable, target :: mflx_av(:,:,:,:) ! rho * vel(x,y,z) * GSQRT / mapf

  ! for communication
  integer :: I_COMM_DENS
  integer :: I_COMM_MOMZ
  integer :: I_COMM_MOMX
  integer :: I_COMM_MOMY
  integer :: I_COMM_RHOT
  integer, allocatable :: I_COMM_PROG(:)

  integer :: I_COMM_DENS_LS
  integer :: I_COMM_MOMZ_LS
  integer :: I_COMM_MOMX_LS
  integer :: I_COMM_MOMY_LS
  integer :: I_COMM_RHOT_LS
  integer, allocatable :: I_COMM_PROG_LS(:)

  integer, allocatable :: I_COMM_QTRC(:)

  integer :: I_COMM_mflx(3)
  integer :: I_COMM_mflx_z
  integer :: I_COMM_mflx_x
  integer :: I_COMM_mflx_y

  logical :: dir_dens(26)
  logical :: dir_momz(26)
  logical :: dir_momx(26)
  logical :: dir_momy(26)
  logical :: dir_rhot(26)

  ! for history
  integer :: HIST_mflx(3)
  integer :: HIST_tflx(3)
  integer :: HIST_phys(5)
  integer :: HIST_damp(5)
  integer, allocatable :: HIST_qflx(:,:)
  integer, allocatable :: HIST_phys_QTRC(:)
  integer, allocatable :: HIST_damp_QTRC(:)

  ! for monitor
  real(RP), allocatable, target :: zero_x(:,:)
  real(RP), allocatable, target :: zero_y(:,:)
  integer :: MONIT_damp_mass
  integer :: MONIT_damp_qtot
  integer :: MONIT_mflx_west
  integer :: MONIT_mflx_east
  integer :: MONIT_mflx_south
  integer :: MONIT_mflx_north
  integer :: MONIT_qflx_west
  integer :: MONIT_qflx_east
  integer :: MONIT_qflx_south
  integer :: MONIT_qflx_north

  character(len=H_SHORT) :: EVAL_TYPE_NUMFILTER = 'TENDENCY'

  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_Tstep_large_fvm_heve_setup( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD,  &
       PRC_HAS_E, &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_S, &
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
    use scale_const, only: &
       OHM => CONST_OHM, &
       UNDEF => CONST_UNDEF
    use scale_comm_cartesC, only: &
       COMM_vars_init, &
       COMM_vars8_init
    use scale_file_history, only: &
       FILE_HISTORY_reg, &
       FILE_HISTORY_put
    use scale_monitor, only: &
       MONITOR_reg, &
       MONITOR_put
    implicit none

    ! MPI_RECV_INIT requires intent(inout)
    real(RP),               intent(inout) :: DENS(KA,IA,JA)
    real(RP),               intent(inout) :: MOMZ(KA,IA,JA)
    real(RP),               intent(inout) :: MOMX(KA,IA,JA)
    real(RP),               intent(inout) :: MOMY(KA,IA,JA)
    real(RP),               intent(inout) :: RHOT(KA,IA,JA)
    real(RP),               intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP),               intent(inout) :: PROG(KA,IA,JA,VA)

    integer :: iv, iq

    namelist /ATMOS_DYN_TSTEP_LARGE_FVM_HEVE/ &
      EVAL_TYPE_NUMFILTER

    integer :: ierr
    !---------------------------------------------------------------------------

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=ATMOS_DYN_TSTEP_LARGE_FVM_HEVE,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'Not appropriate names in namelist ATMOS_DYN_TSTEP_LARGE_FVM_HEVE. Check!'
       call PRC_abort
    endif
    LOG_NML(ATMOS_DYN_TSTEP_LARGE_FVM_HEVE)

    select case( EVAL_TYPE_NUMFILTER )
    case( 'TENDENCY', 'FILTER' )
    case default
      LOG_ERROR("ATMOS_DYN_Tstep_large_fvm_heve_setup",*) 'The specfied value of EVAL_TYPE_NUMFILTER is not appropriate. Check!'
      call PRC_abort
    end select
    !--

    allocate( DENS_t(KA,IA,JA) )
    allocate( MOMZ_t(KA,IA,JA) )
    allocate( MOMX_t(KA,IA,JA) )
    allocate( MOMY_t(KA,IA,JA) )
    allocate( RHOT_t(KA,IA,JA) )
    allocate( RHOQ_t(KA,IA,JA,QA) )

    allocate( DENS_damp(KA,IA,JA) )

    allocate( mflx_av(KA,IA,JA,3) )

    allocate( I_COMM_PROG    (max(VA,1)) )
    allocate( I_COMM_QTRC(QA) )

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

    I_COMM_DENS = 1
    I_COMM_MOMZ = 2
    I_COMM_MOMX = 3
    I_COMM_MOMY = 4
    I_COMM_RHOT = 5
    call COMM_vars_init( 'DENS', DENS, I_COMM_DENS, recv_dir = dir_dens )
    call COMM_vars_init( 'MOMZ', MOMZ, I_COMM_MOMZ, recv_dir = dir_momz )
    call COMM_vars_init( 'MOMX', MOMX, I_COMM_MOMX, recv_dir = dir_momx )
    call COMM_vars_init( 'MOMY', MOMY, I_COMM_MOMY, recv_dir = dir_momy )
    call COMM_vars_init( 'RHOT', RHOT, I_COMM_RHOT, recv_dir = dir_rhot )
    do iv = 1, VA
       I_COMM_PROG(iv) = 5 + iv
       call COMM_vars8_init( 'PROG', PROG(:,:,:,iv), I_COMM_PROG(iv) )
    end do

    I_COMM_DENS_LS = 1
    call COMM_vars8_init( 'DENS', DENS, I_COMM_DENS_LS )
    do iv = 1, VA
       I_COMM_PROG(iv) = 5 + iv
       call COMM_vars8_init( 'PROG', PROG(:,:,:,iv), I_COMM_PROG_LS(iv) )
    end do

    do iq = 1, QA
       I_COMM_QTRC(iq) = 5 + VA + iq
       call COMM_vars8_init( 'QTRC',   QTRC  (:,:,:,iq), I_COMM_QTRC(iq) )
    end do

    I_COMM_mflx(1) = 2
    I_COMM_mflx(2) = 3
    I_COMM_mflx(3) = 4
    call COMM_vars8_init( (/'mflx_Z', 'mflx_X', 'mflx_Y'/), mflx_av(:,:,:,:), I_COMM_mflx )

    allocate( ZERO(KA,IA,JA) )
    ZERO(:,:,:) = 0.0_RP

    mflx_av(:,:,:,:) = UNDEF
    if ( PRC_TwoD ) then
       mflx_av(:,:,:,XDIR) = 0.0_RP
    end if


    ! history
    call FILE_HISTORY_reg( 'ZFLX_MOM', 'momentum flux of z-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(1),                                          & ! [OUT]
                           dim_type='ZHXY'                                        ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_MOM', 'momentum flux of x-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(2),                                          & ! [OUT]
                           dim_type='ZXHY'                                        ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_MOM', 'momentum flux of y-direction', 'kg/m2/s', & ! [IN]
                           HIST_mflx(3),                                          & ! [OUT]
                           dim_type='ZXYH'                                        ) ! [IN]

    call FILE_HISTORY_reg( 'ZFLX_RHOT', 'potential temperature flux of z-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(1),                                                          & ! [OUT]
                           dim_type='ZHXY'                                                        ) ! [IN]
    call FILE_HISTORY_reg( 'XFLX_RHOT', 'potential temperature flux of x-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(2),                                                          & ! [OUT]
                           dim_type='ZXHY'                                                        ) ! [IN]
    call FILE_HISTORY_reg( 'YFLX_RHOT', 'potential temperature flux of y-direction', 'K*kg/m2/s', & ! [IN]
                           HIST_tflx(3),                                                          & ! [OUT]
                           dim_type='ZXYH'                                                        ) ! [IN]

    call FILE_HISTORY_reg( 'DENS_t_phys', 'tendency of dencity due to physics', 'kg/m3/s', & ! [IN]
                           HIST_phys(1)                                                    ) ! [OUT]
    call FILE_HISTORY_reg( 'MOMZ_t_phys', 'tendency of momentum z due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(2),                                                       & ! [OUT]
                           dim_type='ZHXY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMX_t_phys', 'tendency of momentum x due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(3),                                                       & ! [OUT]
                           dim_type='ZXHY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMY_t_phys', 'tendency of momentum y due to physics', 'kg/m2/s2', & ! [IN]
                           HIST_phys(4),                                                       & ! [OUT]
                           dim_type='ZXYH'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'RHOT_t_phys', 'tendency of rho*theta temperature due to physics', 'K*kg/m3/s', & ! [IN]
                           HIST_phys(5)                                                                    ) ! [OUT]

    call FILE_HISTORY_reg( 'DENS_t_damp', 'tendency of dencity due to damping', 'kg/m3/s', & ! [IN]
                           HIST_damp(1)                                                    ) ! [OUT]
    call FILE_HISTORY_reg( 'MOMZ_t_damp', 'tendency of momentum z due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(2),                                                       & ! [OUT]
                           dim_type='ZHXY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMX_t_damp', 'tendency of momentum x due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(3),                                                       & ! [OUT]
                           dim_type='ZXHY'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'MOMY_t_damp', 'tendency of momentum y due to damping', 'kg/m2/s2', & ! [IN]
                           HIST_damp(4),                                                       & ! [OUT]
                           dim_type='ZXYH'                                                     ) ! [IN]
    call FILE_HISTORY_reg( 'RHOT_t_damp', 'tendency of rho*theta temperature due to damping', 'K kg/m3/s', & ! [IN]
                           HIST_damp(5)                                                                    ) ! [OUT]

    allocate( HIST_qflx(3,QA) )
    allocate( HIST_phys_QTRC(QA) )
    allocate( HIST_damp_QTRC(QA) )
    do iq = 1, QA
       call FILE_HISTORY_reg( 'ZFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of z-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(1,iq),                                                                          & ! [OUT]
                              dim_type='ZHXY'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( 'XFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of x-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(2,iq),                                                                          & ! [OUT]
                              dim_type='ZXHY'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( 'YFLX_'//trim(TRACER_NAME(iq)), trim(TRACER_NAME(iq))//' flux of y-direction', 'kg/m2/s', & ! [IN]
                              HIST_qflx(3,iq),                                                                          & ! [OUT]
                              dim_type='ZXYH'                                                                           ) ! [IN]
       call FILE_HISTORY_reg( trim(TRACER_NAME(iq))//'_t_phys', 'tendency of '//trim(TRACER_NAME(iq))//' due to physics', 'kg/m3/s', &
                              HIST_phys_QTRC(iq) )
       call FILE_HISTORY_reg( trim(TRACER_NAME(iq))//'_t_damp', 'tendency of '//trim(TRACER_NAME(iq))//' due to damping', 'kg/m3/s', &
                              HIST_damp_QTRC(iq) )
    end do

    ! for history at t=0
    do iv = 1, 3
       call FILE_HISTORY_put( HIST_mflx(iv), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_tflx(iv), ZERO(:,:,:) )
    end do
    do iv = 1, 5
       call FILE_HISTORY_put( HIST_phys(iv), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_damp(iv), ZERO(:,:,:) )
    end do
    do iq = 1, QA
       do iv = 1, 3
          call FILE_HISTORY_put( HIST_qflx(iv,iq), ZERO(:,:,:) )
       end do
       call FILE_HISTORY_put( HIST_phys_QTRC(iq), ZERO(:,:,:) )
       call FILE_HISTORY_put( HIST_damp_QTRC(iq), ZERO(:,:,:) )
    end do


    ! for monitor
    allocate( zero_x(KA,JA) )
    allocate( zero_y(KA,IA) )
    zero_x(:,:) = 0.0_RP
    zero_y(:,:) = 0.0_RP

    call MONITOR_reg( "MASSTND_DAMP", "mass tendency by the damping", "kg", & ! [IN]
                      MONIT_damp_mass,                                      & ! [OUT]
                      is_tendency=.true.                                    ) ! [IN]

    call MONITOR_reg( "MASSFLX_WEST",  "mass flux at the western boundary",  "kg", & ! [IN]
                      MONIT_mflx_west,                                             & ! [OUT]
                      dim_type="ZY-W", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_EAST",  "mass flux at the eastern boundary",  "kg", & ! [IN]
                      MONIT_mflx_east,                                             & ! [OUT]
                      dim_type="ZY-E", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_SOUTH", "mass flux at the southern boundary", "kg", & ! [IN]
                      MONIT_mflx_south,                                            & ! [OUT]
                      dim_type="ZX-S", is_tendency=.true.                          ) ! [IN]
    call MONITOR_reg( "MASSFLX_NORTH", "mass flux at the northern boundary", "kg", & ! [IN]
                      MONIT_mflx_north,                                            & ! [OUT]
                      dim_type="ZX-N", is_tendency=.true.                          ) ! [IN]

    call MONITOR_reg( "QTOTTND_DAMP", "water mass tendency by the damping", "kg", & ! [IN]
                      MONIT_damp_qtot,                                            & ! [OUT]
                      is_tendency=.true.                                          ) ! [IN]

    call MONITOR_reg( "QTOTFLX_WEST",  "water mass flux at the western boundary",  "kg", & ! [IN]
                      MONIT_qflx_west,                                                   & ! [OUT]
                      dim_type="ZY-W", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_EAST",  "water mass flux at the eastern boundary",  "kg", & ! [IN]
                      MONIT_qflx_east,                                                   & ! [OUT]
                      dim_type="ZY-E", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_SOUTH", "water mass flux at the southern boundary", "kg", & ! [IN]
                      MONIT_qflx_south,                                                  & ! [OUT]
                      dim_type="ZX-S", is_tendency=.true.                                ) ! [IN]
    call MONITOR_reg( "QTOTFLX_NORTH", "water mass flux at the northern boundary", "kg", & ! [IN]
                      MONIT_qflx_north,                                                  & ! [OUT]
                      dim_type="ZX-N", is_tendency=.true.                                ) ! [IN]

    ! at t=0
    call MONITOR_put( MONIT_damp_mass,  ZERO(:,:,:) )
    call MONITOR_put( MONIT_mflx_west,  zero_x(:,:) )
    call MONITOR_put( MONIT_mflx_east,  zero_x(:,:) )
    call MONITOR_put( MONIT_mflx_south, zero_y(:,:) )
    call MONITOR_put( MONIT_mflx_north, zero_y(:,:) )

    call MONITOR_put( MONIT_damp_qtot,  ZERO(:,:,:) )
    call MONITOR_put( MONIT_qflx_west,  zero_x(:,:) )
    call MONITOR_put( MONIT_qflx_east,  zero_x(:,:) )
    call MONITOR_put( MONIT_qflx_south, zero_y(:,:) )
    call MONITOR_put( MONIT_qflx_north, zero_y(:,:) )

    !$acc enter data create(DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t, DENS_damp) &
    !$acc            copyin(mflx_av, ZERO)

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_Tstep_large_fvm_heve_finalize

    deallocate( DENS_t )
    deallocate( MOMZ_t )
    deallocate( MOMX_t )
    deallocate( MOMY_t )
    deallocate( RHOT_t )
    deallocate( RHOQ_t )

    deallocate( DENS_damp )

    deallocate( mflx_av )

    deallocate( I_COMM_PROG )
    deallocate( I_COMM_QTRC )

    deallocate( ZERO )

    deallocate( HIST_qflx )
    deallocate( HIST_phys_QTRC )
    deallocate( HIST_damp_QTRC )

    deallocate( zero_x )
    deallocate( zero_y )

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve_finalize

  !-----------------------------------------------------------------------------
  !> Dynamical Process
  subroutine ATMOS_DYN_Tstep_large_fvm_heve( &
       DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG,             &
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
       num_diff, num_diff_q,                                 &
       QTRC0,                                                &
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
       CORIOLI,                                              &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                         &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   &
       PHI, GSQRT,                                           &
       J13G, J23G, J33G, MAPF,                               &
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          &
       REF_dens, REF_pott, REF_qv, REF_pres,                 &
       BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD,       &
       ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 &
       ND_SFC_FACT, ND_USE_RS,                               &
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    &
       DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          &
       DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          &
       DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    &
       DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    &
       MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       &
       wdamp_coef, divdmp_coef,                              &
       FLAG_TRACER_SPLIT_TEND,                               &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       &
       FLAG_FCT_ALONG_STREAM, FLAG_FCT_ONLY_LOWER,           &
       USE_AVERAGE,                                          &
       I_QV,                                                 &
       DTLS, DTSS, Llast                                     )
    use scale_const, only: &
       EPS    => CONST_EPS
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
       COMM_vars, &
       COMM_vars8, &
       COMM_wait, &
       COMM_vars8_multi, &
       COMM_wait_multi, &
       COMM_vars8_multi4, &
       COMM_wait_multi4
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_prep_pres_linearization, &
       ATMOS_DYN_divergence
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_flux,   &
       ATMOS_DYN_FVM_numfilter_flux_q, &
       ATMOS_DYN_fvm_apply_numfilter
    use scale_file_history, only: &
       FILE_HISTORY_query, &
       FILE_HISTORY_put,   &
       FILE_HISTORY_set_disable
    use scale_monitor, only: &
       MONITOR_put
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_tinteg_short, &
       ATMOS_DYN_Tinteg_short_halo
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_tinteg_tracer
    use scale_spnudge, only: &
       SPNUDGE_uv,         &
       SPNUDGE_uv_divfree, &
       SPNUDGE_pt,         &
       SPNUDGE_qv,         &
       SPNUDGE_u_alpha,    &
       SPNUDGE_v_alpha,    &
       SPNUDGE_pt_alpha,   &
       SPNUDGE_qv_alpha,   &
       SPNUDGE_uv_lm,      &
       SPNUDGE_uv_mm,      &
       SPNUDGE_pt_lm,      &
       SPNUDGE_pt_mm,      &
       SPNUDGE_qv_lm,      &
       SPNUDGE_qv_mm
    use scale_dft, only: &
       DFT_g2g_divfree, &
       DFT_g2g
    implicit none

    real(RP), intent(inout) :: DENS(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ(KA,IA,JA)
    real(RP), intent(inout) :: MOMX(KA,IA,JA)
    real(RP), intent(inout) :: MOMY(KA,IA,JA)
    real(RP), intent(inout) :: RHOT(KA,IA,JA)
    real(RP), intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP), intent(inout) :: PROG(KA,IA,JA,VA)

    real(RP), intent(inout) :: DENS_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMZ_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMX_av(KA,IA,JA)
    real(RP), intent(inout) :: MOMY_av(KA,IA,JA)
    real(RP), intent(inout) :: RHOT_av(KA,IA,JA)
    real(RP), intent(inout) :: QTRC_av(KA,IA,JA,QA)

    real(RP), intent(inout)   :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(inout)   :: num_diff_q(KA,IA,JA,3)

    real(RP), intent(in)    :: QTRC0(KA,IA,JA,QA)

    real(RP), intent(in)    :: DENS_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOQ_tp(KA,IA,JA,QA)

    real(RP), intent(in)    :: CORIOLI(IA,JA)

    real(RP), intent(in)    :: CDZ (KA)
    real(RP), intent(in)    :: CDX (IA)
    real(RP), intent(in)    :: CDY (JA)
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

    real(RP), intent(in)    :: AQ_R   (QA)
    real(RP), intent(in)    :: AQ_CV  (QA)
    real(RP), intent(in)    :: AQ_CP  (QA)
    real(RP), intent(in)    :: AQ_MASS(QA)

    real(RP), intent(in)    :: REF_dens(KA,IA,JA)
    real(RP), intent(in)    :: REF_pott(KA,IA,JA)
    real(RP), intent(in)    :: REF_qv  (KA,IA,JA)
    real(RP), intent(in)    :: REF_pres(KA,IA,JA)   !< reference pressure

    logical,  intent(in)    :: BND_W
    logical,  intent(in)    :: BND_E
    logical,  intent(in)    :: BND_S
    logical,  intent(in)    :: BND_N
    logical,  intent(in)    :: BND_D
    logical,  intent(in)    :: BND_U
    logical,  intent(in)    :: TwoD

    real(RP), intent(in)    :: ND_COEF
    real(RP), intent(in)    :: ND_COEF_Q
    integer,  intent(in)    :: ND_LAPLACIAN_NUM
    real(RP), intent(in)    :: ND_SFC_FACT
    logical,  intent(in)    :: ND_USE_RS

    integer,  intent(in)    :: BND_QA
    integer,  intent(in)    :: BND_IQ(QA)
    real(RP), intent(in)    :: BND_SMOOTHER_FACT

    real(RP), intent(in)    :: DAMP_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_QTRC(KA,IA,JA,BND_QA)

    real(RP), intent(in)    :: DAMP_alpha_DENS(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELZ(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELX(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_VELY(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_POTT(KA,IA,JA)
    real(RP), intent(in)    :: DAMP_alpha_QTRC(KA,IA,JA,BND_QA)
    real(RP), intent(in)    :: MFLUX_OFFSET_X(KA,JA,2)
    real(RP), intent(in)    :: MFLUX_OFFSET_Y(KA,IA,2)

    real(RP), intent(in)    :: wdamp_coef(KA)
    real(RP), intent(in)    :: divdmp_coef

    logical,  intent(in)    :: FLAG_TRACER_SPLIT_TEND
    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_TRACER
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
    logical,  intent(in)    :: FLAG_FCT_ONLY_LOWER

    logical,  intent(in)    :: USE_AVERAGE

    integer,  intent(in)    :: I_QV

    real(DP), intent(in)    :: DTLS
    real(DP), intent(in)    :: DTSS
    logical , intent(in)    :: Llast

    ! for time integartion
#ifdef _OPENACC
    real(RP), allocatable, save :: DENS00(:,:,:)
#else
    real(RP) :: DENS00(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: qflx(:,:,:,:)
#else
    real(RP) :: qflx(KA,IA,JA,3)
#endif

    ! diagnostic variables
#ifdef _OPENACC
    real(RP), allocatable, save :: DDIV(:,:,:)
#else
    real(RP) :: DDIV(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: DPRES0(:,:,:)
#else
    real(RP) :: DPRES0(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: RT2P(:,:,:)
#else
    real(RP) :: RT2P(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: REF_rhot(:,:,:)
#else
    real(RP) :: REF_rhot(KA,IA,JA)
#endif

#ifdef _OPENACC
    real(RP), allocatable, save :: DENS_tq(:,:,:)
#else
    real(RP) :: DENS_tq(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: diff(:,:,:)
#else
    real(RP) :: diff(KA,IA,JA)
#endif
    real(RP) :: damp
    real(RP) :: mass_iq ! TRACER_MASS(iq)

#ifdef _OPENACC
    real(RP), allocatable, save :: tflx(:,:,:,:)
#else
    real(RP) :: tflx(KA,IA,JA,3)
#endif

    ! For tracer advection
#ifdef _OPENACC
    real(RP), allocatable, save :: mflx(:,:,:,:)
#else
    real(RP) :: mflx(KA,IA,JA,3)
#endif

    real(RP) :: dtl
    real(RP) :: dts
    integer  :: nstep

    ! for history
    logical :: do_put

    ! for monitor
    real(RP), target  :: qflx_west (KA,JA)
    real(RP), target  :: qflx_east (KA,JA)
    real(RP), target  :: qflx_south(KA,IA)
    real(RP), target  :: qflx_north(KA,IA)
    logical :: MONIT_lateral_flag(3)

    logical  :: last
    integer  :: KE_OFF
    integer  :: i, j, k, iq, iqb, step
    integer  :: iv
    integer  :: n

    !---------------------------------------------------------------------------

#ifdef _OPENACC
    ! work arrays kept on the device between calls
    if ( allocated(DENS00) ) then
       if ( lbound(DENS00,1) /= 1 .or. ubound(DENS00,1) /= KA .or. lbound(DENS00,2) /= 1 .or. ubound(DENS00,2) /= IA .or. lbound(DENS00,3) /= 1 .or. ubound(DENS00,3) /= JA ) then
          !$acc exit data delete(DENS00)
          deallocate( DENS00 )
       endif
    endif
    if ( .not. allocated(DENS00) ) then
       allocate( DENS00(KA,IA,JA) )
       !$acc enter data create(DENS00)
    endif
    if ( allocated(qflx) ) then
       if ( lbound(qflx,1) /= 1 .or. ubound(qflx,1) /= KA .or. lbound(qflx,2) /= 1 .or. ubound(qflx,2) /= IA .or. lbound(qflx,3) /= 1 .or. ubound(qflx,3) /= JA .or. lbound(qflx,4) /= 1 .or. ubound(qflx,4) /= 3 ) then
          !$acc exit data delete(qflx)
          deallocate( qflx )
       endif
    endif
    if ( .not. allocated(qflx) ) then
       allocate( qflx(KA,IA,JA,3) )
       !$acc enter data create(qflx)
    endif
    if ( allocated(DDIV) ) then
       if ( lbound(DDIV,1) /= 1 .or. ubound(DDIV,1) /= KA .or. lbound(DDIV,2) /= 1 .or. ubound(DDIV,2) /= IA .or. lbound(DDIV,3) /= 1 .or. ubound(DDIV,3) /= JA ) then
          !$acc exit data delete(DDIV)
          deallocate( DDIV )
       endif
    endif
    if ( .not. allocated(DDIV) ) then
       allocate( DDIV(KA,IA,JA) )
       !$acc enter data create(DDIV)
    endif
    if ( allocated(DPRES0) ) then
       if ( lbound(DPRES0,1) /= 1 .or. ubound(DPRES0,1) /= KA .or. lbound(DPRES0,2) /= 1 .or. ubound(DPRES0,2) /= IA .or. lbound(DPRES0,3) /= 1 .or. ubound(DPRES0,3) /= JA ) then
          !$acc exit data delete(DPRES0)
          deallocate( DPRES0 )
       endif
    endif
    if ( .not. allocated(DPRES0) ) then
       allocate( DPRES0(KA,IA,JA) )
       !$acc enter data create(DPRES0)
    endif
    if ( allocated(RT2P) ) then
       if ( lbound(RT2P,1) /= 1 .or. ubound(RT2P,1) /= KA .or. lbound(RT2P,2) /= 1 .or. ubound(RT2P,2) /= IA .or. lbound(RT2P,3) /= 1 .or. ubound(RT2P,3) /= JA ) then
          !$acc exit data delete(RT2P)
          deallocate( RT2P )
       endif
    endif
    if ( .not. allocated(RT2P) ) then
       allocate( RT2P(KA,IA,JA) )
       !$acc enter data create(RT2P)
    endif
    if ( allocated(REF_rhot) ) then
       if ( lbound(REF_rhot,1) /= 1 .or. ubound(REF_rhot,1) /= KA .or. lbound(REF_rhot,2) /= 1 .or. ubound(REF_rhot,2) /= IA .or. lbound(REF_rhot,3) /= 1 .or. ubound(REF_rhot,3) /= JA ) then
          !$acc exit data delete(REF_rhot)
          deallocate( REF_rhot )
       endif
    endif
    if ( .not. allocated(REF_rhot) ) then
       allocate( REF_rhot(KA,IA,JA) )
       !$acc enter data create(REF_rhot)
    endif
    if ( allocated(DENS_tq) ) then
       if ( lbound(DENS_tq,1) /= 1 .or. ubound(DENS_tq,1) /= KA .or. lbound(DENS_tq,2) /= 1 .or. ubound(DENS_tq,2) /= IA .or. lbound(DENS_tq,3) /= 1 .or. ubound(DENS_tq,3) /= JA ) then
          !$acc exit data delete(DENS_tq)
          deallocate( DENS_tq )
       endif
    endif
    if ( .not. allocated(DENS_tq) ) then
       allocate( DENS_tq(KA,IA,JA) )
       !$acc enter data create(DENS_tq)
    endif
    if ( allocated(diff) ) then
       if ( lbound(diff,1) /= 1 .or. ubound(diff,1) /= KA .or. lbound(diff,2) /= 1 .or. ubound(diff,2) /= IA .or. lbound(diff,3) /= 1 .or. ubound(diff,3) /= JA ) then
          !$acc exit data delete(diff)
          deallocate( diff )
       endif
    endif
    if ( .not. allocated(diff) ) then
       allocate( diff(KA,IA,JA) )
       !$acc enter data create(diff)
    endif
    if ( allocated(tflx) ) then
       if ( lbound(tflx,1) /= 1 .or. ubound(tflx,1) /= KA .or. lbound(tflx,2) /= 1 .or. ubound(tflx,2) /= IA .or. lbound(tflx,3) /= 1 .or. ubound(tflx,3) /= JA .or. lbound(tflx,4) /= 1 .or. ubound(tflx,4) /= 3 ) then
          !$acc exit data delete(tflx)
          deallocate( tflx )
       endif
    endif
    if ( .not. allocated(tflx) ) then
       allocate( tflx(KA,IA,JA,3) )
       !$acc enter data create(tflx)
    endif
    if ( allocated(mflx) ) then
       if ( lbound(mflx,1) /= 1 .or. ubound(mflx,1) /= KA .or. lbound(mflx,2) /= 1 .or. ubound(mflx,2) /= IA .or. lbound(mflx,3) /= 1 .or. ubound(mflx,3) /= JA .or. lbound(mflx,4) /= 1 .or. ubound(mflx,4) /= 3 ) then
          !$acc exit data delete(mflx)
          deallocate( mflx )
       endif
    endif
    if ( .not. allocated(mflx) ) then
       allocate( mflx(KA,IA,JA,3) )
       !$acc enter data create(mflx)
    endif
#endif
    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG, &
    !$acc           DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, num_diff, num_diff_q) &
    !$acc      copyin(QTRC0, DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, CORIOLI, &
    !$acc             CDZ, CDX, CDY, FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, &
    !$acc             PHI, GSQRT, J13G, J23G, MAPF, AQ_R, AQ_CV, AQ_CP, AQ_MASS, &
    !$acc             REF_dens, REF_pott, REF_qv, REF_pres, &
    !$acc             DAMP_DENS, DAMP_VELZ, DAMP_VELX, DAMP_VELY, DAMP_POTT, DAMP_QTRC, &
    !$acc             DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX, DAMP_alpha_VELY, DAMP_alpha_POTT, &
    !$acc             DAMP_alpha_QTRC, MFLUX_OFFSET_X, MFLUX_OFFSET_Y, wdamp_coef) &
    !$acc      create(DENS00, qflx, DDIV, DPRES0, RT2P, REF_rhot, DENS_tq, diff, tflx, mflx) async

    call PROF_rapstart("DYN_Large_Preparation", 2)

    dts   = real(DTSS, kind=RP)            ! short time step
    dtl   = real(DTLS, kind=RP)            ! large time step
    nstep = ceiling( ( dtl - eps ) / dts )
    dts   = dtl / nstep                    ! dts is divisor of dtl and smaller or equal to dtss

    MONIT_lateral_flag(ZDIR) = .false.
    MONIT_lateral_flag(XDIR) = MONIT_mflx_west > 0 .or. MONIT_mflx_east > 0
    MONIT_lateral_flag(YDIR) = MONIT_mflx_south > 0 .or. MONIT_mflx_north > 0

#ifdef DEBUG
    LOG_INFO("ATMOS_DYN_Tstep_large_fvm_heve",*)                         'Dynamics large time step'
    LOG_INFO_CONT('(1x,A,F0.2,A,F0.2,A,I0)') &
    '-> DT_large, DT_small, DT_large/DT_small : ', dtl, ', ', dts, ', ', nstep

    DENS00  (:,:,:) = UNDEF
#endif

!OCL XFILL
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       DENS00(k,i,j) = DENS(k,i,j)
    end do
    end do
    end do

    !- prepare some variables for pressure linearization
    call ATMOS_DYN_prep_pres_linearization( &
       DPRES0, RT2P, REF_rhot,                            & ! (out)
       RHOT, QTRC, REF_pres, AQ_R, AQ_CV, AQ_CP, AQ_MASS, & ! (in)
       BND_D, BND_U                                       ) ! (in)

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    call PROF_rapend  ("DYN_Large_Preparation", 2)

    !###########################################################################
    ! Update DENS,MONZ,MOMX,MOMY,MOMZ,RHOT
    !###########################################################################

    call PROF_rapstart("DYN_Large_Tendency", 2)

    !OCL XFILL
    !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(3) default(present)
    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       DENS_tq(k,i,j) = 0.0_RP
    end do
    end do
    end do

    do iq = 1, QA

       iqb = BND_IQ(iq)
       mass_iq = TRACER_MASS(iq)

       if ( iqb > 0 ) then

          !$omp parallel do OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k,damp)
          !$acc parallel loop async collapse(3) default(present) private(damp)
          do j = JS, JE+1
             do i = IS, IE+1
                do k = KS, KE+1-KE_OFF
                   damp = - DAMP_alpha_QTRC(k,i,j,iqb) * ( QTRC(k,i,j,iq) - DAMP_QTRC(k,i,j,iqb) ) * DENS00(k,i,j)
                   RHOQ_t(k,i,j,iq) = RHOQ_tp(k,i,j,iq) + damp
                   DENS_tq(k,i,j) = DENS_tq(k,i,j) + damp * mass_iq ! only for mass tracer
                enddo
             enddo
          enddo

       else

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !OCL XFILL
          !$acc parallel loop async collapse(3) default(present)
          do j = JS, JE
             do i = IS, IE
                do k = KS, KE
                   RHOQ_t(k,i,j,iq) = RHOQ_tp(k,i,j,iq)
                enddo
             enddo
          enddo

       end if

    end do

    call PROF_rapend  ("DYN_Large_Tendency", 2)

    do step = 1, nstep

       !-----< prepare tendency >-----

       call PROF_rapstart("DYN_Large_Tendency", 2)

       !$omp parallel do OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,k)
       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE+1
          do i = IS, IE+1
             do k = KS, KE+1-KE_OFF
                DENS_damp(k,i,j) = - DAMP_alpha_DENS(k,i,j) * ( DENS(k,i,j) - DAMP_DENS(k,i,j) ) &
                   + DENS_tq(k,i,j) * ( 0.5_RP - sign( 0.5_RP, DAMP_alpha_DENS(k,i,j)-EPS ) ) ! density change due to rayleigh damping for tracers
             enddo
          enddo
       enddo

#ifdef _OPENACC
       ! the same updates with k innermost (coalesced on the GPU)
       !$acc parallel loop async collapse(3) default(present) private(damp)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          DENS_t(k,i,j) = DENS_tp(k,i,j) + DENS_damp(k,i,j)

          if ( k <= KE-KE_OFF ) then
             damp = - DAMP_alpha_VELZ(k,i,j) * ( MOMZ(k,i,j) - DAMP_VELZ(k,i,j) * ( DENS(k,i,j)+DENS(k+1,i,j) ) * 0.5_RP )
             MOMZ_t(k,i,j) = MOMZ_tp(k,i,j) &
                + ( DENS_damp(k,i,j) + DENS_damp(k+1,i,j) ) * MOMZ(k,i,j) / ( DENS(k,i,j) + DENS(k+1,i,j) ) &
                + damp
          endif
          if( BND_U .and. k == KE ) then
             MOMZ_t(KE  ,i,j) = 0.0_RP
          endif

          damp = - DAMP_alpha_VELX(k,i,j) * ( MOMX(k,i,j) - DAMP_VELX(k,i,j) * ( DENS(k,i,j)+DENS(k,i+1,j) ) * 0.5_RP )
          MOMX_t(k,i,j) = MOMX_tp(k,i,j) &
             + ( DENS_damp(k,i,j) + DENS_damp(k,i+1,j) ) * MOMX(k,i,j) / ( DENS(k,i,j) + DENS(k,i+1,j) ) &
             + damp

          damp = - DAMP_alpha_VELY(k,i,j) * ( MOMY(k,i,j) - DAMP_VELY(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP )
          MOMY_t(k,i,j) = MOMY_tp(k,i,j) &
             + ( DENS_damp(k,i,j) + DENS_damp(k,i,j+1) ) * MOMY(k,i,j) / ( DENS(k,i,j) + DENS(k,i,j+1) ) &
             + damp

          damp = - DAMP_alpha_POTT(k,i,j) * ( RHOT(k,i,j) - DAMP_POTT(k,i,j) * DENS(k,i,j) )
          RHOT_t(k,i,j) = RHOT_tp(k,i,j) &
             + DENS_damp(k,i,j) * RHOT(k,i,j) / DENS(k,i,j) &
             + damp
       enddo
       enddo
       enddo
#else
       !$omp parallel do OMP_SCHEDULE_ collapse(2) &
       !$omp private(i,j,k,damp)
       !$acc parallel loop async collapse(2) default(present) private(k,damp)
       do j = JS, JE
          do i = IS, IE

             do k = KS, KE
                DENS_t(k,i,j) = DENS_tp(k,i,j) + DENS_damp(k,i,j)
             enddo

             do k = KS, KE-KE_OFF
                damp = - DAMP_alpha_VELZ(k,i,j) * ( MOMZ(k,i,j) - DAMP_VELZ(k,i,j) * ( DENS(k,i,j)+DENS(k+1,i,j) ) * 0.5_RP )
                MOMZ_t(k,i,j) = MOMZ_tp(k,i,j) &
                   + ( DENS_damp(k,i,j) + DENS_damp(k+1,i,j) ) * MOMZ(k,i,j) / ( DENS(k,i,j) + DENS(k+1,i,j) ) &
                   + damp
             enddo
             if( BND_U ) then
                MOMZ_t(KE  ,i,j) = 0.0_RP
             endif

             do k = KS, KE
                damp = - DAMP_alpha_VELX(k,i,j) * ( MOMX(k,i,j) - DAMP_VELX(k,i,j) * ( DENS(k,i,j)+DENS(k,i+1,j) ) * 0.5_RP )
                MOMX_t(k,i,j) = MOMX_tp(k,i,j) &
                   + ( DENS_damp(k,i,j) + DENS_damp(k,i+1,j) ) * MOMX(k,i,j) / ( DENS(k,i,j) + DENS(k,i+1,j) ) &
                   + damp
             enddo

             do k = KS, KE
                damp = - DAMP_alpha_VELY(k,i,j) * ( MOMY(k,i,j) - DAMP_VELY(k,i,j) * ( DENS(k,i,j)+DENS(k,i,j+1) ) * 0.5_RP )
                MOMY_t(k,i,j) = MOMY_tp(k,i,j) &
                   + ( DENS_damp(k,i,j) + DENS_damp(k,i,j+1) ) * MOMY(k,i,j) / ( DENS(k,i,j) + DENS(k,i,j+1) ) &
                   + damp
             enddo

             do k = KS, KE
                damp = - DAMP_alpha_POTT(k,i,j) * ( RHOT(k,i,j) - DAMP_POTT(k,i,j) * DENS(k,i,j) )
                RHOT_t(k,i,j) = RHOT_tp(k,i,j) &
                   + DENS_damp(k,i,j) * RHOT(k,i,j) / DENS(k,i,j) &
                   + damp
             enddo

          enddo
       enddo
#endif

       call PROF_rapend  ("DYN_Large_Tendency", 2)

       ! the divergence for the divergence damping of the short steps
       if ( divdmp_coef > 0.0_RP ) then
          call ATMOS_DYN_divergence( DDIV,                          & ! (out)
                                     MOMZ, MOMX, MOMY,              & ! (in)
                                     GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                                     BND_D, BND_U, TwoD,            & ! (in)
                                     RCDZ, RCDX, RCDY, RFDZ, FDZ    ) ! (in)
       else if ( step == 1 ) then
          !$acc kernels async
          DDIV(:,:,:) = 0.0_RP
          !$acc end kernels
       endif

       !------------------------------------------------------------------------
       ! Start short time integration
       !------------------------------------------------------------------------

       call FILE_HISTORY_set_disable( .not. ( Llast .and. ( step==nstep ) ) )

       call PROF_rapstart("DYN_Short_Tinteg", 2)

       last = .false.
       !if( step==nstep ) last = .true.

       call ATMOS_DYN_tinteg_short( DENS, MOMZ, MOMX, MOMY, RHOT, PROG,             & ! (inout)
                                    mflx, tflx,                                     & ! (inout, out)
                                    DENS_t, MOMZ_t, MOMX_t, MOMY_t, RHOT_t,         & ! (in)
                                    DPRES0, RT2P, CORIOLI,                          & ! (in)
                                    num_diff, wdamp_coef, divdmp_coef, DDIV,        & ! (in)
                                    FLAG_FCT_MOMENTUM, FLAG_FCT_T,                  & ! (in)
                                    FLAG_FCT_ALONG_STREAM,                          & ! (in)
                                    CDZ, FDZ, FDX, FDY,                             & ! (in)
                                    RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,             & ! (in)
                                    PHI, GSQRT, J13G, J23G, J33G, MAPF,             & ! (in)
                                    REF_dens, REF_rhot,                             & ! (in)
                                    BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, TwoD, & ! (in)
                                    dts, last,                                      & ! (in)
                                    I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT ) ! (in)

       call PROF_rapend  ("DYN_Short_Tinteg", 2)

       if ( .not. ATMOS_DYN_Tinteg_short_halo ) then
          ! the halos of the new state, for the next short step (RK4 exchanges them in its last stage)
          call COMM_vars( DENS(:,:,:), I_COMM_DENS, recv_dir = dir_dens )
          call COMM_vars( MOMZ(:,:,:), I_COMM_MOMZ, recv_dir = dir_momz )
          call COMM_vars( MOMX(:,:,:), I_COMM_MOMX, recv_dir = dir_momx )
          call COMM_vars( MOMY(:,:,:), I_COMM_MOMY, recv_dir = dir_momy )
          call COMM_vars( RHOT(:,:,:), I_COMM_RHOT, recv_dir = dir_rhot )
          call COMM_wait( DENS(:,:,:), I_COMM_DENS, .false., recv_dir = dir_dens )
          call COMM_wait( MOMZ(:,:,:), I_COMM_MOMZ, .false., recv_dir = dir_momz )
          call COMM_wait( MOMX(:,:,:), I_COMM_MOMX, .false., recv_dir = dir_momx )
          call COMM_wait( MOMY(:,:,:), I_COMM_MOMY, .false., recv_dir = dir_momy )
          call COMM_wait( RHOT(:,:,:), I_COMM_RHOT, .false., recv_dir = dir_rhot )
       endif


       call FILE_HISTORY_set_disable( .false. )

       if ( USE_AVERAGE ) then

          if( step==1 ) then

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KS, KE
             DENS_av(k,i,j) = DENS(k,i,j) / nstep
             MOMZ_av(k,i,j) = MOMZ(k,i,j) / nstep
             MOMX_av(k,i,j) = MOMX(k,i,j) / nstep
             MOMY_av(k,i,j) = MOMY(k,i,j) / nstep
             RHOT_av(k,i,j) = RHOT(k,i,j) / nstep
          end do
          end do
          end do

          else

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KS, KE
             DENS_av(k,i,j) = DENS_av(k,i,j) + DENS(k,i,j) / nstep
             MOMZ_av(k,i,j) = MOMZ_av(k,i,j) + MOMZ(k,i,j) / nstep
             MOMX_av(k,i,j) = MOMX_av(k,i,j) + MOMX(k,i,j) / nstep
             MOMY_av(k,i,j) = MOMY_av(k,i,j) + MOMY(k,i,j) / nstep
             RHOT_av(k,i,j) = RHOT_av(k,i,j) + RHOT(k,i,j) / nstep
          end do
          end do
          end do

          endif
       endif

       if( step==1 ) then

       !$omp parallel
       do n = 1, 3
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JSB, JEB
       do i = ISB, IEB
       do k = KS, KE
          mflx_av(k,i,j,n) = mflx(k,i,j,n) / nstep
       end do
       end do
       end do
       !$omp end do nowait
       end do
       !$omp end parallel

       else

       !$omp parallel
       do n = 1, 3
       !$omp do OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JSB, JEB
       do i = ISB, IEB
       do k = KS, KE
          mflx_av(k,i,j,n) = mflx_av(k,i,j,n) + mflx(k,i,j,n) / nstep
       end do
       end do
       end do
       !$omp end do nowait
       end do
       !$omp end parallel

       endif

    enddo ! dynamical steps


    !###########################################################################
    ! Update Tracers
    !###########################################################################

    if( BND_D .or. BND_U ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present) private(k)
       do j  = JSB, JEB
       do i  = ISB, IEB
          ! explicit k loops: an array-section copy within DENS makes the GPU compiler allocate a
          ! temporary in every thread
          if( BND_D ) then
             do k = 1, KS-1
                DENS(k,i,j) = DENS(KS,i,j)
             enddo
          endif
          if( BND_U ) then
             do k = KE+1, KA
                DENS(k,i,j) = DENS(KE,i,j)
             enddo
          endif
       enddo
       enddo
    endif

#ifdef _OPENACC
    call COMM_vars8_multi( (/ I_COMM_DENS_LS, I_COMM_mflx(1), I_COMM_mflx(2), I_COMM_mflx(3) /), &
                           DENS, mflx_av(:,:,:,1), mflx_av(:,:,:,2), mflx_av(:,:,:,3) )
#else
    ! mflx_av is registered as one group (one persistent request for the three components)
    call COMM_vars8( DENS(:,:,:), I_COMM_DENS_LS )
    call COMM_vars8( mflx_av(:,:,:,:), I_COMM_mflx )
#endif
    do iv = 1, VA
       call COMM_vars8( PROG(:,:,:,iv), I_COMM_PROG_LS(iv) )
    end do

#ifdef _OPENACC
    call COMM_wait_multi( (/ I_COMM_DENS_LS, I_COMM_mflx(1), I_COMM_mflx(2), I_COMM_mflx(3) /), &
                          DENS, mflx_av(:,:,:,1), mflx_av(:,:,:,2), mflx_av(:,:,:,3), FILL_BND=.false. )
#else
    call COMM_wait ( DENS(:,:,:), I_COMM_DENS_LS, .false. )
    call COMM_wait ( mflx_av(:,:,:,:), I_COMM_mflx, .false. )
#endif
    do iv = 1, VA
       call COMM_wait ( PROG(:,:,:,iv), I_COMM_PROG_LS(iv), .false. )
    end do

#ifndef DRY

    !------------------------------------------------------------------------
    ! Update each tracer
    !------------------------------------------------------------------------

    do iq = 1, QA

       if ( TRACER_ADVC(iq) ) then

          call PROF_rapstart("DYN_Tracer_Tinteg", 2)

          if ( FLAG_TRACER_SPLIT_TEND ) then
             !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
             !$omp shared(KS,KE,IS,IE,JS,JE,iq,QTRC,RHOQ_t,DENS,dtl)
             !$acc parallel loop async collapse(3) default(present)
             do j = JS, JE
             do i = IS, IE
             do k = KS, KE
                QTRC(k,i,j,iq) = QTRC(k,i,j,iq) &
                               + RHOQ_t(k,i,j,iq) * dtl / DENS(k,i,j)
             end do
             end do
             end do
             RHOQ_tn => ZERO
          else
             RHOQ_tn => RHOQ_t(:,:,:,iq)
          end if

          call ATMOS_DYN_tinteg_tracer( &
               QTRC(:,:,:,iq),              & ! (inout)
               qflx(:,:,:,:),               & ! (out)
               QTRC0(:,:,:,iq), RHOQ_tn,    & ! (in)
               DENS00, DENS,                & ! (in)
               mflx_av, num_diff_q,         & ! (in)
               GSQRT, MAPF(:,:,:,I_XY),     & ! (in)
               CDZ, RCDZ, RCDX, RCDY,       & ! (in)
               BND_W, BND_E, BND_S, BND_N,  & ! (in)
               BND_D, BND_U,                & ! (in)
               TwoD,                        & ! (in)
               dtl,                         & ! (in)
               Llast .AND. FLAG_FCT_TRACER, & ! (in)
               FLAG_FCT_ALONG_STREAM,       & ! (in)
               FLAG_FCT_ONLY_LOWER,         & ! (in)
               I_COMM_QTRC(iq)              ) ! (in)

          call PROF_rapend  ("DYN_Tracer_Tinteg", 2)

       else

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             QTRC(k,i,j,iq) = ( QTRC0(k,i,j,iq) * DENS00(k,i,j) &
                              + RHOQ_t(k,i,j,iq) * dtl          ) / DENS(k,i,j)
          end do
          end do
          end do

       end if

    enddo ! scalar quantities loop

    ! all tracers are exchanged together (one pack and one unpack kernel on the GPU)
    call COMM_vars8_multi4( QTRC(:,:,:,1:QA), I_COMM_QTRC(1:QA) )
    call COMM_wait_multi4( QTRC(:,:,:,1:QA), I_COMM_QTRC(1:QA), .false. )

    do iq = 1, QA

       if ( USE_AVERAGE ) then
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = 1, JA
          do i = 1, IA
          do k = 1, KA
             QTRC_av(k,i,j,iq) = QTRC(k,i,j,iq)
          end do
          end do
          end do
       endif

    enddo
#endif

    !$acc end data

    return
  end subroutine ATMOS_DYN_Tstep_large_fvm_heve

  !-- private subroutines --------------------------------------------

  subroutine MONITOR_put_lateral_flux( MONIT_ID, BND_flag, flx, flx_zero )
    use scale_monitor, only: &
      MONITOR_put
    implicit none

    integer, intent(in) :: MONIT_ID
    logical, intent(in) :: BND_flag
    real(RP), target, intent(in) :: flx(:,:)
    real(RP), target, intent(in) :: flx_zero(:,:)

    real(RP), pointer :: flx_ptr(:,:)
    !------------------------------------------
    if ( BND_flag ) then
      flx_ptr => flx
    else
      flx_ptr => flx_zero
    end if
    call MONITOR_put( MONIT_ID, flx_ptr(:,:) )

    return
  end subroutine MONITOR_put_lateral_flux

  subroutine multiply_flux_by_metric_xyz( I_DIR, flx, GSQRT, MAPF )
    implicit none
    integer, intent(in) :: I_DIR
    real(RP), intent(inout) :: flx(KA,IA,JA,3)
    real(RP), intent(in)    :: GSQRT(KA,IA,JA,7)
    real(RP), intent(in)    :: MAPF (IA,JA,2,4)

    integer :: i, j, k
    !---------------------------------------------------

    if (I_DIR == ZDIR) then
      !$omp parallel do
      do j = JS, JE
      do i = IS, IE
      do k = KS-1, KE
         flx(k,i,j,ZDIR) = flx(k,i,j,ZDIR) * MAPF(i,j,1,I_XY) * MAPF(i,j,2,I_XY) / GSQRT(k,i,j,I_XYW)
      end do
      end do
      end do
    end if

    if (I_DIR == XDIR) then
      !$omp parallel do
      do j = JS, JE
      do i = ISB, IEB
      do k = KS, KE
         flx(k,i,j,XDIR) = flx(k,i,j,XDIR) * MAPF(i,j,2,I_UY) / GSQRT(k,i,j,I_UYZ)
      end do
      end do
      end do
    end if

    if (I_DIR == YDIR) then
      !$omp parallel do
      do j = JSB, JEB
      do i = IS, IE
      do k = KS, KE
        flx(k,i,j,YDIR) = flx(k,i,j,YDIR) * MAPF(i,j,1,I_XV) / GSQRT(k,i,j,I_XVZ)
      end do
      end do
      end do
    end if

    return
  end subroutine multiply_flux_by_metric_xyz

end module scale_atmos_dyn_tstep_large_fvm_heve
