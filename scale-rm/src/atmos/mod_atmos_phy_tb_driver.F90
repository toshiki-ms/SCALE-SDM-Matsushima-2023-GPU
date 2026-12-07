!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Turbulence
!!
!! @par Description
!!          Sub-grid scale turbulence process
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module mod_atmos_phy_tb_driver
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_tracer
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_PHY_TB_driver_tracer_setup
  public :: ATMOS_PHY_TB_driver_setup
  public :: ATMOS_PHY_TB_driver_finalize
  public :: ATMOS_PHY_TB_driver_calc_tendency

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
  integer, private :: monit_west
  integer, private :: monit_east
  integer, private :: monit_south
  integer, private :: monit_north

#ifdef SCALE_CUDA
  ! tracers whose TB tendencies are computed (iq /= I_TKE and advected), for the CUDA version
  integer,  private              :: cuda_nq = -1
  integer,  private, allocatable :: cuda_iq(:)
  ! ATMOS_PHY_TB_SMG_check_cuda: results of the CUDA version
  integer,  private              :: cuda_ncheck = 0
  real(RP), private, allocatable :: chk_QFLX_MOMZ(:,:,:,:), chk_QFLX_MOMX(:,:,:,:), chk_QFLX_MOMY(:,:,:,:)
  real(RP), private, allocatable :: chk_QFLX_RHOT(:,:,:,:), chk_QFLX_RHOQ(:,:,:,:,:)
  real(RP), private, allocatable :: chk_MOMZ_t(:,:,:), chk_MOMX_t(:,:,:), chk_MOMY_t(:,:,:), chk_RHOT_t(:,:,:)
  real(RP), private, allocatable :: chk_RHOQ_t(:,:,:,:)
  real(RP), private, allocatable :: chk_Nu(:,:,:), chk_Ri(:,:,:), chk_Pr(:,:,:), chk_TKE(:,:,:)
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Tracer setup
  subroutine ATMOS_PHY_TB_driver_tracer_setup
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_phy_tb_d1980, only: &
       ATMOS_PHY_TB_d1980_config
    use scale_atmos_phy_tb_dns, only: &
       ATMOS_PHY_TB_dns_config
    use mod_atmos_admin, only: &
       ATMOS_PHY_TB_TYPE, &
       ATMOS_sw_phy_tb
    use mod_atmos_phy_tb_vars, only: &
       I_TKE
    implicit none
    !---------------------------------------------------------------------------

    if ( .not. ATMOS_sw_phy_tb ) return

    LOG_NEWLINE
    LOG_INFO("ATMOS_PHY_TB_driver_tracer_setup",*) 'Setup'

    select case( ATMOS_PHY_TB_TYPE )
    case( 'SMAGORINSKY' )
       I_TKE = -1
    case( 'D1980' )
       call ATMOS_PHY_TB_d1980_config( ATMOS_PHY_TB_TYPE, & ! [IN]
                                       I_TKE              ) ! [OUT]
    case( 'DNS' )
       call ATMOS_PHY_TB_dns_config( ATMOS_PHY_TB_TYPE, & ! [IN]
                                     I_TKE              ) ! [OUT]
    case('OFF')
       ! do nothing
    case default
       LOG_ERROR("ATMOS_PHY_TB_driver_tracer_setup",*) 'ATMOS_PHY_TB_TYPE is invalid: ', ATMOS_PHY_TB_TYPE
       call PRC_abort
    end select

    return
  end subroutine ATMOS_PHY_TB_driver_tracer_setup

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_PHY_TB_driver_setup
    use scale_prc_cartesC, only: &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_atmos_grid_cartesC, only: &
       CDZ => ATMOS_GRID_CARTESC_CDZ, &
       CDX => ATMOS_GRID_CARTESC_CDX, &
       CDY => ATMOS_GRID_CARTESC_CDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ  => ATMOS_GRID_CARTESC_REAL_CZ, &
       REAL_FZ  => ATMOS_GRID_CARTESC_REAL_FZ
    use scale_atmos_grid_cartesC_metric, only: &
       MAPF  => ATMOS_GRID_CARTESC_METRIC_MAPF
    use scale_atmos_phy_tb_smg, only: &
       ATMOS_PHY_TB_smg_setup
    use scale_atmos_phy_tb_d1980, only: &
       ATMOS_PHY_TB_d1980_setup
    use scale_atmos_phy_tb_dns, only: &
       ATMOS_PHY_TB_dns_setup
    use mod_atmos_admin, only: &
       ATMOS_PHY_TB_TYPE, &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl
    use mod_atmos_phy_tb_vars, only: &
       MOMZ_t_TB => ATMOS_PHY_TB_MOMZ_t
    use scale_monitor, only: &
       MONITOR_reg
    implicit none

    integer :: i, j
    logical :: horizontal = .false.
    !---------------------------------------------------------------------------

    if ( .not. ATMOS_sw_phy_tb ) return

    LOG_NEWLINE
    LOG_INFO("ATMOS_PHY_TB_driver_setup",*) 'Setup'

    ! initialize
    !$omp parallel do
    do j = JS, JE
    do i = IS, IE
       if( .NOT. PRC_HAS_D ) then
          MOMZ_t_TB(KS-1,i,j) = 0.0_RP
       endif
       if( .NOT. PRC_HAS_U ) then
          MOMZ_t_TB(KE  ,i,j) = 0.0_RP
       endif
    enddo
    enddo

    ! setup library component
    select case( ATMOS_PHY_TB_TYPE )
    case( 'SMAGORINSKY' )
       if ( ATMOS_sw_phy_bl ) horizontal = .true.
       call ATMOS_PHY_TB_smg_setup( REAL_FZ, REAL_CZ, CDX, CDY, MAPF(:,:,:,I_XY), horizontal ) ! [IN]
    case( 'D1980' )
       call ATMOS_PHY_TB_d1980_setup( CDZ, CDX, CDY, REAL_CZ ) ! [IN]
    case( 'DNS' )
       call ATMOS_PHY_TB_dns_setup( CDZ, CDX, CDY, REAL_CZ ) ! [IN]
    end select


    ! monitor
    call MONITOR_reg( "QTOTFLX_TB_WEST",  "water mass flux at the western boundary",  "kg", & ! [IN]
                      monit_west,                                                           & ! [OUT]
                      dim_type="ZY-W", is_tendency=.true.                                   ) ! [IN]
    call MONITOR_reg( "QTOTFLX_TB_EAST",  "water mass flux at the eastern boundary",  "kg", & ! [IN]
                      monit_east,                                                           & ! [OUT]
                      dim_type="ZY-E", is_tendency=.true.                                   ) ! [IN]
    call MONITOR_reg( "QTOTFLX_TB_SOUTH", "water mass flux at the southern boundary", "kg", & ! [IN]
                      monit_south,                                                          & ! [OUT]
                      dim_type="ZX-S", is_tendency=.true.                                   ) ! [IN]
    call MONITOR_reg( "QTOTFLX_TB_NORTH", "water mass flux at the northern boundary", "kg", & ! [IN]
                      monit_north,                                                          & ! [OUT]
                      dim_type="ZX-N", is_tendency=.true.                                   ) ! [IN]


    return
  end subroutine ATMOS_PHY_TB_driver_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_PHY_TB_driver_finalize
    use scale_atmos_phy_tb_smg, only: &
       ATMOS_PHY_TB_smg_finalize
    use scale_atmos_phy_tb_d1980, only: &
       ATMOS_PHY_TB_d1980_finalize
    use mod_atmos_admin, only: &
       ATMOS_PHY_TB_TYPE, &
       ATMOS_sw_phy_tb
    implicit none
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_PHY_TB_driver_finalize",*) 'Finalize'

    if ( .not. ATMOS_sw_phy_tb ) return

    select case( ATMOS_PHY_TB_TYPE )
    case( 'SMAGORINSKY' )
       call ATMOS_PHY_TB_smg_finalize
    case( 'D1980' )
       call ATMOS_PHY_TB_d1980_finalize
    end select

    return
  end subroutine ATMOS_PHY_TB_driver_finalize

  !-----------------------------------------------------------------------------
  !> calclate tendency
  subroutine ATMOS_PHY_TB_driver_calc_tendency( update_flag )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_HAS_W, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_N, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_statistics, only: &
       STATISTICS_checktotal, &
       STATISTICS_total
    use scale_atmos_grid_cartesC, only: &
       FDZ  => ATMOS_GRID_CARTESC_FDZ, &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ, &
       CDX  => ATMOS_GRID_CARTESC_CDX, &
       FDX  => ATMOS_GRID_CARTESC_FDX, &
       CDY  => ATMOS_GRID_CARTESC_CDY, &
       FDY  => ATMOS_GRID_CARTESC_FDY
    use scale_atmos_grid_cartesC_real, only: &
       FZ  => ATMOS_GRID_CARTESC_REAL_FZ, &
       ATMOS_GRID_CARTESC_REAL_VOL,       &
       ATMOS_GRID_CARTESC_REAL_TOTVOL,    &
       ATMOS_GRID_CARTESC_REAL_VOLWXY,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLWXY, &
       ATMOS_GRID_CARTESC_REAL_VOLZUY,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLZUY, &
       ATMOS_GRID_CARTESC_REAL_VOLZXV,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLZXV
    use scale_atmos_grid_cartesC_metric, only: &
       GSQRT => ATMOS_GRID_CARTESC_METRIC_GSQRT, &
       J13G  => ATMOS_GRID_CARTESC_METRIC_J13G,  &
       J23G  => ATMOS_GRID_CARTESC_METRIC_J23G,  &
       J33G  => ATMOS_GRID_CARTESC_METRIC_J33G,  &
       MAPF  => ATMOS_GRID_CARTESC_METRIC_MAPF
    use scale_file_history, only: &
       FILE_HISTORY_in
    use scale_monitor, only: &
       MONITOR_put
    use scale_time, only: &
       dt_TB => TIME_DTSEC_ATMOS_PHY_TB
    use scale_atmos_phy_tb_smg, only: &
       ATMOS_PHY_TB_smg,          &
       ATMOS_PHY_TB_SMG_use_cuda, &
       ATMOS_PHY_TB_SMG_check_cuda
#ifdef SCALE_CUDA
    use scale_atmos_phy_tb_common, only: &
       calc_tend_cuda => ATMOS_PHY_TB_calc_tend_cuda
#endif
    use scale_atmos_phy_tb_d1980, only: &
       ATMOS_PHY_TB_d1980
    use scale_atmos_phy_tb_dns, only: &
       ATMOS_PHY_TB_dns
    use scale_atmos_phy_tb_common, only: &
       calc_tend_momz => ATMOS_PHY_TB_calc_tend_momz, &
       calc_tend_momx => ATMOS_PHY_TB_calc_tend_momx, &
       calc_tend_momy => ATMOS_PHY_TB_calc_tend_momy, &
       calc_tend_phi  => ATMOS_PHY_TB_calc_tend_phi
    use mod_atmos_admin, only: &
       ATMOS_PHY_TB_TYPE
    use mod_atmos_vars, only: &
       ATMOS_vars_get_diagnostic, &
       DENS => DENS_av,   &
       MOMZ => MOMZ_av,   &
       MOMX => MOMX_av,   &
       MOMY => MOMY_av,   &
       RHOT => RHOT_av,   &
       POTT,              &
       QTRC => QTRC_av,   &
       MOMZ_t => MOMZ_tp, &
       MOMX_t => MOMX_tp, &
       MOMY_t => MOMY_tp, &
       RHOT_t => RHOT_tp, &
       RHOQ_t => RHOQ_tp
    use mod_atmos_phy_tb_vars, only: &
       I_TKE, &
       MOMZ_t_TB => ATMOS_PHY_TB_MOMZ_t, &
       MOMX_t_TB => ATMOS_PHY_TB_MOMX_t, &
       MOMY_t_TB => ATMOS_PHY_TB_MOMY_t, &
       RHOT_t_TB => ATMOS_PHY_TB_RHOT_t, &
       RHOQ_t_TB => ATMOS_PHY_TB_RHOQ_t
    use mod_atmos_phy_sf_vars, only: &
       SFLX_MW => ATMOS_PHY_SF_SFLX_MW, &
       SFLX_MU => ATMOS_PHY_SF_SFLX_MU, &
       SFLX_MV => ATMOS_PHY_SF_SFLX_MV, &
       SFLX_SH => ATMOS_PHY_SF_SFLX_SH, &
       SFLX_Q  => ATMOS_PHY_SF_SFLX_QTRC
    implicit none

    logical, intent(in) :: update_flag

    ! eddy viscosity/diffusion flux
#ifdef _OPENACC
    real(RP), allocatable, save :: QFLX_MOMZ(:,:,:,:)
#else
    real(RP) :: QFLX_MOMZ(KA,IA,JA,3)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: QFLX_MOMX(:,:,:,:)
#else
    real(RP) :: QFLX_MOMX(KA,IA,JA,3)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: QFLX_MOMY(:,:,:,:)
#else
    real(RP) :: QFLX_MOMY(KA,IA,JA,3)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: QFLX_RHOT(:,:,:,:)
#else
    real(RP) :: QFLX_RHOT(KA,IA,JA,3)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: QFLX_RHOQ(:,:,:,:,:)
#else
    real(RP) :: QFLX_RHOQ(KA,IA,JA,3,QA)
#endif

#ifdef _OPENACC
    real(RP), allocatable, save :: Nu(:,:,:)
#else
    real(RP) :: Nu(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: Ri(:,:,:)
#else
    real(RP) :: Ri(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: Pr(:,:,:)
#else
    real(RP) :: Pr(KA,IA,JA)
#endif

#ifdef _OPENACC
    real(RP), allocatable, save :: N2(:,:,:)
#else
    real(RP) :: N2(KA,IA,JA)
#endif

#ifdef _OPENACC
    real(RP), allocatable, save :: tend(:,:,:)
#else
    real(RP) :: tend(KA,IA,JA)
#endif

    ! for monitor
    real(RP) :: qflx_x(KA,JA)
    real(RP) :: qflx_y(KA,IA)

    logical  :: BND_D, BND_U

    integer  :: JJS, JJE
    integer  :: IIS, IIE

    integer  :: k, i, j, iq
    !---------------------------------------------------------------------------

    ! the fluxes and diagnostics of this routine stay on the GPU; FILE_HISTORY_put copies an
    ! array back only when it is output
#ifdef _OPENACC
    ! work arrays kept on the device between calls
    if ( allocated(QFLX_MOMZ) ) then
       if ( lbound(QFLX_MOMZ,1) /= 1 .or. ubound(QFLX_MOMZ,1) /= KA .or. lbound(QFLX_MOMZ,2) /= 1 .or. ubound(QFLX_MOMZ,2) /= IA .or. lbound(QFLX_MOMZ,3) /= 1 .or. ubound(QFLX_MOMZ,3) /= JA .or. lbound(QFLX_MOMZ,4) /= 1 .or. ubound(QFLX_MOMZ,4) /= 3 ) then
          !$acc exit data delete(QFLX_MOMZ)
          deallocate( QFLX_MOMZ )
       endif
    endif
    if ( .not. allocated(QFLX_MOMZ) ) then
       allocate( QFLX_MOMZ(KA,IA,JA,3) )
       !$acc enter data create(QFLX_MOMZ)
    endif
    if ( allocated(QFLX_MOMX) ) then
       if ( lbound(QFLX_MOMX,1) /= 1 .or. ubound(QFLX_MOMX,1) /= KA .or. lbound(QFLX_MOMX,2) /= 1 .or. ubound(QFLX_MOMX,2) /= IA .or. lbound(QFLX_MOMX,3) /= 1 .or. ubound(QFLX_MOMX,3) /= JA .or. lbound(QFLX_MOMX,4) /= 1 .or. ubound(QFLX_MOMX,4) /= 3 ) then
          !$acc exit data delete(QFLX_MOMX)
          deallocate( QFLX_MOMX )
       endif
    endif
    if ( .not. allocated(QFLX_MOMX) ) then
       allocate( QFLX_MOMX(KA,IA,JA,3) )
       !$acc enter data create(QFLX_MOMX)
    endif
    if ( allocated(QFLX_MOMY) ) then
       if ( lbound(QFLX_MOMY,1) /= 1 .or. ubound(QFLX_MOMY,1) /= KA .or. lbound(QFLX_MOMY,2) /= 1 .or. ubound(QFLX_MOMY,2) /= IA .or. lbound(QFLX_MOMY,3) /= 1 .or. ubound(QFLX_MOMY,3) /= JA .or. lbound(QFLX_MOMY,4) /= 1 .or. ubound(QFLX_MOMY,4) /= 3 ) then
          !$acc exit data delete(QFLX_MOMY)
          deallocate( QFLX_MOMY )
       endif
    endif
    if ( .not. allocated(QFLX_MOMY) ) then
       allocate( QFLX_MOMY(KA,IA,JA,3) )
       !$acc enter data create(QFLX_MOMY)
    endif
    if ( allocated(QFLX_RHOT) ) then
       if ( lbound(QFLX_RHOT,1) /= 1 .or. ubound(QFLX_RHOT,1) /= KA .or. lbound(QFLX_RHOT,2) /= 1 .or. ubound(QFLX_RHOT,2) /= IA .or. lbound(QFLX_RHOT,3) /= 1 .or. ubound(QFLX_RHOT,3) /= JA .or. lbound(QFLX_RHOT,4) /= 1 .or. ubound(QFLX_RHOT,4) /= 3 ) then
          !$acc exit data delete(QFLX_RHOT)
          deallocate( QFLX_RHOT )
       endif
    endif
    if ( .not. allocated(QFLX_RHOT) ) then
       allocate( QFLX_RHOT(KA,IA,JA,3) )
       !$acc enter data create(QFLX_RHOT)
    endif
    if ( allocated(QFLX_RHOQ) ) then
       if ( lbound(QFLX_RHOQ,1) /= 1 .or. ubound(QFLX_RHOQ,1) /= KA .or. lbound(QFLX_RHOQ,2) /= 1 .or. ubound(QFLX_RHOQ,2) /= IA .or. lbound(QFLX_RHOQ,3) /= 1 .or. ubound(QFLX_RHOQ,3) /= JA .or. lbound(QFLX_RHOQ,4) /= 1 .or. ubound(QFLX_RHOQ,4) /= 3 .or. lbound(QFLX_RHOQ,5) /= 1 .or. ubound(QFLX_RHOQ,5) /= QA ) then
          !$acc exit data delete(QFLX_RHOQ)
          deallocate( QFLX_RHOQ )
       endif
    endif
    if ( .not. allocated(QFLX_RHOQ) ) then
       allocate( QFLX_RHOQ(KA,IA,JA,3,QA) )
       !$acc enter data create(QFLX_RHOQ)
    endif
    if ( allocated(Nu) ) then
       if ( lbound(Nu,1) /= 1 .or. ubound(Nu,1) /= KA .or. lbound(Nu,2) /= 1 .or. ubound(Nu,2) /= IA .or. lbound(Nu,3) /= 1 .or. ubound(Nu,3) /= JA ) then
          !$acc exit data delete(Nu)
          deallocate( Nu )
       endif
    endif
    if ( .not. allocated(Nu) ) then
       allocate( Nu(KA,IA,JA) )
       !$acc enter data create(Nu)
    endif
    if ( allocated(Ri) ) then
       if ( lbound(Ri,1) /= 1 .or. ubound(Ri,1) /= KA .or. lbound(Ri,2) /= 1 .or. ubound(Ri,2) /= IA .or. lbound(Ri,3) /= 1 .or. ubound(Ri,3) /= JA ) then
          !$acc exit data delete(Ri)
          deallocate( Ri )
       endif
    endif
    if ( .not. allocated(Ri) ) then
       allocate( Ri(KA,IA,JA) )
       !$acc enter data create(Ri)
    endif
    if ( allocated(Pr) ) then
       if ( lbound(Pr,1) /= 1 .or. ubound(Pr,1) /= KA .or. lbound(Pr,2) /= 1 .or. ubound(Pr,2) /= IA .or. lbound(Pr,3) /= 1 .or. ubound(Pr,3) /= JA ) then
          !$acc exit data delete(Pr)
          deallocate( Pr )
       endif
    endif
    if ( .not. allocated(Pr) ) then
       allocate( Pr(KA,IA,JA) )
       !$acc enter data create(Pr)
    endif
    if ( allocated(N2) ) then
       if ( lbound(N2,1) /= 1 .or. ubound(N2,1) /= KA .or. lbound(N2,2) /= 1 .or. ubound(N2,2) /= IA .or. lbound(N2,3) /= 1 .or. ubound(N2,3) /= JA ) then
          !$acc exit data delete(N2)
          deallocate( N2 )
       endif
    endif
    if ( .not. allocated(N2) ) then
       allocate( N2(KA,IA,JA) )
       !$acc enter data create(N2)
    endif
    if ( allocated(tend) ) then
       if ( lbound(tend,1) /= 1 .or. ubound(tend,1) /= KA .or. lbound(tend,2) /= 1 .or. ubound(tend,2) /= IA .or. lbound(tend,3) /= 1 .or. ubound(tend,3) /= JA ) then
          !$acc exit data delete(tend)
          deallocate( tend )
       endif
    endif
    if ( .not. allocated(tend) ) then
       allocate( tend(KA,IA,JA) )
       !$acc enter data create(tend)
    endif
#endif
    !$acc data present(DENS, MOMZ, MOMX, MOMY, RHOT, POTT, QTRC, &
    !$acc      MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t, &
    !$acc      MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB, RHOT_t_TB, RHOQ_t_TB, &
    !$acc      QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY, QFLX_RHOT, QFLX_RHOQ, Nu, Ri, Pr, N2, tend) async

    if ( update_flag ) then

       BND_D = .NOT. PRC_HAS_D
       BND_U = .NOT. PRC_HAS_U

       call ATMOS_vars_get_diagnostic( "N2", N2 )

       select case( ATMOS_PHY_TB_TYPE )
       case( 'SMAGORINSKY' )
          call ATMOS_PHY_TB_smg( QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY,         & ! [OUT]
                                 QFLX_RHOT, QFLX_RHOQ,                    & ! [OUT]
                                 MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB,         & ! [OUT]
                                 RHOT_t_TB, RHOQ_t_TB,                    & ! [OUT]
                                 Nu, Ri, Pr,                              & ! [OUT]
                                 MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2,  & ! [IN]
                                 FZ, FDZ, RCDZ, RFDZ, CDX, FDX, CDY, FDY, & ! [IN]
                                 GSQRT, J13G, J23G, J33G, MAPF,           & ! [IN]
                                 dt_TB                                    ) ! [IN]
       case( 'D1980' )
#ifdef _OPENACC
          LOG_ERROR("ATMOS_PHY_TB_driver_calc_tendency",*) 'D1980 is not available in the GPU build'
          call PRC_abort
#endif
          MOMZ_t_TB(:,:,:)   = 0.0_RP
          MOMX_t_TB(:,:,:)   = 0.0_RP
          MOMY_t_TB(:,:,:)   = 0.0_RP
          RHOT_t_TB(:,:,:)   = 0.0_RP
          call ATMOS_PHY_TB_d1980( QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY,        & ! [OUT]
                                   QFLX_RHOT, QFLX_RHOQ,                   & ! [OUT]
                                   RHOQ_t_TB,                              & ! [OUT]
                                   Nu, Ri, Pr,                             & ! [OUT]
                                   MOMZ, MOMX, MOMY, RHOT, DENS, QTRC, N2, & ! [IN]
                                   SFLX_MW, SFLX_MU, SFLX_MV,              & ! [IN]
                                   SFLX_SH, SFLX_Q,                        & ! [IN]
                                   GSQRT, J13G, J23G, J33G, MAPF,          & ! [IN]
                                   dt_TB                                   ) ! [IN]
       case( 'DNS' )
#ifdef _OPENACC
          LOG_ERROR("ATMOS_PHY_TB_driver_calc_tendency",*) 'DNS is not available in the GPU build'
          call PRC_abort
#endif
          MOMZ_t_TB(:,:,:)   = 0.0_RP
          MOMX_t_TB(:,:,:)   = 0.0_RP
          MOMY_t_TB(:,:,:)   = 0.0_RP
          RHOT_t_TB(:,:,:)   = 0.0_RP
          call ATMOS_PHY_TB_dns( QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY,        & ! [OUT]
                                 QFLX_RHOT, QFLX_RHOQ,                   & ! [OUT]
                                 RHOQ_t_TB,                              & ! [OUT]
                                 Nu, Ri, Pr,                             & ! [OUT]
                                 MOMZ, MOMX, MOMY, RHOT, DENS, QTRC, N2, & ! [IN]
                                 SFLX_MW, SFLX_MU, SFLX_MV,              & ! [IN]
                                 SFLX_SH, SFLX_Q,                        & ! [IN]
                                 GSQRT, J13G, J23G, J33G, MAPF,          & ! [IN]
                                 dt_TB                                   ) ! [IN]
       end select

#ifdef SCALE_CUDA
       if ( cuda_nq < 0 ) then
          allocate( cuda_iq(max(QA,1)) )
          cuda_nq = 0
          do iq = 1, QA
             if ( iq == I_TKE .or. .not. TRACER_ADVC(iq) ) cycle
             cuda_nq = cuda_nq + 1
             cuda_iq(cuda_nq) = iq
          end do
       endif
       if ( ATMOS_PHY_TB_TYPE == 'SMAGORINSKY' .and. ATMOS_PHY_TB_SMG_use_cuda .and. .not. ATMOS_PHY_TB_SMG_check_cuda ) then
          call calc_tend_cuda( MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB, RHOT_t_TB, RHOQ_t_TB, & ! (inout)
                               QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY, QFLX_RHOT, QFLX_RHOQ, & ! (in)
                               cuda_nq, cuda_iq, BND_D, BND_U                         ) ! (in)
       else
#endif
       do JJS = JS, JE, JBLOCK
       JJE = JJS+JBLOCK-1
       do IIS = IS, IE, IBLOCK
       IIE = IIS+IBLOCK-1

          call calc_tend_momz( tend(:,:,:), & ! (out)
                               QFLX_MOMZ,   & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)
          !$omp parallel do
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMZ_t_TB(k,i,j) = MOMZ_t_TB(k,i,j) + tend(k,i,j)
          end do
          end do
          end do

          call calc_tend_momx( tend(:,:,:), & ! (out)
                               QFLX_MOMX,   & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)
          !$omp parallel do
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMX_t_TB(k,i,j) = MOMX_t_TB(k,i,j) + tend(k,i,j)
          end do
          end do
          end do

          call calc_tend_momy( tend(:,:,:), & ! (out)
                               QFLX_MOMY,   & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)
          !$omp parallel do
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMY_t_TB(k,i,j) = MOMY_t_TB(k,i,j) + tend(k,i,j)
          end do
          end do
          end do

          call calc_tend_phi ( tend(:,:,:), & ! (out)
                               QFLX_RHOT,   & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)
          !$omp parallel do
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             RHOT_t_TB(k,i,j) = RHOT_t_TB(k,i,j) + tend(k,i,j)
          end do
          end do
          end do

          do iq = 1, QA
             if ( iq == I_TKE .or. .not. TRACER_ADVC(iq) ) cycle

             call calc_tend_phi( tend(:,:,:),                   & ! (out)
                                 QFLX_RHOQ(:,:,:,:,iq),         & ! (in)
                                 GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                                 IIS, IIE, JJS, JJE, & ! (in)
                                 BND_D, BND_U ) ! (in)

             !$omp parallel do
             !$acc parallel loop async collapse(3) default(present)
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS, KE
                RHOQ_t_TB(k,i,j,iq) = RHOQ_t_TB(k,i,j,iq) + tend(k,i,j)
             end do
             end do
             end do

          end do

       end do
       end do
#ifdef SCALE_CUDA
       endif

       if ( ATMOS_PHY_TB_TYPE == 'SMAGORINSKY' .and. ATMOS_PHY_TB_SMG_check_cuda ) &
          call ATMOS_PHY_TB_driver_cuda_compare( QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY, QFLX_RHOT, QFLX_RHOQ,  &
                                                 MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB, RHOT_t_TB, RHOQ_t_TB,  &
                                                 Nu, Ri, Pr, MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2,    &
                                                 BND_D, BND_U                                           )
#endif

       call FILE_HISTORY_in( NU (:,:,:), 'NU',  'eddy viscosity',           'm2/s' , fill_halo=.true. )
       call FILE_HISTORY_in( Ri (:,:,:), 'Ri',  'Richardson number',        'NIL'  , fill_halo=.true. )
       call FILE_HISTORY_in( Pr (:,:,:), 'Pr',  'Prantle number',           'NIL'  , fill_halo=.true. )

       call FILE_HISTORY_in( MOMZ_t_TB(:,:,:), 'MOMZ_t_TB', 'MOMZ tendency (TB)', 'kg/m2/s2',  fill_halo=.true. )
       call FILE_HISTORY_in( MOMX_t_TB(:,:,:), 'MOMX_t_TB', 'MOMX tendency (TB)', 'kg/m2/s2',  fill_halo=.true. )
       call FILE_HISTORY_in( MOMY_t_TB(:,:,:), 'MOMY_t_TB', 'MOMY tendency (TB)', 'kg/m2/s2',  fill_halo=.true. )
       call FILE_HISTORY_in( RHOT_t_TB(:,:,:), 'RHOT_t_TB', 'RHOT tendency (TB)', 'K.kg/m3/s', fill_halo=.true. )

       do iq = 1, QA
          call FILE_HISTORY_in( RHOQ_t_TB(:,:,:,iq), trim(TRACER_NAME(iq))//'_t_TB',                      &
                        'tendency rho*'//trim(TRACER_NAME(iq))//' in TB', 'kg/m3/s', fill_halo=.true. )
       enddo

       call FILE_HISTORY_in( QFLX_MOMZ(:,:,:,ZDIR), 'SGS_ZFLX_MOMZ', 'SGS Z FLUX of MOMZ', 'kg/m/s2', &
                     fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMZ(:,:,:,XDIR), 'SGS_XFLX_MOMZ', 'SGS X FLUX of MOMZ', 'kg/m/s2', &
                     dim_type='ZHXHY', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMZ(:,:,:,YDIR), 'SGS_YFLX_MOMZ', 'SGS Y FLUX of MOMZ', 'kg/m/s2', &
                     dim_type='ZHXYH', fill_halo=.true.)

       call FILE_HISTORY_in( QFLX_MOMX(:,:,:,ZDIR), 'SGS_ZFLX_MOMX', 'SGS Z FLUX of MOMX', 'kg/m/s2', &
                     dim_type='ZHXHY', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMX(:,:,:,XDIR), 'SGS_XFLX_MOMX', 'SGS X FLUX of MOMX', 'kg/m/s2', &
                     fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMX(:,:,:,YDIR), 'SGS_YFLX_MOMX', 'SGS Y FLUX of MOMX', 'kg/m/s2', &
                     dim_type='ZXHYH', fill_halo=.true.)

       call FILE_HISTORY_in( QFLX_MOMY(:,:,:,ZDIR), 'SGS_ZFLX_MOMY', 'SGS Z FLUX of MOMY', 'kg/m/s2', &
                     dim_type='ZHXYH', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMY(:,:,:,XDIR), 'SGS_XFLX_MOMY', 'SGS X FLUX of MOMY', 'kg/m/s2', &
                     dim_type='ZXHYH', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_MOMY(:,:,:,YDIR), 'SGS_YFLX_MOMY', 'SGS Y FLUX of MOMY', 'kg/m/s2', &
                     fill_halo=.true.)

       call FILE_HISTORY_in( QFLX_RHOT(:,:,:,ZDIR), 'SGS_ZFLX_RHOT', 'SGS Z FLUX of RHOT', 'K*kg/m2/s', &
                     dim_type='ZHXY', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_RHOT(:,:,:,XDIR), 'SGS_XFLX_RHOT', 'SGS X FLUX of RHOT', 'K*kg/m2/s', &
                     dim_type='ZXHY', fill_halo=.true.)
       call FILE_HISTORY_in( QFLX_RHOT(:,:,:,YDIR), 'SGS_YFLX_RHOT', 'SGS Y FLUX of RHOT', 'K*kg/m2/s', &
                     dim_type='ZXYH', fill_halo=.true.)


       do iq = 1, QA
          if ( iq == I_TKE .or. .not. TRACER_ADVC(iq) ) cycle

          call FILE_HISTORY_in( QFLX_RHOQ(:,:,:,ZDIR,iq), &
               'SGS_ZFLX_'//trim(TRACER_NAME(iq)), 'SGS Z FLUX of '//trim(TRACER_NAME(iq)), 'kg/m2/s', &
               dim_type='ZHXY', fill_halo=.true.)
          call FILE_HISTORY_in( QFLX_RHOQ(:,:,:,XDIR,iq), &
               'SGS_XFLX_'//trim(TRACER_NAME(iq)), 'SGS X FLUX of '//trim(TRACER_NAME(iq)), 'kg/m2/s', &
               dim_type='ZXHY', fill_halo=.true.)
          call FILE_HISTORY_in( QFLX_RHOQ(:,:,:,YDIR,iq), &
               'SGS_YFLX_'//trim(TRACER_NAME(iq)), 'SGS Y FLUX of '//trim(TRACER_NAME(iq)), 'kg/m2/s', &
               dim_type='ZXYH', fill_halo=.true.)
       end do

       if ( STATISTICS_checktotal ) then
          !$acc update host(MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB, RHOT_t_TB, RHOQ_t_TB, Nu, Ri, Pr)
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 MOMZ_t_TB(:,:,:), 'MOMZ_t_TB',         &
                                 ATMOS_GRID_CARTESC_REAL_VOLWXY(:,:,:), &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOLWXY      )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 MOMX_t_TB(:,:,:), 'MOMX_t_TB',         &
                                 ATMOS_GRID_CARTESC_REAL_VOLZUY(:,:,:), &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOLZUY      )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 MOMY_t_TB(:,:,:), 'MOMY_t_TB',         &
                                 ATMOS_GRID_CARTESC_REAL_VOLZXV(:,:,:), &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOLZXV      )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 RHOT_t_TB(:,:,:), 'RHOT_t_TB',       &
                                 ATMOS_GRID_CARTESC_REAL_VOL(:,:,:),  &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOL       )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 Nu(:,:,:),        'Nu',              &
                                 ATMOS_GRID_CARTESC_REAL_VOL(:,:,:),  &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOL       )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 Ri(:,:,:),        'Ri',              &
                                 ATMOS_GRID_CARTESC_REAL_VOL(:,:,:),  &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOL       )
          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 Pr(:,:,:),        'Pr',              &
                                 ATMOS_GRID_CARTESC_REAL_VOL(:,:,:),  &
                                 ATMOS_GRID_CARTESC_REAL_TOTVOL       )

          do iq = 1, QA
             call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                    RHOQ_t_TB(:,:,:,iq), trim(TRACER_NAME(iq))//'_t_TB', &
                                    ATMOS_GRID_CARTESC_REAL_VOL(:,:,:),                  &
                                    ATMOS_GRID_CARTESC_REAL_TOTVOL                       )
          enddo
       endif

    endif

    !$omp parallel do default(none) private(i,j,k) OMP_SCHEDULE_ collapse(2) &
    !$omp shared(JS,JE,IS,IE,KS,KE,MOMZ_t,MOMZ_t_TB,MOMX_t,MOMX_t_TB,MOMY_t,MOMY_t_TB,RHOT_t,RHOT_t_TB)
    !$acc parallel loop async collapse(3) default(present)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       MOMZ_t(k,i,j) = MOMZ_t(k,i,j) + MOMZ_t_TB(k,i,j)
       MOMX_t(k,i,j) = MOMX_t(k,i,j) + MOMX_t_TB(k,i,j)
       MOMY_t(k,i,j) = MOMY_t(k,i,j) + MOMY_t_TB(k,i,j)
       RHOT_t(k,i,j) = RHOT_t(k,i,j) + RHOT_t_TB(k,i,j)
    enddo
    enddo
    enddo

    do iq = 1, QA

       if ( .not. ( iq == I_TKE .or. TRACER_ADVC(iq) ) ) cycle

       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j  = JS, JE
       do i  = IS, IE
       do k  = KS, KE
          RHOQ_t(k,i,j,iq) = RHOQ_t(k,i,j,iq) + RHOQ_t_TB(k,i,j,iq)
       enddo
       enddo
      enddo

    enddo

    if ( monit_west > 0 .or. monit_east > 0 .or. monit_south > 0 .or. monit_north > 0 ) then
       !$acc update host(QFLX_RHOQ)
    end if
    if ( monit_west > 0 ) then
       qflx_x(:,:) = 0.0_RP
       if ( .not. PRC_HAS_W ) then
          do iq = 1, QA
             if ( TRACER_ADVC(iq) .and. TRACER_MASS(iq) == 1.0_RP ) then
                do j = JS, JE
                do k = KS, KE
                   qflx_x(k,j) = qflx_x(k,j) + QFLX_RHOQ(k,IS-1,j,XDIR,iq)
                end do
                end do
             end if
          end do
       end if
       call MONITOR_put( monit_west, qflx_x(:,:) )
    end if
    if ( monit_east > 0 ) then
       qflx_x(:,:) = 0.0_RP
       if ( .not. PRC_HAS_E ) then
          do iq = 1, QA
             if ( TRACER_ADVC(iq) .and. TRACER_MASS(iq) == 1.0_RP ) then
                do j = JS, JE
                do k = KS, KE
                   qflx_x(k,j) = qflx_x(k,j) + QFLX_RHOQ(k,IE,j,XDIR,iq)
                end do
                end do
             end if
          end do
       end if
       call MONITOR_put( monit_east, qflx_x(:,:) )
    end if
    if ( monit_south > 0 ) then
       qflx_y(:,:) = 0.0_RP
       if ( .not. PRC_HAS_S ) then
          do iq = 1, QA
             if ( TRACER_ADVC(iq) .and. TRACER_MASS(iq) == 1.0_RP ) then
                do i = IS, IE
                do k = KS, KE
                   qflx_y(k,i) = qflx_y(k,i) + QFLX_RHOQ(k,i,JS-1,YDIR,iq)
                end do
                end do
             end if
          end do
       end if
       call MONITOR_put( monit_south, qflx_y(:,:) )
    end if
    if ( monit_north > 0 ) then
       qflx_y(:,:) = 0.0_RP
       if ( .not. PRC_HAS_N ) then
          do iq = 1, QA
             if ( TRACER_ADVC(iq) .and. TRACER_MASS(iq) == 1.0_RP ) then
                do i = IS, IE
                do k = KS, KE
                   qflx_y(k,i) = qflx_y(k,i) + QFLX_RHOQ(k,i,JE,YDIR,iq)
                end do
                end do
             end if
          end do
       end if
       call MONITOR_put( monit_north, qflx_y(:,:) )
    end if

    !$acc end data

    return
  end subroutine ATMOS_PHY_TB_driver_calc_tendency

#ifdef SCALE_CUDA
  !-----------------------------------------------------------------------------
  !> ATMOS_PHY_TB_SMG_check_cuda: compute the scheme and the tendencies again with the CUDA
  !> version and log the largest differences to the OpenACC version over the inner domain
  !> (relative to the largest value of each field)
  subroutine ATMOS_PHY_TB_driver_cuda_compare( &
       QFLX_MOMZ, QFLX_MOMX, QFLX_MOMY, QFLX_RHOT, QFLX_RHOQ, &
       MOMZ_t_TB, MOMX_t_TB, MOMY_t_TB, RHOT_t_TB, RHOQ_t_TB, &
       Nu, Ri, Pr, MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2,    &
       BND_D, BND_U )
    use scale_atmos_phy_tb_smg, only: &
       ATMOS_PHY_TB_smg_cuda
    use scale_atmos_phy_tb_common, only: &
       calc_tend_cuda => ATMOS_PHY_TB_calc_tend_cuda
    implicit none
    real(RP), intent(in) :: QFLX_MOMZ(KA,IA,JA,3), QFLX_MOMX(KA,IA,JA,3), QFLX_MOMY(KA,IA,JA,3)
    real(RP), intent(in) :: QFLX_RHOT(KA,IA,JA,3), QFLX_RHOQ(KA,IA,JA,3,QA)
    real(RP), intent(in) :: MOMZ_t_TB(KA,IA,JA), MOMX_t_TB(KA,IA,JA), MOMY_t_TB(KA,IA,JA)
    real(RP), intent(in) :: RHOT_t_TB(KA,IA,JA), RHOQ_t_TB(KA,IA,JA,QA)
    real(RP), intent(in) :: Nu(KA,IA,JA), Ri(KA,IA,JA), Pr(KA,IA,JA)
    real(RP), intent(in) :: MOMZ(KA,IA,JA), MOMX(KA,IA,JA), MOMY(KA,IA,JA)
    real(RP), intent(in) :: POTT(KA,IA,JA), DENS(KA,IA,JA), QTRC(KA,IA,JA,QA), N2(KA,IA,JA)
    logical,  intent(in) :: BND_D, BND_U

    integer, parameter :: nf = 13
    character(len=*), parameter :: names = &
       'QFLX_MOMZ QFLX_MOMX QFLX_MOMY QFLX_RHOT QFLX_RHOQ Nu Ri Pr MOMZ_t MOMX_t MOMY_t RHOT_t RHOQ_t'
    real(RP) :: d(nf), a(nf)
    real(RP) :: d1, d2, d3, d4, d5, d6, d7, d8, d9, d10, d11, d12, d13
    real(RP) :: a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13
    integer  :: k, i, j, n, q, iq, nq
    !---------------------------------------------------------------------------

    if ( .not. allocated(chk_Nu) ) then
       allocate( chk_QFLX_MOMZ(KA,IA,JA,3), chk_QFLX_MOMX(KA,IA,JA,3), chk_QFLX_MOMY(KA,IA,JA,3) )
       allocate( chk_QFLX_RHOT(KA,IA,JA,3), chk_QFLX_RHOQ(KA,IA,JA,3,QA) )
       allocate( chk_MOMZ_t(KA,IA,JA), chk_MOMX_t(KA,IA,JA), chk_MOMY_t(KA,IA,JA), chk_RHOT_t(KA,IA,JA) )
       allocate( chk_RHOQ_t(KA,IA,JA,QA) )
       allocate( chk_Nu(KA,IA,JA), chk_Ri(KA,IA,JA), chk_Pr(KA,IA,JA), chk_TKE(KA,IA,JA) )
       !$acc enter data create(chk_QFLX_MOMZ, chk_QFLX_MOMX, chk_QFLX_MOMY, chk_QFLX_RHOT, chk_QFLX_RHOQ, &
       !$acc     chk_MOMZ_t, chk_MOMX_t, chk_MOMY_t, chk_RHOT_t, chk_RHOQ_t, chk_Nu, chk_Ri, chk_Pr, chk_TKE)
       !$acc enter data copyin(cuda_iq)
    endif

    call ATMOS_PHY_TB_smg_cuda( chk_QFLX_MOMZ, chk_QFLX_MOMX, chk_QFLX_MOMY, chk_QFLX_RHOT, chk_QFLX_RHOQ, &
                                chk_MOMZ_t, chk_MOMX_t, chk_MOMY_t, chk_RHOT_t, chk_RHOQ_t,              &
                                chk_Nu, chk_Ri, chk_Pr, chk_TKE,                                         &
                                MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2                                   )
    call calc_tend_cuda( chk_MOMZ_t, chk_MOMX_t, chk_MOMY_t, chk_RHOT_t, chk_RHOQ_t,                     &
                         chk_QFLX_MOMZ, chk_QFLX_MOMX, chk_QFLX_MOMY, chk_QFLX_RHOT, chk_QFLX_RHOQ,      &
                         cuda_nq, cuda_iq, BND_D, BND_U                                                  )

    d1 = 0.0_RP; d2 = 0.0_RP; d3 = 0.0_RP; d4 = 0.0_RP; d5 = 0.0_RP; d6 = 0.0_RP; d7 = 0.0_RP
    d8 = 0.0_RP; d9 = 0.0_RP; d10 = 0.0_RP; d11 = 0.0_RP; d12 = 0.0_RP; d13 = 0.0_RP
    a1 = 0.0_RP; a2 = 0.0_RP; a3 = 0.0_RP; a4 = 0.0_RP; a5 = 0.0_RP; a6 = 0.0_RP; a7 = 0.0_RP
    a8 = 0.0_RP; a9 = 0.0_RP; a10 = 0.0_RP; a11 = 0.0_RP; a12 = 0.0_RP; a13 = 0.0_RP
    nq = cuda_nq
    !$acc parallel loop collapse(3) default(present) &
    !$acc reduction(max:d1,d2,d3,d4,d5,d6,d7,d8,d9,d10,d11,d12,d13,a1,a2,a3,a4,a5,a6,a7,a8,a9,a10,a11,a12,a13)
    do j = JS, JE
    do i = IS, IE
    do k = KS, KE
       do n = 1, 3
          if ( n == ZDIR .or. k < KE .or. .not. BND_U ) then ! horizontal MOMZ fluxes on the top face: not computed
             d1 = max( d1, abs( chk_QFLX_MOMZ(k,i,j,n) - QFLX_MOMZ(k,i,j,n) ) ); a1 = max( a1, abs( QFLX_MOMZ(k,i,j,n) ) )
          endif
          d2 = max( d2, abs( chk_QFLX_MOMX(k,i,j,n) - QFLX_MOMX(k,i,j,n) ) ); a2 = max( a2, abs( QFLX_MOMX(k,i,j,n) ) )
          d3 = max( d3, abs( chk_QFLX_MOMY(k,i,j,n) - QFLX_MOMY(k,i,j,n) ) ); a3 = max( a3, abs( QFLX_MOMY(k,i,j,n) ) )
          d4 = max( d4, abs( chk_QFLX_RHOT(k,i,j,n) - QFLX_RHOT(k,i,j,n) ) ); a4 = max( a4, abs( QFLX_RHOT(k,i,j,n) ) )
          do q = 1, nq
             iq = cuda_iq(q)
             d5 = max( d5, abs( chk_QFLX_RHOQ(k,i,j,n,iq) - QFLX_RHOQ(k,i,j,n,iq) ) )
             a5 = max( a5, abs( QFLX_RHOQ(k,i,j,n,iq) ) )
          end do
       end do
       d6 = max( d6, abs( chk_Nu(k,i,j) - Nu(k,i,j) ) ); a6 = max( a6, abs( Nu(k,i,j) ) )
       d7 = max( d7, abs( chk_Ri(k,i,j) - Ri(k,i,j) ) ); a7 = max( a7, abs( Ri(k,i,j) ) )
       d8 = max( d8, abs( chk_Pr(k,i,j) - Pr(k,i,j) ) ); a8 = max( a8, abs( Pr(k,i,j) ) )
       d9  = max( d9,  abs( chk_MOMZ_t(k,i,j) - MOMZ_t_TB(k,i,j) ) ); a9  = max( a9,  abs( MOMZ_t_TB(k,i,j) ) )
       d10 = max( d10, abs( chk_MOMX_t(k,i,j) - MOMX_t_TB(k,i,j) ) ); a10 = max( a10, abs( MOMX_t_TB(k,i,j) ) )
       d11 = max( d11, abs( chk_MOMY_t(k,i,j) - MOMY_t_TB(k,i,j) ) ); a11 = max( a11, abs( MOMY_t_TB(k,i,j) ) )
       d12 = max( d12, abs( chk_RHOT_t(k,i,j) - RHOT_t_TB(k,i,j) ) ); a12 = max( a12, abs( RHOT_t_TB(k,i,j) ) )
       do q = 1, nq
          iq = cuda_iq(q)
          d13 = max( d13, abs( chk_RHOQ_t(k,i,j,iq) - RHOQ_t_TB(k,i,j,iq) ) )
          a13 = max( a13, abs( RHOQ_t_TB(k,i,j,iq) ) )
       end do
    enddo
    enddo
    enddo

    d = (/ d1, d2, d3, d4, d5, d6, d7, d8, d9, d10, d11, d12, d13 /)
    a = (/ a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13 /)
    cuda_ncheck = cuda_ncheck + 1
    if ( cuda_ncheck <= 12 .or. mod(cuda_ncheck, 100) == 0 ) then
       LOG_INFO("ATMOS_PHY_TB_driver_cuda_compare",'(a,i8,a,a,a,13es10.2)') 'call', cuda_ncheck, &
          ' max|CUDA-OpenACC|/max|OpenACC| ', names, ':', ( d(n) / max(a(n), tiny(a(n))), n = 1, nf )
    endif

    return
  end subroutine ATMOS_PHY_TB_driver_cuda_compare
#endif

end module mod_atmos_phy_tb_driver
