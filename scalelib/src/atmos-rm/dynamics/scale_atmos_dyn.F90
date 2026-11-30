!-------------------------------------------------------------------------------
!> module Atmosphere / Dynamics FENT + FCT
!!
!! @par Description
!!          Dynamical core for Atmospheric process
!!          Full explicit, no terrain + tracer FCT limiter
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_dyn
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
  public :: ATMOS_DYN_setup
  public :: ATMOS_DYN_finalize
  public :: ATMOS_DYN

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
  ! for communication
  integer,  private              :: I_COMM_DENS = 1
  integer,  private              :: I_COMM_MOMZ = 2
  integer,  private              :: I_COMM_MOMX = 3
  integer,  private              :: I_COMM_MOMY = 4
  integer,  private              :: I_COMM_RHOT = 5
  ! the time averages (DENS_av ...): exchanged at the same time as the state at the end of ATMOS_DYN
  integer,  private              :: I_COMM_DENS_av
  integer,  private              :: I_COMM_MOMZ_av
  integer,  private              :: I_COMM_MOMX_av
  integer,  private              :: I_COMM_MOMY_av
  integer,  private              :: I_COMM_RHOT_av
  integer,  private, allocatable :: I_COMM_PROG(:)
  integer,  private, allocatable :: I_COMM_QTRC(:)

  logical,  private              :: BND_W
  logical,  private              :: BND_E
  logical,  private              :: BND_S
  logical,  private              :: BND_N
  logical,  private              :: BND_D
  logical,  private              :: BND_U

  real(RP), private, allocatable :: num_diff  (:,:,:,:,:)
  real(RP), private, allocatable :: num_diff_q(:,:,:,:)
  real(RP), private, allocatable :: wdamp_coef(:)         ! coefficient for Rayleigh damping of w

  logical,  private              :: DYN_NONE

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_DYN_setup( &
       DYN_Tinteg_Short_TYPE,        &
       DYN_Tinteg_Tracer_TYPE,       &
       DYN_Tinteg_Large_TYPE,        &
       DYN_Tstep_Tracer_TYPE,        &
       DYN_Tstep_Large_TYPE,         &
       DYN_Tstep_Short_TYPE,         &
       DYN_FVM_FLUX_TYPE,            &
       DYN_FVM_FLUX_TYPE_TRACER,     &
       DENS, MOMZ, MOMX, MOMY, RHOT, &
       QTRC, PROG,                   &
       CDZ, CDX, CDY,                &
       FDZ, FDX, FDY,                &
       wdamp_tau,                    &
       wdamp_height,                 &
       FZ,                           &
       none                          )
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD,  &
       PRC_HAS_E, &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_S, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_atmos_grid_cartesC, only: &
       FZG => ATMOS_GRID_CARTESC_FZG
    use scale_comm_cartesC, only: &
       COMM_vars8_init
    use scale_atmos_dyn_common, only: &
       ATMOS_DYN_wdamp_setup
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_setup
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_tinteg_short_setup
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_tinteg_tracer_setup
    use scale_atmos_dyn_tinteg_large, only: &
       ATMOS_DYN_tinteg_large_setup
    use scale_atmos_dyn_tstep_short, only: &
       ATMOS_DYN_tstep_short_setup
    use scale_atmos_dyn_tstep_tracer, only: &
       ATMOS_DYN_tstep_tracer_setup
    use scale_atmos_dyn_tstep_large, only: &
       ATMOS_DYN_tstep_large_setup
    use scale_atmos_dyn_fvm_flux, only: &
       ATMOS_DYN_FVM_flux_setup
    use scale_spnudge, only: &
       SPNUDGE_setup
    implicit none

    character(len=*),  intent(in)    :: DYN_Tinteg_Short_TYPE
    character(len=*),  intent(in)    :: DYN_Tinteg_Tracer_TYPE
    character(len=*),  intent(in)    :: DYN_Tinteg_Large_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Tracer_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Large_TYPE
    character(len=*),  intent(in)    :: DYN_Tstep_Short_TYPE
    character(len=*),  intent(in)    :: DYN_FVM_FLUX_TYPE
    character(len=*),  intent(in)    :: DYN_FVM_FLUX_TYPE_TRACER
    real(RP),          intent(inout) :: DENS(KA,IA,JA)    ! MPI_RECV_INIT requires intent(inout)
    real(RP),          intent(inout) :: MOMZ(KA,IA,JA)
    real(RP),          intent(inout) :: MOMX(KA,IA,JA)
    real(RP),          intent(inout) :: MOMY(KA,IA,JA)
    real(RP),          intent(inout) :: RHOT(KA,IA,JA)
    real(RP),          intent(inout) :: QTRC(KA,IA,JA,QA)
    real(RP),          intent(inout) :: PROG(KA,IA,JA,VA)
    real(RP),          intent(in)    :: CDZ(KA)
    real(RP),          intent(in)    :: CDX(IA)
    real(RP),          intent(in)    :: CDY(JA)
    real(RP),          intent(in)    :: FDZ(KA-1)
    real(RP),          intent(in)    :: FDX(IA-1)
    real(RP),          intent(in)    :: FDY(JA-1)
    real(RP),          intent(in)    :: wdamp_tau
    real(RP),          intent(in)    :: wdamp_height
    real(RP),          intent(in)    :: FZ(0:KA)
    logical, optional, intent(in)    :: none

    integer :: iv, iq
    !---------------------------------------------------------------------------

    DYN_NONE = .false.

    if ( present(none) ) then
       DYN_NONE = none
    endif

    allocate( I_COMM_PROG(max(VA,1)) )
    allocate( I_COMM_QTRC(QA)        )

    if ( .NOT. DYN_NONE ) then
       BND_W = ( .NOT. PRC_HAS_W ) .and. ( .NOT. PRC_TwoD )
       BND_E = ( .NOT. PRC_HAS_E ) .and. ( .NOT. PRC_TwoD )
       BND_S = .NOT. PRC_HAS_S
       BND_N = .NOT. PRC_HAS_N
       BND_D = .NOT. PRC_HAS_D
       BND_U = .NOT. PRC_HAS_U

       allocate( num_diff  (KA,IA,JA,5,3) )
       allocate( num_diff_q(KA,IA,JA,3)   )
       allocate( wdamp_coef(KA)           )
       num_diff  (:,:,:,:,:) = UNDEF
       num_diff_q(:,:,:,:)   = UNDEF

       call ATMOS_DYN_FVM_flux_setup     ( DYN_FVM_FLUX_TYPE,            & ! [IN]
                                           DYN_FVM_FLUX_TYPE_TRACER      ) ! [IN]

       call ATMOS_DYN_tstep_short_setup

       call ATMOS_DYN_tstep_tracer_setup ( DYN_Tstep_Tracer_TYPE         ) ! [IN]

       call ATMOS_DYN_tstep_large_setup  ( DYN_Tstep_Large_TYPE,         & ! [IN]
                                           DENS, MOMZ, MOMX, MOMY, RHOT, & ! [INOUT]
                                           QTRC, PROG                    ) ! [INOUT]

       call ATMOS_DYN_Tinteg_short_setup ( DYN_Tinteg_Short_TYPE, DYN_Tstep_Short_TYPE  ) ! [IN]

       call ATMOS_DYN_Tinteg_tracer_setup( DYN_Tinteg_Tracer_TYPE ) ! [IN]

       call ATMOS_DYN_Tinteg_large_setup ( DYN_Tinteg_Large_TYPE  ) ! [IN]

       ! numerical diffusion
       call ATMOS_DYN_FVM_numfilter_setup( num_diff, num_diff_q,      & ! [INOUT]
                                        CDZ, CDX, CDY, FDZ, FDX, FDY, & ! [IN]
                                        BND_D, BND_U                  ) ! [IN]
       ! sponge layer
       call ATMOS_DYN_wdamp_setup( wdamp_coef(:),           & ! [INOUT]
                                   wdamp_tau, wdamp_height, & ! [IN]
                                   FZG(:), BND_D, BND_U     ) ! [IN]

       ! setup for spectral nudging
       call SPNUDGE_setup( KA, KS, KE, IA, IS, IE, JA, JS, JE )

       call COMM_vars8_init( 'DENS', DENS, I_COMM_DENS )
       call COMM_vars8_init( 'MOMZ', MOMZ, I_COMM_MOMZ )
       call COMM_vars8_init( 'MOMX', MOMX, I_COMM_MOMX )
       call COMM_vars8_init( 'MOMY', MOMY, I_COMM_MOMY )
       call COMM_vars8_init( 'RHOT', RHOT, I_COMM_RHOT )
#ifdef _OPENACC
       ! GPU: buffers of their own for the time averages, after those of PROG and QTRC, so that
       ! both exchanges run at the same time (the arrays are given at each exchange; the
       ! registered one gives only the shape)
       I_COMM_DENS_av = 5 + VA + QA + 1
       I_COMM_MOMZ_av = 5 + VA + QA + 2
       I_COMM_MOMX_av = 5 + VA + QA + 3
       I_COMM_MOMY_av = 5 + VA + QA + 4
       I_COMM_RHOT_av = 5 + VA + QA + 5
       call COMM_vars8_init( 'DENS_av', DENS, I_COMM_DENS_av )
       call COMM_vars8_init( 'MOMZ_av', MOMZ, I_COMM_MOMZ_av )
       call COMM_vars8_init( 'MOMX_av', MOMX, I_COMM_MOMX_av )
       call COMM_vars8_init( 'MOMY_av', MOMY, I_COMM_MOMY_av )
       call COMM_vars8_init( 'RHOT_av', RHOT, I_COMM_RHOT_av )
#else
       ! CPU: the time averages reuse the buffers of the state after its exchange, as in the
       ! original (persistent requests are a limited resource, e.g. COMM_vsize_max_pc on A64FX)
       I_COMM_DENS_av = I_COMM_DENS
       I_COMM_MOMZ_av = I_COMM_MOMZ
       I_COMM_MOMX_av = I_COMM_MOMX
       I_COMM_MOMY_av = I_COMM_MOMY
       I_COMM_RHOT_av = I_COMM_RHOT
#endif

       !$acc enter data copyin(num_diff, num_diff_q, wdamp_coef)

    else

       call COMM_vars8_init( 'DENS', DENS, I_COMM_DENS )
       call COMM_vars8_init( 'MOMZ', MOMZ, I_COMM_MOMZ )
       call COMM_vars8_init( 'MOMX', MOMX, I_COMM_MOMX )
       call COMM_vars8_init( 'MOMY', MOMY, I_COMM_MOMY )
       call COMM_vars8_init( 'RHOT', RHOT, I_COMM_RHOT )

       do iv = 1, VA
          I_COMM_PROG(iv) = 5 + iv
          call COMM_vars8_init( 'PROG', PROG(:,:,:,iv), I_COMM_PROG(iv) )
       enddo

       do iq = 1, QA
          I_COMM_QTRC(iq) = 5 + VA + iq
          call COMM_vars8_init( 'QTRC', QTRC(:,:,:,iq), I_COMM_QTRC(iq) )
       enddo

    endif

    return
  end subroutine ATMOS_DYN_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_DYN_finalize
    use scale_atmos_dyn_tstep_large, only: &
       ATMOS_DYN_Tstep_large_finalize
    use scale_atmos_dyn_tinteg_short, only: &
       ATMOS_DYN_Tinteg_short_finalize
    use scale_atmos_dyn_tinteg_tracer, only: &
       ATMOS_DYN_Tinteg_tracer_finalize
    use scale_atmos_dyn_fvm_numfilter, only: &
       ATMOS_DYN_FVM_numfilter_finalize
    use scale_spnudge, only: &
       SPNUDGE_finalize

    deallocate( I_COMM_PROG )
    deallocate( I_COMM_QTRC )

    if ( .NOT. DYN_NONE ) then

       call ATMOS_DYN_Tstep_large_finalize

       call ATMOS_DYN_Tinteg_short_finalize

       call ATMOS_DYN_Tinteg_tracer_finalize

       call ATMOS_DYN_FVM_numfilter_finalize

       call SPNUDGE_finalize

       deallocate( num_diff   )
       deallocate( num_diff_q )
       deallocate( wdamp_coef )
    end if

    return
  end subroutine ATMOS_DYN_finalize
  !-----------------------------------------------------------------------------
  !> Dynamical Process
  subroutine ATMOS_DYN( &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    QTRC,    &
       PROG,                                                 &
       DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
       DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, &
       CORIOLIS,                                             &
       CDZ, CDX, CDY, FDZ, FDX, FDY,                         &
       RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   &
       PHI, GSQRT,                                           &
       J13G, J23G, J33G, MAPF,                               &
       AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          &
       REF_dens, REF_pott, REF_qv, REF_pres,                 &
       ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 &
       ND_SFC_FACT, ND_USE_RS,                               &
       BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    &
       DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          &
       DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          &
       DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    &
       DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    &
       MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       &
       divdmp_coef,                                          &
       FLAG_TRACER_SPLIT_TEND,                               &
       FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       &
       FLAG_FCT_ALONG_STREAM, FLAG_FCT_ONLY_LOWER,           &
       USE_AVERAGE,                                          &
       I_QV,                                                 &
       DTSEC, DTSEC_ADV, DTSEC_DYN                           )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait, &
       COMM_vars8_multi, &
       COMM_wait_multi, &
       COMM_vars8_multi4, &
       COMM_wait_multi4
    use scale_atmos_dyn_tinteg_large, only: &
       ATMOS_DYN_tinteg_large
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

    real(RP), intent(in)    :: DENS_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMZ_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMX_tp(KA,IA,JA)
    real(RP), intent(in)    :: MOMY_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOT_tp(KA,IA,JA)
    real(RP), intent(in)    :: RHOQ_tp(KA,IA,JA,QA)

    real(RP), intent(in)    :: CORIOLIS(IA,JA)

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

    real(RP), intent(in)    :: divdmp_coef

    logical,  intent(in)    :: FLAG_TRACER_SPLIT_TEND
    logical,  intent(in)    :: FLAG_FCT_MOMENTUM
    logical,  intent(in)    :: FLAG_FCT_T
    logical,  intent(in)    :: FLAG_FCT_TRACER
    logical,  intent(in)    :: FLAG_FCT_ALONG_STREAM
    logical,  intent(in)    :: FLAG_FCT_ONLY_LOWER

    logical,  intent(in)    :: USE_AVERAGE

    integer,  intent(in)    :: I_QV

    real(DP), intent(in)    :: DTSEC
    real(DP), intent(in)    :: DTSEC_ADV
    real(DP), intent(in)    :: DTSEC_DYN

    ! for time integartion
#ifdef _OPENACC
    real(RP), allocatable, save :: DENS00(:,:,:)
#else
    real(RP) :: DENS00(KA,IA,JA)
#endif

    ! For tracer advection
    real(RP) :: dt
    integer  :: nstep
    integer  :: i, j, k, iq, n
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
#endif
!$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, PROG, DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, &
    !$acc     QTRC_av) copyin(DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, CORIOLIS, CDZ, CDX, CDY, &
    !$acc     FDZ, FDX, FDY, RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY, PHI, GSQRT, J13G, J23G, MAPF, AQ_R, AQ_CV, &
    !$acc     AQ_CP, AQ_MASS, REF_dens, REF_pott, REF_qv, REF_pres, BND_IQ, DAMP_DENS, DAMP_VELZ, DAMP_VELX, &
    !$acc     DAMP_VELY, DAMP_POTT, DAMP_QTRC, DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX, &
    !$acc     DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC, MFLUX_OFFSET_X, MFLUX_OFFSET_Y) &
    !$acc     create(DENS00) async

    LOG_PROGRESS(*) 'atmosphere / dynamics'

    dt = real(DTSEC, kind=RP)

    if ( DYN_NONE ) then

       call PROF_rapstart("DYN_Tinteg", 2)

       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          DENS00(k,i,j) = DENS(k,i,j) ! save previous value

          DENS  (k,i,j) = DENS(k,i,j) + DENS_tp(k,i,j) * dt
       enddo
       enddo
       enddo

       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMZ(k,i,j) = MOMZ(k,i,j) + MOMZ_tp(k,i,j) * dt
       enddo
       enddo
       enddo

       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMX(k,i,j) = MOMX(k,i,j) + MOMX_tp(k,i,j) * dt
       enddo
       enddo
       enddo

       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          MOMY(k,i,j) = MOMY(k,i,j) + MOMY_tp(k,i,j) * dt
       enddo
       enddo
       enddo

       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOT(k,i,j) = RHOT(k,i,j) + RHOT_tp(k,i,j) * dt
       enddo
       enddo
       enddo

       !$acc parallel loop async collapse(3) default(present)
       do iq = 1, QA
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          QTRC(k,i,j,iq) = max( 0.0_RP, &
                                QTRC(k,i,j,iq) * DENS00(k,i,j) + RHOQ_tp(k,i,j,iq) * dt &
                              ) / DENS(k,i,j)
       enddo
       enddo
       enddo
       enddo

       call COMM_vars8_multi( (/ I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /), &
                              DENS, MOMZ, MOMX, MOMY, RHOT )
       call COMM_vars8_multi4( QTRC(:,:,:,1:QA), I_COMM_QTRC(1:QA) )

       call COMM_wait_multi( (/ I_COMM_DENS, I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /), &
                             DENS, MOMZ, MOMX, MOMY, RHOT, FILL_BND=.false. )
       call COMM_wait_multi4( QTRC(:,:,:,1:QA), I_COMM_QTRC(1:QA), .false. )

       if ( USE_AVERAGE ) then
          !$acc kernels
          DENS_av(:,:,:)   = DENS(:,:,:)
          MOMZ_av(:,:,:)   = MOMZ(:,:,:)
          MOMX_av(:,:,:)   = MOMX(:,:,:)
          MOMY_av(:,:,:)   = MOMY(:,:,:)
          RHOT_av(:,:,:)   = RHOT(:,:,:)
          QTRC_av(:,:,:,:) = QTRC(:,:,:,:)
          !$acc end kernels
       endif

       call PROF_rapend("DYN_Tinteg", 2)

    else ! DYN_NONE == .false. (no early return: the routine is one OpenACC data region)

    call PROF_rapstart("DYN_Tinteg", 2)

    nstep = DTSEC / DTSEC_ADV

    do n = 1, nstep

    call ATMOS_DYN_tinteg_large( DENS,    MOMZ,    MOMX,    MOMY,    RHOT,    QTRC,    & ! [INOUT]
                                 PROG,                                                 & ! [INOUT]
                                 DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, & ! [INOUT]
                                 num_diff, num_diff_q,                                 & ! [OUT;WORK]
                                 DENS_tp, MOMZ_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOQ_tp, & ! [IN]
                                 CORIOLIS,                                             & ! [IN]
                                 CDZ, CDX, CDY, FDZ, FDX, FDY,                         & ! [IN]
                                 RCDZ, RCDX, RCDY, RFDZ, RFDX, RFDY,                   & ! [IN]
                                 PHI, GSQRT,                                           & ! [IN]
                                 J13G, J23G, J33G, MAPF,                               & ! [IN]
                                 AQ_R, AQ_CV, AQ_CP, AQ_MASS,                          & ! [IN]
                                 REF_dens, REF_pott, REF_qv, REF_pres,                 & ! [IN]
                                 BND_W, BND_E, BND_S, BND_N, BND_D, BND_U, PRC_TwoD,   & ! [IN]
                                 ND_COEF, ND_COEF_Q, ND_LAPLACIAN_NUM,                 & ! [IN]
                                 ND_SFC_FACT, ND_USE_RS,                               & ! [IN]
                                 BND_QA, BND_IQ, BND_SMOOTHER_FACT,                    & ! [IN]
                                 DAMP_DENS,       DAMP_VELZ,       DAMP_VELX,          & ! [IN]
                                 DAMP_VELY,       DAMP_POTT,       DAMP_QTRC,          & ! [IN]
                                 DAMP_alpha_DENS, DAMP_alpha_VELZ, DAMP_alpha_VELX,    & ! [IN]
                                 DAMP_alpha_VELY, DAMP_alpha_POTT, DAMP_alpha_QTRC,    & ! [IN]
                                 MFLUX_OFFSET_X, MFLUX_OFFSET_Y,                       & ! [IN]
                                 wdamp_coef, divdmp_coef,                              & ! [IN]
                                 FLAG_TRACER_SPLIT_TEND,                               & ! [IN]
                                 FLAG_FCT_MOMENTUM, FLAG_FCT_T, FLAG_FCT_TRACER,       & ! [IN]
                                 FLAG_FCT_ALONG_STREAM, FLAG_FCT_ONLY_LOWER,           & ! [IN]
                                 USE_AVERAGE .and. (n==nstep),                         & ! [IN]
                                 I_QV,                                                 & ! [IN]
                                 DTSEC_ADV, DTSEC_DYN                                  ) ! [IN]

    enddo

    if( BND_D .or. BND_U ) then
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present) private(k)
       do j  = JSB, JEB
       do i  = ISB, IEB
          if( BND_D ) then
             !DENS(   1:KS-1,i,j) = DENS(KS,i,j)
             do k = 1, KS-1
                MOMZ(k,i,j) = 0.0_RP
             enddo
             do k = 1, KS-1
                MOMX(k,i,j) = MOMX(KS,i,j)
             enddo
             do k = 1, KS-1
                MOMY(k,i,j) = MOMY(KS,i,j)
             enddo
             do k = 1, KS-1
                RHOT(k,i,j) = RHOT(KS,i,j)
             enddo
          endif
          if( BND_U ) then
             !DENS(KE+1:KA,  i,j) = DENS(KE,i,j)
             do k = KE+1, KA
                MOMZ(k,  i,j) = 0.0_RP
             enddo
             do k = KE+1, KA
                MOMX(k,  i,j) = MOMX(KE,i,j)
             enddo
             do k = KE+1, KA
                MOMY(k,  i,j) = MOMY(KE,i,j)
             enddo
             do k = KE+1, KA
                RHOT(k,  i,j) = RHOT(KE,i,j)
             enddo
          endif
       enddo
       enddo

    endif

    ! GPU: the exchanges of the state and of the time averages run at the same time;
    ! CPU: the averages reuse the state's buffers, so the state's exchange ends first
    call COMM_vars8_multi( (/ I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /), MOMZ, MOMX, MOMY, RHOT )
#ifndef _OPENACC
    call COMM_wait_multi( (/ I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /), MOMZ, MOMX, MOMY, RHOT, &
                          FILL_BND=.false. )
#endif

    if ( USE_AVERAGE ) then

    if( BND_D .or. BND_U ) then
       !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
       !$acc parallel loop async collapse(2) default(present) private(k)
       do j  = JSB, JEB
       do i  = ISB, IEB
          if( BND_D ) then
             do k = 1, KS-1
                DENS_av(k,i,j) = DENS_av(KS,i,j)
             enddo
             do k = 1, KS-1
                MOMZ_av(k,i,j) = 0.0_RP
             enddo
             do k = 1, KS-1
                MOMX_av(k,i,j) = MOMX_av(KS,i,j)
             enddo
             do k = 1, KS-1
                MOMY_av(k,i,j) = MOMY_av(KS,i,j)
             enddo
             do k = 1, KS-1
                RHOT_av(k,i,j) = RHOT_av(KS,i,j)
             enddo
          endif
          if( BND_U ) then
             do k = KE+1, KA
                DENS_av(k,  i,j) = DENS_av(KE,i,j)
             enddo
             do k = KE+1, KA
                MOMZ_av(k,  i,j) = 0.0_RP
             enddo
             do k = KE+1, KA
                MOMX_av(k,  i,j) = MOMX_av(KE,i,j)
             enddo
             do k = KE+1, KA
                MOMY_av(k,  i,j) = MOMY_av(KE,i,j)
             enddo
             do k = KE+1, KA
                RHOT_av(k,  i,j) = RHOT_av(KE,i,j)
             enddo
          endif
       enddo
       enddo

    endif

    call COMM_vars8_multi( (/ I_COMM_DENS_av, I_COMM_MOMZ_av, I_COMM_MOMX_av, I_COMM_MOMY_av, I_COMM_RHOT_av /), &
                           DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av )

    endif

#ifdef _OPENACC
    call COMM_wait_multi( (/ I_COMM_MOMZ, I_COMM_MOMX, I_COMM_MOMY, I_COMM_RHOT /), MOMZ, MOMX, MOMY, RHOT, &
                          FILL_BND=.false. )
#endif
    if ( USE_AVERAGE ) then
       call COMM_wait_multi( (/ I_COMM_DENS_av, I_COMM_MOMZ_av, I_COMM_MOMX_av, I_COMM_MOMY_av, I_COMM_RHOT_av /), &
                             DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, FILL_BND=.false. )
    endif

    call PROF_rapend  ("DYN_Tinteg", 2)

    endif ! DYN_NONE

    !$acc end data

    return
  end subroutine ATMOS_DYN

end module scale_atmos_dyn
