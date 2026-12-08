!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Turbulence
!!
!! @par Description
!!          Sub-grid scale turbulence process
!!          Smagolinsky-type
!!
!! @author Team SCALE
!!
!! @par Reference
!!  - Brown et al., 1994:
!!    Large-eddy simulaition of stable atmospheric boundary layers with a revised stochastic subgrid model.
!!    Roy. Meteor. Soc., 120, 1485-1512
!!  - Scotti et al., 1993:
!!    Generalized Smagorinsky model for anisotropic grids.
!!    Phys. Fluids A, 5, 2306-2308
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_phy_tb_smg
#ifdef SCALE_CUDA
  use iso_c_binding, only: c_intptr_t
#endif
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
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
  public :: ATMOS_PHY_TB_smg_setup
  public :: ATMOS_PHY_TB_smg_finalize
  public :: ATMOS_PHY_TB_smg
#ifdef SCALE_CUDA
  public :: ATMOS_PHY_TB_smg_cuda
#endif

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
  real(RP), private, parameter   :: OneOverThree  = 1.0_RP / 3.0_RP
  real(RP), private, parameter   :: twoOverThree  = 2.0_RP / 3.0_RP
  real(RP), private, parameter   :: FourOverThree = 4.0_RP / 3.0_RP

  real(RP), private              :: Cs            = 0.13_RP ! Smagorinsky constant (Scotti et al. 1993)
  real(RP), private, parameter   :: PrN           = 0.7_RP  ! Prandtl number in neutral conditions
  real(RP), private, parameter   :: RiC           = 0.25_RP ! critical Richardson number
  real(RP), private, parameter   :: FmC           = 16.0_RP ! fum = sqrt(1 - c*Ri)
  real(RP), private, parameter   :: FhB           = 40.0_RP ! fuh = sqrt(1 - b*Ri)/PrN
  real(RP), private              :: RPrN                    ! 1 / PrN
  real(RP), private              :: RRiC                    ! 1 / RiC
  real(RP), private              :: PrNovRiC                ! PrN / RiC

  ! for backscatter
  real(RP), private, parameter   :: CB   = 1.4_RP
  real(RP), private, parameter   :: CBt  = 0.45_RP
  real(RP), private, parameter   :: aN   = 0.47958315233127197_RP ! a_N = sqrt(0.23)
  real(RP), private, parameter   :: atN4 = 0.09_RP                 ! a_{\theta N}^4 = 0.3**2
  real(RP), private, parameter   :: C1o  = aN**3
  real(RP), private, parameter   :: D1o  = PrN * atN4 / aN

  real(RP), private, allocatable :: lambda0(:,:,:)
  real(RP), private, allocatable :: lambda (:,:,:)

  real(RP), private              :: ATMOS_PHY_TB_SMG_NU_MAX      = 10000.0_RP
  logical,  private              :: ATMOS_PHY_TB_SMG_backscatter = .false.
  logical,  private              :: ATMOS_PHY_TB_SMG_bottom      = .true.
  logical,  private              :: ATMOS_PHY_TB_SMG_implicit    = .false.
  logical,  private              :: ATMOS_PHY_TB_SMG_horizontal  = .false.

  real(RP), private              :: tke_fact

  logical,  private              :: BND_D = .true.
  logical,  private              :: BND_U = .true.

  ! the scheme in CUDA C++ (scale_atmos_phy_tb_smg_cuda.cu); the driver also takes the tendencies
  ! from the fluxes in CUDA C++ when use_cuda is set
#ifdef SCALE_CUDA
  logical,  public, protected    :: ATMOS_PHY_TB_SMG_use_cuda   = .true.  !< use the CUDA version
#else
  logical,  public, protected    :: ATMOS_PHY_TB_SMG_use_cuda   = .false.
#endif
  logical,  public, protected    :: ATMOS_PHY_TB_SMG_check_cuda = .false. !< compute every call with both versions and log the differences
#ifdef SCALE_CUDA
  integer(c_intptr_t), private   :: cuda_stream  !< the OpenACC queue (see COMM_setup)
  integer,  private              :: cuda_nq = -1 !< advected tracers
  integer,  private, parameter   :: CUDA_MAX_TRACERS = 64 !< advected tracers of the CUDA version (kMaxTracers)
  integer,  private, allocatable :: cuda_iq(:)

  interface
     subroutine atmos_phy_tb_smg_cuda_c( &
          KA, KS, KE, IA, IS, IE, JA, JS, JE, bnd_d, bnd_u, nq, iq, par, stream, &
          MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2, lambda,                       &
          RCDZ, RFDZ, FDZ, RCDX, RFDX, FDX, RCDY, RFDY, FDY,                    &
          qflx_momz, qflx_momx, qflx_momy, qflx_rhot, qflx_rhoq,                &
          MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t, nu, Ri, Pr, TKE ) bind(C, name="atmos_phy_tb_smg_cuda")
       use iso_c_binding, only: c_int, c_double, c_intptr_t
       integer(c_int),      value :: KA, KS, KE, IA, IS, IE, JA, JS, JE, bnd_d, bnd_u, nq
       integer(c_int),      intent(in) :: iq(*)
       real(c_double),      intent(in) :: par(*)
       integer(c_intptr_t), value :: stream
       real(c_double),      intent(in) :: MOMZ(*), MOMX(*), MOMY(*), POTT(*), DENS(*), QTRC(*), N2(*), lambda(*)
       real(c_double),      intent(in) :: RCDZ(*), RFDZ(*), FDZ(*), RCDX(*), RFDX(*), FDX(*), RCDY(*), RFDY(*), FDY(*)
       real(c_double)                  :: qflx_momz(*), qflx_momx(*), qflx_momy(*), qflx_rhot(*), qflx_rhoq(*)
       real(c_double)                  :: MOMZ_t(*), MOMX_t(*), MOMY_t(*), RHOT_t(*), RHOQ_t(*)
       real(c_double)                  :: nu(*), Ri(*), Pr(*), TKE(*)
     end subroutine atmos_phy_tb_smg_cuda_c
  end interface
#endif

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_PHY_TB_smg_setup( &
       FZ, CZ, CDX, CDY, MAPF, &
       horizontal )
    use scale_prc, only: &
       PRC_abort, &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_3Drank => PRC_2Drank, &
       PRC_HAS_D, &
       PRC_HAS_U, &
       PRC_LOCAL_COMM_Z
    use scale_comm_cartesC, only: &
       COMM_datatype
    use scale_const, only: &
       KARMAN  => CONST_KARMAN
    implicit none

    real(RP), intent(in) :: FZ  (0:KA,IA,JA)
    real(RP), intent(in) :: CZ  (  KA,IA,JA)
    real(RP), intent(in) :: CDX (IA)
    real(RP), intent(in) :: CDY (JA)
    real(RP), intent(in) :: MAPF(IA,JA,2)

    logical,  intent(in), optional :: horizontal

    real(RP) :: ATMOS_PHY_TB_SMG_Cs
    real(RP) :: ATMOS_PHY_TB_SMG_filter_fact
    logical  :: ATMOS_PHY_TB_SMG_consistent_tke

    namelist / PARAM_ATMOS_PHY_TB_SMG / &
       ATMOS_PHY_TB_SMG_Cs,             &
       ATMOS_PHY_TB_SMG_NU_MAX,         &
       ATMOS_PHY_TB_SMG_filter_fact,    &
       ATMOS_PHY_TB_SMG_bottom,         &
       ATMOS_PHY_TB_SMG_backscatter,    &
       ATMOS_PHY_TB_SMG_implicit,       &
       ATMOS_PHY_TB_SMG_consistent_tke, &
       ATMOS_PHY_TB_SMG_horizontal,     &
       ATMOS_PHY_TB_SMG_use_cuda,       &
       ATMOS_PHY_TB_SMG_check_cuda

    real(RP) :: FZG_SURFACE(IA,JA)
    integer :: KKS, KKE
    integer :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_PHY_TB_smg_setup",*) 'Setup'
    LOG_INFO("ATMOS_PHY_TB_smg_setup",*) 'Smagorinsky-type Eddy Viscocity Model'

    ATMOS_PHY_TB_SMG_Cs             = Cs
    ATMOS_PHY_TB_SMG_filter_fact    = 2.0_RP
    ATMOS_PHY_TB_SMG_consistent_tke = .true.

    if ( present(horizontal) ) ATMOS_PHY_TB_SMG_horizontal = horizontal

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_TB_SMG,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_PHY_TB_smg_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_PHY_TB_smg_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_TB_SMG. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_PHY_TB_SMG)

#ifdef SCALE_CUDA
    if ( ATMOS_PHY_TB_SMG_use_cuda .or. ATMOS_PHY_TB_SMG_check_cuda ) then
       if ( ATMOS_PHY_TB_SMG_backscatter .or. ATMOS_PHY_TB_SMG_implicit .or. ATMOS_PHY_TB_SMG_horizontal ) then
          LOG_ERROR("ATMOS_PHY_TB_smg_setup",*) 'the CUDA version has no backscatter, implicit or horizontal option; ', &
                                                 'set ATMOS_PHY_TB_SMG_use_cuda = .false. and ', &
                                                 'ATMOS_PHY_TB_SMG_check_cuda = .false. in PARAM_ATMOS_PHY_TB_SMG'
          call PRC_abort
       endif
       if ( RP /= 8 ) then
          LOG_ERROR("ATMOS_PHY_TB_smg_setup",*) 'the CUDA version needs double precision'
          call PRC_abort
       endif
       if ( count( TRACER_ADVC(1:QA) ) > CUDA_MAX_TRACERS ) then
          LOG_ERROR("ATMOS_PHY_TB_smg_setup",*) 'the CUDA version handles up to ', CUDA_MAX_TRACERS, ' advected tracers (', &
                                                 count( TRACER_ADVC(1:QA) ), ' registered); ', &
                                                 'set ATMOS_PHY_TB_SMG_use_cuda = .false. and ', &
                                                 'ATMOS_PHY_TB_SMG_check_cuda = .false. in PARAM_ATMOS_PHY_TB_SMG'
          call PRC_abort
       endif
    endif
#else
    if ( ATMOS_PHY_TB_SMG_use_cuda .or. ATMOS_PHY_TB_SMG_check_cuda ) then
       LOG_ERROR("ATMOS_PHY_TB_smg_setup",*) 'ATMOS_PHY_TB_SMG_use_cuda and ATMOS_PHY_TB_SMG_check_cuda need the CUDA build (SCALE_ENABLE_CUDA=T)'
       call PRC_abort
    endif
#endif

    Cs = ATMOS_PHY_TB_SMG_Cs

    RPrN     = 1.0_RP / PrN
    RRiC     = 1.0_RP / RiC
    PrNovRiC = ( 1.0_RP - PrN ) * RRiC

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = KS-1
    if( BND_D ) KKS = KS
    KKE = KE+1
    if( BND_U ) KKE = KE

    allocate( lambda0(KA,IA,JA) )
    allocate( lambda (KA,IA,JA) )

#ifdef DEBUG
    lambda0(:,:,:) = UNDEF
    lambda (:,:,:) = UNDEF
#endif
    if ( ATMOS_PHY_TB_SMG_horizontal ) then
       !$omp parallel do collapse(2)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
       do k = KKS, KKE
          lambda0(k,i,j) = Cs * sqrt( CDX(i) * CDY(j) / ( MAPF(i,j,1) * MAPF(i,j,2) ) )
          lambda (k,i,j) = lambda0(k,i,j)
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       ATMOS_PHY_TB_SMG_consistent_tke = .false.
       ATMOS_PHY_TB_SMG_implicit       = .false. ! flux in the z-direction is not necessary
       ATMOS_PHY_TB_SMG_backscatter    = .false.
    else
       !$omp parallel do collapse(2)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
       do k = KKS, KKE
          lambda0(k,i,j) = Cs * mixlen( FZ(k,i,j) - FZ(k-1,i,j),     &
                                        CDX(i) / MAPF(i,j,1),        &
                                        CDY(j) / MAPF(i,j,2),        &
                                        ATMOS_PHY_TB_SMG_filter_fact )
       enddo
       enddo
       enddo
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       if ( ATMOS_PHY_TB_SMG_bottom ) then

          if( PRC_3Drank(PRC_myrank,3) == 0 ) then
             FZG_SURFACE(:,:) = FZ(KS-1,:,:)
          endif
          call MPI_Bcast(FZG_SURFACE, IA*JA, COMM_datatype, 0, PRC_LOCAL_COMM_Z, ierr)

          !$omp parallel do collapse(2)
          do j = JS-1, JE+1
          do i = IS-1, IE+1
          do k = KKS, KKE
             lambda(k,i,j) = sqrt( 1.0_RP / ( 1.0_RP / lambda0(k,i,j)**2 + 1.0_RP / ( KARMAN*(CZ(k,i,j)-FZG_SURFACE(i,j)) )**2 ) )
          enddo
          enddo
          enddo
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       else
          !$omp parallel do collapse(2)
          do j = JS-1, JE+1
          do i = IS-1, IE+1
          do k = KKS, KKE
             lambda(k,i,j) = lambda0(k,i,j)
          enddo
          enddo
          enddo
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       end if
    end if

    ! flag for isotropic stress tensor
    if ( ATMOS_PHY_TB_SMG_consistent_tke ) then
       tke_fact = 1.0_RP
    else
       tke_fact = 0.0_RP ! neglect
    end if

    !$acc enter data copyin(lambda0, lambda)

    return
  end subroutine ATMOS_PHY_TB_smg_setup

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_PHY_TB_smg_finalize
    !$acc exit data delete(lambda0, lambda)

    deallocate( lambda0 )
    deallocate( lambda  )

    return
  end subroutine ATMOS_PHY_TB_smg_finalize

  !-----------------------------------------------------------------------------
  subroutine ATMOS_PHY_TB_smg( &
       qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, &
       qflx_sgs_rhot, qflx_sgs_rhoq,                &
       MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t,      &
       Nu, Ri, Pr,                                  &
       MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2,      &
       FZ, FDZ, RCDZ, RFDZ, CDX, FDX, CDY, FDY,     &
       GSQRT, J13G, J23G, J33G, MAPF, dt            )
    use scale_precision
    use scale_atmos_grid_cartesC_index
    use scale_tracer
    use scale_const, only: &
       EPS  => CONST_EPS, &
       GRAV => CONST_GRAV
    use scale_file_history, only: &
       FILE_HISTORY_in
    use scale_atmos_phy_tb_common, only: &
       calc_strain_tensor => ATMOS_PHY_TB_calc_strain_tensor, &
       diffusion_solver   => ATMOS_PHY_TB_diffusion_solver,   &
       calc_tend_momz     => ATMOS_PHY_TB_calc_tend_momz,     &
       calc_tend_momx     => ATMOS_PHY_TB_calc_tend_momx,     &
       calc_tend_momy     => ATMOS_PHY_TB_calc_tend_momy,     &
       calc_flux_phi      => ATMOS_PHY_TB_calc_flux_phi
    use scale_atmos_hydrometeor, only: &
       I_QV
    use scale_random, only: &
       RANDOM_normal
    implicit none

    ! SGS flux
    real(RP), intent(out) :: qflx_sgs_momz(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_momx(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_momy(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_rhot(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_rhoq(KA,IA,JA,3,QA)

    real(RP), intent(out) :: MOMZ_t       (KA,IA,JA)
    real(RP), intent(out) :: MOMX_t       (KA,IA,JA)
    real(RP), intent(out) :: MOMY_t       (KA,IA,JA)
    real(RP), intent(out) :: RHOT_t       (KA,IA,JA)
    real(RP), intent(out) :: RHOQ_t       (KA,IA,JA,QA) ! tendency of rho * QTRC

    real(RP), intent(out) :: nu           (KA,IA,JA)    ! eddy viscosity (center)
    real(RP), intent(out) :: Ri           (KA,IA,JA)    ! Richardson number
    real(RP), intent(out) :: Pr           (KA,IA,JA)    ! Prantle number

    real(RP), intent(in)  :: MOMZ         (KA,IA,JA)
    real(RP), intent(in)  :: MOMX         (KA,IA,JA)
    real(RP), intent(in)  :: MOMY         (KA,IA,JA)
    real(RP), intent(in)  :: POTT         (KA,IA,JA)
    real(RP), intent(in)  :: DENS         (KA,IA,JA)
    real(RP), intent(in)  :: QTRC         (KA,IA,JA,QA)
    real(RP), intent(in)  :: N2           (KA,IA,JA)

    real(RP), intent(in)  :: FZ           (0:KA,IA,JA)
    real(RP), intent(in)  :: FDZ          (KA-1)
    real(RP), intent(in)  :: RCDZ         (KA)
    real(RP), intent(in)  :: RFDZ         (KA-1)
    real(RP), intent(in)  :: CDX          (IA)
    real(RP), intent(in)  :: FDX          (IA-1)
    real(RP), intent(in)  :: CDY          (JA)
    real(RP), intent(in)  :: FDY          (JA-1)

    real(RP), intent(in)  :: GSQRT         (KA,IA,JA,7) !< vertical metrics {G}^1/2
    real(RP), intent(in)  :: J13G          (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)  :: J23G          (KA,IA,JA,7) !< (1,3) element of Jacobian matrix
    real(RP), intent(in)  :: J33G                       !< (3,3) element of Jacobian matrix
    real(RP), intent(in)  :: MAPF(IA,JA,2,4)            !< map factor
    real(DP), intent(in)  :: dt

    ! tke
#ifdef _OPENACC
    real(RP), allocatable, save :: TKE(:,:,:)
#else
    real(RP) :: TKE(KA,IA,JA)
#endif

    ! deformation rate tensor
#ifdef _OPENACC
    real(RP), allocatable, save :: S33_C(:,:,:)
#else
    real(RP) :: S33_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S11_C(:,:,:)
#else
    real(RP) :: S11_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S22_C(:,:,:)
#else
    real(RP) :: S22_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S31_C(:,:,:)
#else
    real(RP) :: S31_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S12_C(:,:,:)
#else
    real(RP) :: S12_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S23_C(:,:,:)
#else
    real(RP) :: S23_C(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S12_Z(:,:,:)
#else
    real(RP) :: S12_Z(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S23_X(:,:,:)
#else
    real(RP) :: S23_X(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S31_Y(:,:,:)
#else
    real(RP) :: S31_Y(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: S2(:,:,:)
#else
    real(RP) :: S2(KA,IA,JA)
#endif

#ifdef _OPENACC
    real(RP), allocatable, save :: Kh(:,:,:)
#else
    real(RP) :: Kh(KA,IA,JA)
#endif
    real(RP) :: fm(KA)
    real(RP) :: fm_s, lr_s, C1_s, e_s   ! pointwise versions on the GPU
    real(RP) :: e(KA)
    real(RP) :: et
    real(RP) :: lambda_r(KA)
    real(RP) :: Rf
    real(RP) :: C1(KA)
    real(RP) :: C2
    real(RP) :: D2

    ! implicit scheme
#ifdef _OPENACC
    real(RP), allocatable, save :: TEND(:,:,:)
#else
    real(RP) :: TEND(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: a(:,:,:)
#else
    real(RP) :: a(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: b(:,:,:)
#else
    real(RP) :: b(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: c(:,:,:)
#else
    real(RP) :: c(KA,IA,JA)
#endif
    real(RP) :: d   (KA)
    real(RP) :: ap

    ! backscatter
#ifdef _OPENACC
    real(RP), allocatable, save :: random(:,:,:)
#else
    real(RP) :: random(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_mz(:,:,:)
#else
    real(RP) :: random_mz(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_mx(:,:,:)
#else
    real(RP) :: random_mx(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_my(:,:,:)
#else
    real(RP) :: random_my(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_qz(:,:,:)
#else
    real(RP) :: random_qz(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_qx(:,:,:)
#else
    real(RP) :: random_qx(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: random_qy(:,:,:)
#else
    real(RP) :: random_qy(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: dd(:,:,:)
#else
    real(RP) :: dd(KA,IA,JA)
#endif
    real(RP) :: leOvleo5
    real(RP) :: dz, dx, dy
    real(RP) :: fact
    real(RP) :: flxz(KA)

    integer :: IIS, IIE
    integer :: JJS, JJE
    integer :: KKS, KKE
    integer :: KE_OFF
    integer :: k, i, j, iq
    !---------------------------------------------------------------------------
#ifdef _OPENACC
#ifdef SCALE_CUDA
    if ( ATMOS_PHY_TB_SMG_use_cuda .and. .not. ATMOS_PHY_TB_SMG_check_cuda ) then
       if ( .not. allocated(TKE) ) then
          allocate( TKE(KA,IA,JA) )
          !$acc enter data create(TKE)
       endif
       call ATMOS_PHY_TB_smg_cuda( qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, & ! [OUT]
                                   qflx_sgs_rhot, qflx_sgs_rhoq,                & ! [OUT]
                                   MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t,      & ! [OUT]
                                   Nu, Ri, Pr, TKE,                             & ! [OUT]
                                   MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2       ) ! [IN]
       call FILE_HISTORY_in( TKE(:,:,:), 'TKE_SMG', 'turbulent kinetic energy (Smagorinsky)', 'm2/s2', fill_halo=.true. )
       return
    endif
#endif

! work arrays kept on the device between calls
if ( allocated(TKE) ) then
   if ( lbound(TKE,1) /= 1 .or. ubound(TKE,1) /= KA .or. lbound(TKE,2) /= 1 .or. ubound(TKE,2) /= IA .or. lbound(TKE,3) /= 1 .or. ubound(TKE,3) /= JA ) then
      !$acc exit data delete(TKE)
      deallocate( TKE )
   endif
endif
if ( .not. allocated(TKE) ) then
   allocate( TKE(KA,IA,JA) )
   !$acc enter data create(TKE)
endif
if ( allocated(S33_C) ) then
   if ( lbound(S33_C,1) /= 1 .or. ubound(S33_C,1) /= KA .or. lbound(S33_C,2) /= 1 .or. ubound(S33_C,2) /= IA .or. lbound(S33_C,3) /= 1 .or. ubound(S33_C,3) /= JA ) then
      !$acc exit data delete(S33_C)
      deallocate( S33_C )
   endif
endif
if ( .not. allocated(S33_C) ) then
   allocate( S33_C(KA,IA,JA) )
   !$acc enter data create(S33_C)
endif
if ( allocated(S11_C) ) then
   if ( lbound(S11_C,1) /= 1 .or. ubound(S11_C,1) /= KA .or. lbound(S11_C,2) /= 1 .or. ubound(S11_C,2) /= IA .or. lbound(S11_C,3) /= 1 .or. ubound(S11_C,3) /= JA ) then
      !$acc exit data delete(S11_C)
      deallocate( S11_C )
   endif
endif
if ( .not. allocated(S11_C) ) then
   allocate( S11_C(KA,IA,JA) )
   !$acc enter data create(S11_C)
endif
if ( allocated(S22_C) ) then
   if ( lbound(S22_C,1) /= 1 .or. ubound(S22_C,1) /= KA .or. lbound(S22_C,2) /= 1 .or. ubound(S22_C,2) /= IA .or. lbound(S22_C,3) /= 1 .or. ubound(S22_C,3) /= JA ) then
      !$acc exit data delete(S22_C)
      deallocate( S22_C )
   endif
endif
if ( .not. allocated(S22_C) ) then
   allocate( S22_C(KA,IA,JA) )
   !$acc enter data create(S22_C)
endif
if ( allocated(S31_C) ) then
   if ( lbound(S31_C,1) /= 1 .or. ubound(S31_C,1) /= KA .or. lbound(S31_C,2) /= 1 .or. ubound(S31_C,2) /= IA .or. lbound(S31_C,3) /= 1 .or. ubound(S31_C,3) /= JA ) then
      !$acc exit data delete(S31_C)
      deallocate( S31_C )
   endif
endif
if ( .not. allocated(S31_C) ) then
   allocate( S31_C(KA,IA,JA) )
   !$acc enter data create(S31_C)
endif
if ( allocated(S12_C) ) then
   if ( lbound(S12_C,1) /= 1 .or. ubound(S12_C,1) /= KA .or. lbound(S12_C,2) /= 1 .or. ubound(S12_C,2) /= IA .or. lbound(S12_C,3) /= 1 .or. ubound(S12_C,3) /= JA ) then
      !$acc exit data delete(S12_C)
      deallocate( S12_C )
   endif
endif
if ( .not. allocated(S12_C) ) then
   allocate( S12_C(KA,IA,JA) )
   !$acc enter data create(S12_C)
endif
if ( allocated(S23_C) ) then
   if ( lbound(S23_C,1) /= 1 .or. ubound(S23_C,1) /= KA .or. lbound(S23_C,2) /= 1 .or. ubound(S23_C,2) /= IA .or. lbound(S23_C,3) /= 1 .or. ubound(S23_C,3) /= JA ) then
      !$acc exit data delete(S23_C)
      deallocate( S23_C )
   endif
endif
if ( .not. allocated(S23_C) ) then
   allocate( S23_C(KA,IA,JA) )
   !$acc enter data create(S23_C)
endif
if ( allocated(S12_Z) ) then
   if ( lbound(S12_Z,1) /= 1 .or. ubound(S12_Z,1) /= KA .or. lbound(S12_Z,2) /= 1 .or. ubound(S12_Z,2) /= IA .or. lbound(S12_Z,3) /= 1 .or. ubound(S12_Z,3) /= JA ) then
      !$acc exit data delete(S12_Z)
      deallocate( S12_Z )
   endif
endif
if ( .not. allocated(S12_Z) ) then
   allocate( S12_Z(KA,IA,JA) )
   !$acc enter data create(S12_Z)
endif
if ( allocated(S23_X) ) then
   if ( lbound(S23_X,1) /= 1 .or. ubound(S23_X,1) /= KA .or. lbound(S23_X,2) /= 1 .or. ubound(S23_X,2) /= IA .or. lbound(S23_X,3) /= 1 .or. ubound(S23_X,3) /= JA ) then
      !$acc exit data delete(S23_X)
      deallocate( S23_X )
   endif
endif
if ( .not. allocated(S23_X) ) then
   allocate( S23_X(KA,IA,JA) )
   !$acc enter data create(S23_X)
endif
if ( allocated(S31_Y) ) then
   if ( lbound(S31_Y,1) /= 1 .or. ubound(S31_Y,1) /= KA .or. lbound(S31_Y,2) /= 1 .or. ubound(S31_Y,2) /= IA .or. lbound(S31_Y,3) /= 1 .or. ubound(S31_Y,3) /= JA ) then
      !$acc exit data delete(S31_Y)
      deallocate( S31_Y )
   endif
endif
if ( .not. allocated(S31_Y) ) then
   allocate( S31_Y(KA,IA,JA) )
   !$acc enter data create(S31_Y)
endif
if ( allocated(S2) ) then
   if ( lbound(S2,1) /= 1 .or. ubound(S2,1) /= KA .or. lbound(S2,2) /= 1 .or. ubound(S2,2) /= IA .or. lbound(S2,3) /= 1 .or. ubound(S2,3) /= JA ) then
      !$acc exit data delete(S2)
      deallocate( S2 )
   endif
endif
if ( .not. allocated(S2) ) then
   allocate( S2(KA,IA,JA) )
   !$acc enter data create(S2)
endif
if ( allocated(Kh) ) then
   if ( lbound(Kh,1) /= 1 .or. ubound(Kh,1) /= KA .or. lbound(Kh,2) /= 1 .or. ubound(Kh,2) /= IA .or. lbound(Kh,3) /= 1 .or. ubound(Kh,3) /= JA ) then
      !$acc exit data delete(Kh)
      deallocate( Kh )
   endif
endif
if ( .not. allocated(Kh) ) then
   allocate( Kh(KA,IA,JA) )
   !$acc enter data create(Kh)
endif
if ( allocated(TEND) ) then
   if ( lbound(TEND,1) /= 1 .or. ubound(TEND,1) /= KA .or. lbound(TEND,2) /= 1 .or. ubound(TEND,2) /= IA .or. lbound(TEND,3) /= 1 .or. ubound(TEND,3) /= JA ) then
      !$acc exit data delete(TEND)
      deallocate( TEND )
   endif
endif
if ( .not. allocated(TEND) ) then
   allocate( TEND(KA,IA,JA) )
   !$acc enter data create(TEND)
endif
if ( allocated(a) ) then
   if ( lbound(a,1) /= 1 .or. ubound(a,1) /= KA .or. lbound(a,2) /= 1 .or. ubound(a,2) /= IA .or. lbound(a,3) /= 1 .or. ubound(a,3) /= JA ) then
      !$acc exit data delete(a)
      deallocate( a )
   endif
endif
if ( .not. allocated(a) ) then
   allocate( a(KA,IA,JA) )
   !$acc enter data create(a)
endif
if ( allocated(b) ) then
   if ( lbound(b,1) /= 1 .or. ubound(b,1) /= KA .or. lbound(b,2) /= 1 .or. ubound(b,2) /= IA .or. lbound(b,3) /= 1 .or. ubound(b,3) /= JA ) then
      !$acc exit data delete(b)
      deallocate( b )
   endif
endif
if ( .not. allocated(b) ) then
   allocate( b(KA,IA,JA) )
   !$acc enter data create(b)
endif
if ( allocated(c) ) then
   if ( lbound(c,1) /= 1 .or. ubound(c,1) /= KA .or. lbound(c,2) /= 1 .or. ubound(c,2) /= IA .or. lbound(c,3) /= 1 .or. ubound(c,3) /= JA ) then
      !$acc exit data delete(c)
      deallocate( c )
   endif
endif
if ( .not. allocated(c) ) then
   allocate( c(KA,IA,JA) )
   !$acc enter data create(c)
endif
if ( allocated(random) ) then
   if ( lbound(random,1) /= 1 .or. ubound(random,1) /= KA .or. lbound(random,2) /= 1 .or. ubound(random,2) /= IA .or. lbound(random,3) /= 1 .or. ubound(random,3) /= JA ) then
      !$acc exit data delete(random)
      deallocate( random )
   endif
endif
if ( .not. allocated(random) ) then
   allocate( random(KA,IA,JA) )
   !$acc enter data create(random)
endif
if ( allocated(random_mz) ) then
   if ( lbound(random_mz,1) /= 1 .or. ubound(random_mz,1) /= KA .or. lbound(random_mz,2) /= 1 .or. ubound(random_mz,2) /= IA .or. lbound(random_mz,3) /= 1 .or. ubound(random_mz,3) /= JA ) then
      !$acc exit data delete(random_mz)
      deallocate( random_mz )
   endif
endif
if ( .not. allocated(random_mz) ) then
   allocate( random_mz(KA,IA,JA) )
   !$acc enter data create(random_mz)
endif
if ( allocated(random_mx) ) then
   if ( lbound(random_mx,1) /= 1 .or. ubound(random_mx,1) /= KA .or. lbound(random_mx,2) /= 1 .or. ubound(random_mx,2) /= IA .or. lbound(random_mx,3) /= 1 .or. ubound(random_mx,3) /= JA ) then
      !$acc exit data delete(random_mx)
      deallocate( random_mx )
   endif
endif
if ( .not. allocated(random_mx) ) then
   allocate( random_mx(KA,IA,JA) )
   !$acc enter data create(random_mx)
endif
if ( allocated(random_my) ) then
   if ( lbound(random_my,1) /= 1 .or. ubound(random_my,1) /= KA .or. lbound(random_my,2) /= 1 .or. ubound(random_my,2) /= IA .or. lbound(random_my,3) /= 1 .or. ubound(random_my,3) /= JA ) then
      !$acc exit data delete(random_my)
      deallocate( random_my )
   endif
endif
if ( .not. allocated(random_my) ) then
   allocate( random_my(KA,IA,JA) )
   !$acc enter data create(random_my)
endif
if ( allocated(random_qz) ) then
   if ( lbound(random_qz,1) /= 1 .or. ubound(random_qz,1) /= KA .or. lbound(random_qz,2) /= 1 .or. ubound(random_qz,2) /= IA .or. lbound(random_qz,3) /= 1 .or. ubound(random_qz,3) /= JA ) then
      !$acc exit data delete(random_qz)
      deallocate( random_qz )
   endif
endif
if ( .not. allocated(random_qz) ) then
   allocate( random_qz(KA,IA,JA) )
   !$acc enter data create(random_qz)
endif
if ( allocated(random_qx) ) then
   if ( lbound(random_qx,1) /= 1 .or. ubound(random_qx,1) /= KA .or. lbound(random_qx,2) /= 1 .or. ubound(random_qx,2) /= IA .or. lbound(random_qx,3) /= 1 .or. ubound(random_qx,3) /= JA ) then
      !$acc exit data delete(random_qx)
      deallocate( random_qx )
   endif
endif
if ( .not. allocated(random_qx) ) then
   allocate( random_qx(KA,IA,JA) )
   !$acc enter data create(random_qx)
endif
if ( allocated(random_qy) ) then
   if ( lbound(random_qy,1) /= 1 .or. ubound(random_qy,1) /= KA .or. lbound(random_qy,2) /= 1 .or. ubound(random_qy,2) /= IA .or. lbound(random_qy,3) /= 1 .or. ubound(random_qy,3) /= JA ) then
      !$acc exit data delete(random_qy)
      deallocate( random_qy )
   endif
endif
if ( .not. allocated(random_qy) ) then
   allocate( random_qy(KA,IA,JA) )
   !$acc enter data create(random_qy)
endif
if ( allocated(dd) ) then
   if ( lbound(dd,1) /= 1 .or. ubound(dd,1) /= KA .or. lbound(dd,2) /= 1 .or. ubound(dd,2) /= IA .or. lbound(dd,3) /= 1 .or. ubound(dd,3) /= JA ) then
      !$acc exit data delete(dd)
      deallocate( dd )
   endif
endif
if ( .not. allocated(dd) ) then
   allocate( dd(KA,IA,JA) )
   !$acc enter data create(dd)
endif
#endif
!$acc data copy(qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, qflx_sgs_rhot, qflx_sgs_rhoq, MOMZ_t, MOMX_t, &
    !$acc     MOMY_t, RHOT_t, RHOQ_t, nu, Ri, Pr) copyin(MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2, FZ, FDZ, &
    !$acc     RCDZ, RFDZ, CDX, FDX, CDY, FDY, GSQRT, J13G, J23G, MAPF) &
    !$acc     create(TKE, S33_C, S11_C, S22_C, S31_C, S12_C, S23_C, S12_Z, S23_X, S31_Y, S2, Kh, &
    !$acc     TEND, a, b, c, random, random_mz, random_mx, random_my, random_qz, random_qx, &
    !$acc     random_qy, dd)

    LOG_PROGRESS(*) 'atmosphere / physics / turbulence / Smagorinsky'

    call undef_momz_faces( qflx_sgs_momz )

#ifdef DEBUG
    qflx_sgs_momz(:,:,:,:)   = UNDEF
    qflx_sgs_momx(:,:,:,:)   = UNDEF
    qflx_sgs_momy(:,:,:,:)   = UNDEF
    qflx_sgs_rhot(:,:,:,:)   = UNDEF
    qflx_sgs_rhoq(:,:,:,:,:) = UNDEF

    nu           (:,:,:)     = UNDEF
    tke          (:,:,:)     = UNDEF
    Pr           (:,:,:)     = UNDEF
    Ri           (:,:,:)     = UNDEF
    Kh           (:,:,:)     = UNDEF
#endif

#ifdef QUICKDEBUG
    qflx_sgs_momz(KS:KE,   1:IS-1,    :    ,:) = UNDEF
    qflx_sgs_momz(KS:KE,IE+1:IA  ,    :    ,:) = UNDEF
    qflx_sgs_momz(KS:KE,    :    ,   1:JS-1,:) = UNDEF
    qflx_sgs_momz(KS:KE,    :    ,JE+1:JA  ,:) = UNDEF
    qflx_sgs_momx(KS:KE,   1:IS-1,    :    ,:) = UNDEF
    qflx_sgs_momx(KS:KE,IE+1:IA  ,    :    ,:) = UNDEF
    qflx_sgs_momx(KS:KE,    :    ,   1:JS-1,:) = UNDEF
    qflx_sgs_momx(KS:KE,    :    ,JE+1:JA  ,:) = UNDEF
    qflx_sgs_momy(KS:KE,   1:IS-1,    :    ,:) = UNDEF
    qflx_sgs_momy(KS:KE,IE+1:IA  ,    :    ,:) = UNDEF
    qflx_sgs_momy(KS:KE,    :    ,   1:JS-1,:) = UNDEF
    qflx_sgs_momy(KS:KE,    :    ,JE+1:JA  ,:) = UNDEF
#endif

    KE_OFF = 0
    if( BND_U ) KE_OFF = 1

    KKS = KS
    KKE = KE
    if( BND_U ) KKE = KE-1

    !##### Start Upadate #####

    call calc_strain_tensor( &
         S33_C, S11_C, S22_C,           & ! (out)
         S31_C, S12_C, S23_C,           & ! (out)
         S12_Z, S23_X, S31_Y,           & ! (out)
         S2                 ,           & ! (out)
         DENS, MOMZ, MOMX, MOMY,        & ! (in)
         GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
         BND_D, BND_U                   ) ! (in)

    if ( ATMOS_PHY_TB_SMG_backscatter ) then

       KKS = KS-1
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_mz(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_mz(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_mz(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_mx(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_mx(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_mx(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_my(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_my(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_my(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_qz(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_qz(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_qz(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_qx(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_qx(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_qx(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do

       call RANDOM_normal( random(:,:,:) )
       !$acc update device(random)
       ! 1:2:1 filter
       !$omp parallel do collapse(2)
       !$acc parallel loop async collapse(2) default(present)
       do j = JS-1, JE+1
       do i = IS-1, IE+1
          do k = KKS, KKE
             random_qy(k,i,j) = ( random(k,i,j) * 2.0_RP &
                                + random(k+1,i,j) + random(k-1,i,j) &
                                + random(k,i+1,j) + random(k,i-1,j) &
                                + random(k,i,j+1) + random(k,i,j-1) ) / 8.0_RP
          end do
          if( BND_D ) then
          random_qy(KS,i,j) = ( random(KS,i,j) * 2.0_RP &
                              + random(KS+1,i,j) &
                              + random(KS,i+1,j) + random(KS,i-1,j) &
                              + random(KS,i,j+1) + random(KS,i,j-1) ) / 7.0_RP
          endif
          if( BND_U ) then
          random_qy(KE,i,j) = ( random(KE,i,j) * 2.0_RP &
                              + random(KE-1,i,j) &
                              + random(KE,i+1,j) + random(KE,i-1,j) &
                              + random(KE,i,j+1) + random(KE,i,j-1) ) / 7.0_RP
          endif
       end do
       end do


    end if

    KKS = KS-1
    if( BND_D ) KKS = KS
    KKE = KE+1
    if( BND_U ) KKE = KE

#ifdef _OPENACC
    ! pointwise on the GPU (the per-column work arrays fm, lambda_r, C1 and e would be private arrays,
    ! allocated at every launch); the same formulas as below
    !$acc parallel loop async collapse(3) default(present) &
    !$acc private(fm_s,Rf,lr_s,leOvleo5,C1_s,C2,D2,e_s,et,fact,dz,dx,dy)
    do j = JS-1, JE+1
    do i = IS-1, IE+1
    do k = KKS, KKE
       Ri(k,i,j) = N2(k,i,j) / max(S2(k,i,j), EPS)
       if ( Ri(k,i,j) < 0.0_RP ) then ! stable
          fm_s = sqrt( 1.0_RP - FmC * Ri(k,i,j) )
          nu(k,i,j) = lambda(k,i,j)**2 * sqrt( S2(k,i,j) ) * fm_s
          Pr(k,i,j) = fm_s / sqrt( 1.0_RP - FhB*Ri(k,i,j) ) * PrN
       else if ( Ri(k,i,j) < RiC ) then ! weakly stable
          fm_s = ( 1.0_RP - Ri(k,i,j)*RRiC )**4
          nu(k,i,j) = lambda(k,i,j)**2 * sqrt( S2(k,i,j) ) * fm_s
          Pr(k,i,j) = PrN / ( 1.0_RP - PrNovRiC * Ri(k,i,j) )
       else ! strongly stable
          fm_s = 0.0_RP
          nu(k,i,j) = 0.0_RP
          Kh(k,i,j) = 0.0_RP
          Pr(k,i,j) = 1.0_RP
       endif
       if ( Ri(k,i,j) < RiC ) then
          Kh(k,i,j) = max( min( nu(k,i,j) / Pr(k,i,j), ATMOS_PHY_TB_SMG_NU_MAX ), EPS )
          nu(k,i,j) = max( min( nu(k,i,j), ATMOS_PHY_TB_SMG_NU_MAX ), EPS )
          Pr(k,i,j) = nu(k,i,j) / Kh(k,i,j)
          Rf = Ri(k,i,j) / Pr(k,i,j)
          lr_s = lambda(k,i,j) * sqrt( fm_s / sqrt( 1.0_RP - Rf ) )
       else
          lr_s = 0.0_RP
       end if
       if ( ATMOS_PHY_TB_SMG_backscatter ) then
          lr_s = min( 1.8_RP * lambda0(k,i,j), lr_s )
          leOvleo5 = ( lr_s / lambda0(k,i,j) )**5
          C2 = CB  * leOvleo5 / ( 1.0_RP + CB * leOvleo5 )
          D2 = CBt  * leOvleo5 / ( 1.0_RP + CBt * leOvleo5 )
          C1_s = C1o / sqrt( 1.0_RP - C2 )
          e_s = nu(k,i,j)**3 * ( 1.0_RP - C2 ) / ( lr_s**4 + EPS )
          et = Kh(k,i,j) * ( 1.0_RP - D2 ) ! epsilon_t / D^2
          dz = FZ(k,i,j) - FZ(k-1,i,j)
          dx = CDX(i)
          dy = CDY(j)
          fact = sqrt( CB * leovleo5 * e_s / ( 3.0_RP * dt ) ) * DENS(k,i,j)
          random_mz(k,i,j) = random_mz(k,i,j) * fact * dx * dy / sqrt( dx**2 + dy**2 )
          random_mx(k,i,j) = random_mx(k,i,j) * fact * dy * dz / sqrt( dy**2 + dz**2 )
          random_my(k,i,j) = random_my(k,i,j) * fact * dz * dx / sqrt( dz**2 + dx**2 )
          fact = sqrt( CBt * leovleo5 * et / ( 3.0_RP * dt ) ) * DENS(k,i,j)
          random_qz(k,i,j) = random_qz(k,i,j) * fact * dz
          random_qx(k,i,j) = random_qx(k,i,j) * fact * dx
          random_qy(k,i,j) = random_qy(k,i,j) * fact * dy
       else
          e_s = nu(k,i,j)**3 / ( lr_s**4 + EPS )
          C1_s = C1o
       end if
       TKE(k,i,j) = ( e_s * lr_s / C1_s )**TwoOverThree
    enddo
    enddo
    enddo
#else
    !$omp parallel do collapse(2) &
    !$omp private(fm,Rf,lambda_r,leOvleo5,C1,C2,D2,e,et,fact,dz,dx,dy)
    do j = JS-1, JE+1
    do i = IS-1, IE+1

       ! Ri = N^2 / |S|^2, N^2 = g / theta * dtheta/dz
       do k = KKS, KKE
          Ri(k,i,j) = N2(k,i,j) / max(S2(k,i,j), EPS)
       enddo

       ! Nu
       ! Pr = Nu / Kh = fm / fh
       do k = KKS, KKE
          if ( Ri(k,i,j) < 0.0_RP ) then ! stable
             fm(k) = sqrt( 1.0_RP - FmC * Ri(k,i,j) )
             nu(k,i,j) = lambda(k,i,j)**2 * sqrt( S2(k,i,j) ) * fm(k)
             Pr(k,i,j) = fm(k) / sqrt( 1.0_RP - FhB*Ri(k,i,j) ) * PrN
          else if ( Ri(k,i,j) < RiC ) then ! weakly stable
             fm(k) = ( 1.0_RP - Ri(k,i,j)*RRiC )**4
             nu(k,i,j) = lambda(k,i,j)**2 * sqrt( S2(k,i,j) ) * fm(k)
             Pr(k,i,j) = PrN / ( 1.0_RP - PrNovRiC * Ri(k,i,j) )
          else ! strongly stable
             fm(k) = 0.0_RP
             nu(k,i,j) = 0.0_RP
             Kh(k,i,j) = 0.0_RP
             Pr(k,i,j) = 1.0_RP
          endif

          if ( Ri(k,i,j) < RiC ) then
             Kh(k,i,j) = max( min( nu(k,i,j) / Pr(k,i,j), ATMOS_PHY_TB_SMG_NU_MAX ), EPS )
             nu(k,i,j) = max( min( nu(k,i,j), ATMOS_PHY_TB_SMG_NU_MAX ), EPS )
             Pr(k,i,j) = nu(k,i,j) / Kh(k,i,j)
             Rf = Ri(k,i,j) / Pr(k,i,j)
             lambda_r(k) = lambda(k,i,j) * sqrt( fm(k) / sqrt( 1.0_RP - Rf ) )
          else
             lambda_r(k) = 0.0_RP
          end if

       enddo

       if ( ATMOS_PHY_TB_SMG_backscatter ) then

          do k = KKS, KKE
             lambda_r(k) = min( 1.8_RP * lambda0(k,i,j), lambda_r(k) )
             leOvleo5 = ( lambda_r(k) / lambda0(k,i,j) )**5
             C2 = CB  * leOvleo5 / ( 1.0_RP + CB * leOvleo5 )
             D2 = CBt  * leOvleo5 / ( 1.0_RP + CBt * leOvleo5 )
             C1(k) = C1o / sqrt( 1.0_RP - C2 )
             ! D1 = D1o / sqrt( 1.0_RP - C2 )
             e(k) = nu(k,i,j)**3 * ( 1.0_RP - C2 ) / ( lambda_r(k)**4 + EPS )
             et = Kh(k,i,j) * ( 1.0_RP - D2 ) ! epsilon_t / D^2

             dz = FZ(k,i,j) - FZ(k-1,i,j)
             dx = CDX(i)
             dy = CDY(j)

             fact = sqrt( CB * leovleo5 * e(k) / ( 3.0_RP * dt ) ) * DENS(k,i,j)
             random_mz(k,i,j) = random_mz(k,i,j) * fact * dx * dy / sqrt( dx**2 + dy**2 )
             random_mx(k,i,j) = random_mx(k,i,j) * fact * dy * dz / sqrt( dy**2 + dz**2 )
             random_my(k,i,j) = random_my(k,i,j) * fact * dz * dx / sqrt( dz**2 + dx**2 )

             fact = sqrt( CBt * leovleo5 * et / ( 3.0_RP * dt ) ) * DENS(k,i,j)
             random_qz(k,i,j) = random_qz(k,i,j) * fact * dz
             random_qx(k,i,j) = random_qx(k,i,j) * fact * dx
             random_qy(k,i,j) = random_qy(k,i,j) * fact * dy
          end do

       else

          do k = KKS, KKE
             e(k) = nu(k,i,j)**3 / ( lambda_r(k)**4 + EPS )
             C1(k) = C1o
          end do

       end if

       ! TKE
       do k = KKS, KKE
          TKE(k,i,j) = ( e(k) * lambda_r(k) / C1(k) )**TwoOverThree
       enddo

    enddo
    enddo
#endif
#ifdef DEBUG
    i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

    do JJS = JS, JE, JBLOCK
    JJE = JJS+JBLOCK-1
    do IIS = IS, IE, IBLOCK
    IIE = IIS+IBLOCK-1

       !##### momentum equation (z) #####

       !$omp parallel private(i,j,k,KKS,KKE)

       KKS = KS
       if( BND_D ) KKS = KS+1
       KKE = KE+1
       if( BND_U ) KKE = KE-1

       ! (cell center)
       if ( ATMOS_PHY_TB_SMG_horizontal ) then
          !$omp workshare
          qflx_sgs_momz(:,:,:,ZDIR) = 0.0_RP
          !$omp end workshare nowait
       else
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present) private(KKS,KKE)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, DENS(k,i,j) )
             call CHECK( __LINE__, nu(k,i,j) )
             call CHECK( __LINE__, S33_C(k,i,j) )
             call CHECK( __LINE__, S11_C(k,i,j) )
             call CHECK( __LINE__, S22_C(k,i,j) )
             call CHECK( __LINE__, tke(k,i,j) )
#endif
             qflx_sgs_momz(k,i,j,ZDIR) = DENS(k,i,j) * ( &
                  - 2.0_RP * nu(k,i,j) &
                  * ( S33_C(k,i,j) - ( S11_C(k,i,j) + S22_C(k,i,j) + S33_C(k,i,j) ) * OneOverThree ) &
                  + twoOverThree * tke(k,i,j) * tke_fact )
          enddo
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
          !$omp do
          !$acc parallel loop async collapse(2) default(present) private(k,KKS,KKE)
          do j = JJS, JJE
          do i = IIS, IIE
             ! momentum will not be conserved
             if( BND_D ) then
                qflx_sgs_momz(KS,i,j,ZDIR) = DENS(KS,i,j) * twoOverThree * tke(KS,i,j) * tke_fact
             endif
             if( BND_U ) then
                qflx_sgs_momz(KE,i,j,ZDIR) = DENS(KE,i,j) * twoOverThree * tke(KE,i,j) * tke_fact
             endif
             ! anti-isotropic stress is calculated by the surface scheme
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       end if

       KKS = KS
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       ! (y edge)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present) private(KKS,KKE)
       do j = JJS,   JJE
       do i = IIS-1, IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i+1,j) )
       call CHECK( __LINE__, DENS(k+1,i,j) )
       call CHECK( __LINE__, DENS(k+1,i+1,j) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, nu(k,i+1,j) )
       call CHECK( __LINE__, nu(k+1,i,j) )
       call CHECK( __LINE__, nu(k+1,i+1,j) )
       call CHECK( __LINE__, S31_Y(k,i,j) )
#endif
          qflx_sgs_momz(k,i,j,XDIR) = - 0.125_RP & ! 2.0 / 4 / 4
               * ( DENS(k,i,j)+DENS(k+1,i,j)+DENS(k,i+1,j)+DENS(k+1,i+1,j) ) &
               * ( nu  (k,i,j)+nu  (k+1,i,j)+nu  (k,i+1,j)+nu  (k+1,i+1,j)) &
               * S31_Y(k,i,j)
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       ! (x edge)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present) private(KKS,KKE)
       do j = JJS-1, JJE
       do i = IIS,   IIE
       do k = KKS, KKE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i,j+1) )
       call CHECK( __LINE__, DENS(k+1,i,j) )
       call CHECK( __LINE__, DENS(k+1,i,j+1) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, nu(k,i,j+1) )
       call CHECK( __LINE__, nu(k+1,i,j) )
       call CHECK( __LINE__, nu(k+1,i,j+1) )
       call CHECK( __LINE__, S23_X(k,i,j) )
#endif
          qflx_sgs_momz(k,i,j,YDIR) = - 0.125_RP & ! 2/4/4
               * ( DENS(k,i,j)+DENS(k+1,i,j)+DENS(k,i,j+1)+DENS(k+1,i,j+1) ) &
               * ( nu  (k,i,j)+nu  (k+1,i,j)+nu  (k,i,j+1)+nu  (k+1,i,j+1) ) &
               * S23_X(k,i,j)
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       !$omp end parallel

       if ( ATMOS_PHY_TB_SMG_implicit ) then

          call calc_tend_MOMZ( TEND, & ! (out)
                               qflx_sgs_momz, & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)

          !$omp parallel do collapse(2) &
          !$omp private (ap,d)
          !$acc parallel loop async collapse(2) default(present) private(ap,d)
          do j = JJS, JJE
          do i = IIS, IIE

             ap = - FourOverThree * dt &
                  * DENS(KS+1,i,j)*Nu(KS+1,i,j) &
                  * RCDZ(KS+1)
             a(KS,i,j) = ap * RFDZ(KS)
             c(KS,i,j) = 0.0_RP
             b(KS,i,j) = - a(KS,i,j) + 0.5_RP * ( DENS(KS,i,j)+DENS(KS+1,i,j) )
             do k = KS+1, KE-2
                c(k,i,j) = ap * RFDZ(k+1)
                ap = - FourOverThree * dt &
                     * DENS(k+1,i,j)*Nu(k+1,i,j) &
                     * RCDZ(k+1)
                a(k,i,j) = ap * RFDZ(k)
                b(k,i,j) = - a(k,i,j) - c(k,i,j) + 0.5_RP * ( DENS(k,i,j)+DENS(k+1,i,j) )
             end do
             a(KE-1,i,j) = 0.0_RP
             c(KE-1,i,j) = ap * RFDZ(KE)
             b(KE-1,i,j) = - c(KE-1,i,j) + 0.5_RP * ( DENS(KE-1,i,j)+DENS(KE,i,j) )

             do k = KS, KE-1
                d(k) = TEND(k,i,j)
             end do

             call diffusion_solver( &
                  TEND(:,i,j),                     & ! (out)
                  a(:,i,j), b(:,i,j), c(:,i,j), d, & ! (in)
                  KE-1                             ) ! (in)

             do k = KS+1, KE-1
                qflx_sgs_momz(k,i,j,ZDIR) = qflx_sgs_momz(k,i,j,ZDIR) &
                     - FourOverThree * DENS(k,i,j) * Nu(k,i,j) * dt &
                     * ( TEND(k,i,j) - TEND(k-1,i,j) ) * RCDZ(k)
             end do

          end do
          end do

       end if

       !##### momentum equation (x) #####

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       !$omp parallel private(i,j,k)

       ! (y edge)
       if ( ATMOS_PHY_TB_SMG_horizontal ) then
          !$omp workshare
          qflx_sgs_momx(:,:,:,ZDIR) = 0.0_RP
          !$omp end workshare nowait
       else
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, DENS(k,i,j) )
             call CHECK( __LINE__, DENS(k,i+1,j) )
             call CHECK( __LINE__, DENS(k+1,i,j) )
             call CHECK( __LINE__, DENS(k+1,i+1,j) )
             call CHECK( __LINE__, nu(k,i,j) )
             call CHECK( __LINE__, nu(k,i+1,j) )
             call CHECK( __LINE__, nu(k+1,i,j) )
             call CHECK( __LINE__, nu(k+1,i+1,j) )
             call CHECK( __LINE__, S31_Y(k,i,j) )
#endif
             qflx_sgs_momx(k,i,j,ZDIR) = - 0.125_RP & ! 2/4/4
                  * ( DENS(k,i,j)+DENS(k+1,i,j)+DENS(k,i+1,j)+DENS(k+1,i+1,j) ) &
                  * ( nu  (k,i,j)+nu  (k+1,i,j)+nu  (k,i+1,j)+nu  (k+1,i+1,j) ) &
                  * S31_Y(k,i,j)
          enddo
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
          !$omp do
          !$acc parallel loop async collapse(2) default(present) private(k)
          do j = JJS, JJE
          do i = IIS, IIE
             if( BND_D ) then
                qflx_sgs_momx(KS-1,i,j,ZDIR) = 0.0_RP ! bottom boundary
             endif
             if( BND_U ) then
                qflx_sgs_momx(KE  ,i,j,ZDIR) = 0.0_RP ! top boundary
             endif
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       end if

       ! (cell center)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JJS, JJE
       do i = IIS, IIE+1
       do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, S11_C(k,i,j) )
       call CHECK( __LINE__, S22_C(k,i,j) )
       call CHECK( __LINE__, S33_C(k,i,j) )
       call CHECK( __LINE__, TKE(k,i,j) )
#endif
          qflx_sgs_momx(k,i,j,XDIR) = DENS(k,i,j) * ( &
               - 2.0_RP * nu(k,i,j) &
               * ( S11_C(k,i,j) - ( S11_C(k,i,j) + S22_C(k,i,j) + S33_C(k,i,j) ) * OneOverThree ) &
             + twoOverThree * TKE(k,i,j) * tke_fact )
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       ! (z edge)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JJS-1, JJE
       do i = IIS,   IIE
       do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i+1,j) )
       call CHECK( __LINE__, DENS(k,i,j+1) )
       call CHECK( __LINE__, DENS(k,i+1,j+1) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, nu(k,i+1,j) )
       call CHECK( __LINE__, nu(k,i,j+1) )
       call CHECK( __LINE__, nu(k,i+1,j+1) )
       call CHECK( __LINE__, S12_Z(k,i,j) )
#endif
          qflx_sgs_momx(k,i,j,YDIR) = - 0.125_RP & ! 2/4/4
               * ( DENS(k,i,j)+DENS(k,i+1,j)+DENS(k,i,j+1)+DENS(k,i+1,j+1) ) &
               * ( nu  (k,i,j)+nu  (k,i+1,j)+nu  (k,i,j+1)+nu  (k,i+1,j+1) ) &
               * S12_Z(k,i,j)
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       !$omp end parallel

       if ( ATMOS_PHY_TB_SMG_implicit ) then
          call calc_tend_MOMX( TEND, & ! (out)
                               qflx_sgs_momx, & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)

          !$omp parallel do collapse(2) &
          !$omp private(ap,d)
          !$acc parallel loop async collapse(2) default(present) private(ap,d)
          do j = JJS, JJE
          do i = IIS, IIE

             ap = - dt * 0.25_RP * ( DENS(KS  ,i  ,j)*Nu(KS  ,i  ,j) &
                                   + DENS(KS+1,i  ,j)*Nu(KS+1,i  ,j) &
                                   + DENS(KS  ,i+1,j)*Nu(KS  ,i+1,j) &
                                   + DENS(KS+1,i+1,j)*Nu(KS+1,i+1,j) ) &
                                 * RFDZ(KS)
             a(KS,i,j) = ap * RCDZ(KS)
             c(KS,i,j) = 0.0_RP
             b(KS,i,j) = - a(KS,i,j) + 0.5_RP * ( DENS(KS,i,j)+DENS(KS,i+1,j) )
             do k = KS+1, KE-1
                c(k,i,j) = ap * RCDZ(k)
                ap = - dt * 0.25_RP * ( DENS(k  ,i  ,j)*Nu(k  ,i  ,j) &
                                      + DENS(k+1,i  ,j)*Nu(k+1,i  ,j) &
                                      + DENS(k  ,i+1,j)*Nu(k  ,i+1,j) &
                                      + DENS(k+1,i+1,j)*Nu(k+1,i+1,j) ) &
                                    * RFDZ(k)
                a(k,i,j) = ap * RCDZ(k)
                b(k,i,j) = - a(k,i,j) - c(k,i,j) + 0.5_RP * ( DENS(k,i,j)+DENS(k,i+1,j) )
             end do
             a(KE,i,j) = 0.0_RP
             c(KE,i,j) = ap * RCDZ(KE)
             b(KE,i,j) = - c(KE,i,j) + 0.5_RP * ( DENS(KE,i,j)+DENS(KE,i+1,j) )

             do k = KS, KE
                d(k) = TEND(k,i,j)
             end do

             call diffusion_solver( &
                  TEND(:,i,j),                     & ! (out)
                  a(:,i,j), b(:,i,j), c(:,i,j), d, & ! (in)
                  KE                               ) ! (in)

             do k = KS, KE-1
                qflx_sgs_momx(k,i,j,ZDIR) = qflx_sgs_momx(k,i,j,ZDIR) &
                     - 0.25_RP * ( DENS(k  ,i  ,j)*Nu(k  ,i  ,j) &
                                 + DENS(k+1,i  ,j)*Nu(k+1,i  ,j) &
                                 + DENS(k  ,i+1,j)*Nu(k  ,i+1,j) &
                                 + DENS(k+1,i+1,j)*Nu(k+1,i+1,j) ) &
                     * dt * ( TEND(k+1,i,j) - TEND(k,i,j) ) * RFDZ(k)
             end do

          end do
          end do

       end if

       !##### momentum equation (y) #####
       ! (x edge)

       KKS = KS-1
       if( BND_D ) KKS = KS
       KKE = KE
       if( BND_U ) KKE = KE-1

       !$omp parallel private(i,j,k)

       if ( ATMOS_PHY_TB_SMG_horizontal ) then
          !$omp workshare
          qflx_sgs_momy(:,:,:,ZDIR) = 0.0_RP
          !$omp end workshare nowait
       else
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KKS, KKE
#ifdef DEBUG
             call CHECK( __LINE__, DENS(k,i,j) )
             call CHECK( __LINE__, DENS(k,i,j+1) )
             call CHECK( __LINE__, DENS(k+1,i,j) )
             call CHECK( __LINE__, DENS(k+1,i,j+1) )
             call CHECK( __LINE__, nu(k,i,j) )
             call CHECK( __LINE__, nu(k,i,j+1) )
             call CHECK( __LINE__, nu(k+1,i,j) )
             call CHECK( __LINE__, nu(k+1,i,j+1) )
             call CHECK( __LINE__, S23_X(k,i,j) )
#endif
             qflx_sgs_momy(k,i,j,ZDIR) = - 0.125_RP & ! 2/4/4
                  * ( DENS(k,i,j)+DENS(k+1,i,j)+DENS(k,i,j+1)+DENS(k+1,i,j+1) ) &
                  * ( nu  (k,i,j)+nu  (k+1,i,j)+nu  (k,i,j+1)+nu  (k+1,i,j+1) ) &
                  * S23_X(k,i,j)
          enddo
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
          !$omp do
          !$acc parallel loop async collapse(2) default(present) private(k)
          do j = JJS, JJE
          do i = IIS, IIE
             if( BND_D ) then
                qflx_sgs_momy(KS-1,i,j,ZDIR) = 0.0_RP ! bottom boundary
             endif
             if( BND_U ) then
                qflx_sgs_momy(KE  ,i,j,ZDIR) = 0.0_RP ! top boundary
             endif
          enddo
          enddo
          !$omp end do nowait
#ifdef DEBUG
          i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif
       end if

       ! (z edge)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JJS,   JJE
       do i = IIS-1, IIE
       do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, DENS(k,i+1,j) )
       call CHECK( __LINE__, DENS(k,i,j+1) )
       call CHECK( __LINE__, DENS(k,i+1,j+1) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, nu(k,i+1,j) )
       call CHECK( __LINE__, nu(k,i,j+1) )
       call CHECK( __LINE__, nu(k,i+1,j+1) )
       call CHECK( __LINE__, S12_Z(k,i,j) )
#endif
          qflx_sgs_momy(k,i,j,XDIR) = - 0.125_RP & !
               * ( DENS(k,i,j)+DENS(k,i+1,j)+DENS(k,i,j+1)+DENS(k,i+1,j+1) ) &
               * ( nu  (k,i,j)+nu  (k,i+1,j)+nu  (k,i,j+1)+nu  (k,i+1,j+1) ) &
               * S12_Z(k,i,j)
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       ! (z-x plane)
       !$omp do collapse(2)
       !$acc parallel loop async collapse(3) default(present)
       do j = JJS, JJE+1
       do i = IIS, IIE
       do k = KS, KE
#ifdef DEBUG
       call CHECK( __LINE__, DENS(k,i,j) )
       call CHECK( __LINE__, nu(k,i,j) )
       call CHECK( __LINE__, S11_C(k,i,j) )
       call CHECK( __LINE__, S22_C(k,i,j) )
       call CHECK( __LINE__, S33_C(k,i,j) )
       call CHECK( __LINE__, TKE(k,i,j) )
#endif
          qflx_sgs_momy(k,i,j,YDIR) = DENS(k,i,j) * ( &
               - 2.0_RP * nu(k,i,j) &
               * ( S22_C(k,i,j) - ( S11_C(k,i,j) + S22_C(k,i,j) + S33_C(k,i,j) ) * OneOverThree ) &
             + twoOverThree * TKE(k,i,j) * tke_fact)
       enddo
       enddo
       enddo
       !$omp end do nowait
#ifdef DEBUG
       i = IUNDEF; j = IUNDEF; k = IUNDEF
#endif

       !$omp end parallel

       if ( ATMOS_PHY_TB_SMG_implicit ) then
          call calc_tend_MOMY( TEND, & ! (out)
                               qflx_sgs_momy, & ! (in)
                               GSQRT, J13G, J23G, J33G, MAPF, & ! (in)
                               IIS, IIE, JJS, JJE, & ! (in)
                               BND_D, BND_U ) ! (in)

          !$omp parallel do collapse(2) &
          !$omp private(ap,d)
          !$acc parallel loop async collapse(2) default(present) private(ap,d)
          do j = JJS, JJE
          do i = IIS, IIE

             ap = - dt * 0.25_RP * ( DENS(KS  ,i,j  )*Nu(KS  ,i,j  ) &
                                   + DENS(KS+1,i,j  )*Nu(KS+1,i,j  ) &
                                   + DENS(KS  ,i,j+1)*Nu(KS  ,i,j+1) &
                                   + DENS(KS+1,i,j+1)*Nu(KS+1,i,j+1) ) &
                                 * RFDZ(KS)
             a(KS,i,j) = ap * RCDZ(KS)
             c(KS,i,j) = 0.0_RP
             b(KS,i,j) = - a(KS,i,j) + 0.5_RP * ( DENS(KS,i,j)+DENS(KS,i,j+1) )
             do k = KS+1, KE-1
                c(k,i,j) = ap * RCDZ(k)
                ap = - dt * 0.25_RP * ( DENS(k  ,i,j  )*Nu(k  ,i,j  ) &
                                      + DENS(k+1,i,j  )*Nu(k+1,i,j  ) &
                                      + DENS(k  ,i,j+1)*Nu(k  ,i,j+1) &
                                      + DENS(k+1,i,j+1)*Nu(k+1,i,j+1) ) &
                                    * RFDZ(k)
                a(k,i,j) = ap * RCDZ(k)
                b(k,i,j) = - a(k,i,j) - c(k,i,j) + 0.5_RP * ( DENS(k,i,j)+DENS(k,i,j+1) )
             end do
             a(KE,i,j) = 0.0_RP
             c(KE,i,j) = ap * RCDZ(KE)
             b(KE,i,j) = - c(KE,i,j) + 0.5_RP * ( DENS(KE,i,j)+DENS(KE,i,j+1) )

             do k = KS, KE
                d(k) = TEND(k,i,j)
             end do

             call diffusion_solver( &
                  TEND(:,i,j),                     & ! (out)
                  a(:,i,j), b(:,i,j), c(:,i,j), d, & ! (in)
                  KE                               ) ! (in)

             do k = KS, KE-1
                qflx_sgs_momy(k,i,j,ZDIR) = qflx_sgs_momy(k,i,j,ZDIR) &
                     - 0.25_RP * ( DENS(k  ,i,j  )*Nu(k  ,i,j  ) &
                                 + DENS(k+1,i,j  )*Nu(k+1,i,j  ) &
                                 + DENS(k  ,i,j+1)*Nu(k  ,i,j+1) &
                                 + DENS(k+1,i,j+1)*Nu(k+1,i,j+1) ) &
                     * dt * ( TEND(k+1,i,j) - TEND(k,i,j) ) * RFDZ(k)
             end do

          end do
          end do

       end if

       if ( ATMOS_PHY_TB_SMG_backscatter ) then

#define f2h(k,i,j,p) ( ( FZ(k+p-1,i,j) - FZ(k+p-2,i,j) ) / ( FZ(k+1,i,j) - FZ(k-1,i,j) ) )

          !$omp parallel

          ! MOMZ : dfy/dx - dfx/dy
          !$omp do collapse(2)
          !$acc parallel loop async collapse(2) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
             do k = KS, KE-KE_OFF
                MOMZ_t(k,i,j) = ( ( ( f2h(k,i+1,j,1) * random_my(k+1,i+1,j) &
                                    + f2h(k,i+1,j,2) * random_my(k,i+1,j) ) &
                                  - ( f2h(k,i-1,j,1) * random_my(k+1,i-1,j) &
                                    + f2h(k,i-1,j,2) * random_my(k,i-1,j) ) &
                                  ) / ( FDX(i) + FDX(i-1) ) &
                                - ( ( f2h(k,i,j+1,1) * random_mx(k+1,i,j+1) &
                                    + f2h(k,i,j+1,2) * random_mx(k,i,j+1) ) &
                                  - ( f2h(k,i,j-1,1) * random_mx(k+1,i,j-1) &
                                    + f2h(k,i,j+1,2) * random_mx(k,i,j-1) ) &
                                  ) / ( FDY(j) + FDY(j-1) ) &
                                )
             end do
             if( BND_U ) then
                MOMZ_t(KE,i,j) = 0.0_RP
             endif
          end do
          end do
          !$omp end do nowait

          ! MOMX : dfz/dy - dfy/dz
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
             do k = KS, KE
                MOMX_t(k,i,j) = ( ( ( random_mz(k,i+1,j+1) + random_mz(k,i,j+1) ) * 0.5_RP &
                                  - ( random_mz(k,i+1,j-1) + random_mz(k,i,j-1) ) * 0.5_RP ) / ( FDY(j) + FDY(j-1) ) &
                                )
             end do
          end do
          end do
          !$omp end do nowait

          ! MOMY : dfx/dz - dfz/dx
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
             do k = KS, KE
                MOMY_t(k,i,j) = ( &
                                  - ( ( random_mz(k,i+1,j+1) + random_mz(k,i+1,j) ) * 0.5_RP &
                                    - ( random_mz(k,i-1,j+1) + random_mz(k,i-1,j) ) * 0.5_RP ) / ( FDX(i) + FDX(i-1) ) &
                                )
             end do
          end do
          end do
          !$omp end do nowait

          !$omp end parallel

       else

          !$omp parallel

!OCL XFILL
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMZ_t(k,i,j) = 0.0_RP
          end do
          end do
          end do
          !$omp end do nowait

!OCL XFILL
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMX_t(k,i,j) = 0.0_RP
          end do
          end do
          end do
          !$omp end do nowait

!OCL XFILL
          !$omp do collapse(2)
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             MOMY_t(k,i,j) = 0.0_RP
          end do
          end do
          end do
          !$omp end do nowait

          !$omp end parallel

       end if

       !##### Thermodynamic Equation #####

       if ( ATMOS_PHY_TB_SMG_implicit ) then

          !$omp parallel do collapse(2) &
          !$omp private (ap,d)
          !$acc parallel loop async collapse(2) default(present) private(ap,d)
          do j = JJS, JJE
          do i = IIS, IIE

             ap = - dt * 0.25_RP * ( DENS(KS,i,j)+DENS(KS+1,i,j) ) &
                                 * ( Kh(KS,i,j)+Kh(KS+1,i,j) ) &
                                 * RFDZ(KS)
             a(KS,i,j) = ap * RCDZ(KS)
             c(KS,i,j) = 0.0_RP
             b(KS,i,j) = - a(KS,i,j) + DENS(KS,i,j)
             do k = KS+1, KE-1
                c(k,i,j) = ap * RCDZ(k)
                ap = - dt * 0.25_RP * ( DENS(k,i,j)+DENS(k+1,i,j) ) &
                                    * ( Kh(k,i,j)+Kh(k+1,i,j) ) &
                                   * RFDZ(k)
                a(k,i,j) = ap * RCDZ(k)
                b(k,i,j) = - a(k,i,j) - c(k,i,j) + DENS(k,i,j)
             end do
             a(KE,i,j) = 0.0_RP
             c(KE,i,j) = ap * RCDZ(KE)
             b(KE,i,j) = - c(KE,i,j) + DENS(KE,i,j)

          end do
          end do

       end if

       call calc_flux_phi( &
            qflx_sgs_rhot, &
            DENS, POTT, Kh, 1.0_RP, &
            GSQRT, J13G, J23G, J33G, MAPF, &
            ATMOS_PHY_TB_SMG_horizontal, &
            ATMOS_PHY_TB_SMG_implicit, &
            a, b, c, dt, &
            IIS, IIE, JJS, JJE, &
            BND_D, BND_U )

       if ( ATMOS_PHY_TB_SMG_backscatter ) then

          !$omp parallel do collapse(2)
          !$acc parallel loop async collapse(2) default(present)
          do j = JJS-1, JJE+1
          do i = IIS-1, IIE+1

             do k = KS-1, KE+1
                dd(k,i,j) = sqrt( ( ( POTT(k+1,i,j) - POTT(k-1,i,j) ) / ( FDZ(k) + FDZ(k-1) ) )**2 &
                                + ( ( POTT(k,i+1,j) - POTT(k,i-1,j) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                                + ( ( POTT(k,i,j+1) - POTT(k,i,j-1) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                            )
             end do
             if( BND_D ) then
             dd(KS,i,j) = sqrt( ( ( POTT(KS+1,i,j) - POTT(KS,i,j) ) * RFDZ(KS) )**2 &
                              + ( ( POTT(KS,i+1,j) - POTT(KS,i-1,j) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                              + ( ( POTT(KS,i,j+1) - POTT(KS,i,j-1) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                              )
             endif
             if( BND_U ) then
             dd(KE,i,j) = sqrt( ( ( POTT(KE,i,j) - POTT(KE-1,i,j) ) * RFDZ(KE-1) )**2 &
                              + ( ( POTT(KE,i+1,j) - POTT(KE,i-1,j) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                              + ( ( POTT(KE,i,j+1) - POTT(KE,i,j-1) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                              )

             endif
          end do
          end do

          !$omp parallel do collapse(2) &
          !$omp private(flxz)
          !$acc parallel loop async collapse(2) default(present) private(flxz)
          do j = JJS, JJE
          do i = IIS, IIE
             do k = KS-1, KE
                flxz(k) = ( f2h(k,i,j,1) * random_qz(k+1,i,j) * dd(k+1,i,j) + f2h(k,i,j,2) * random_qz(k,i,j) * dd(k,i,j) )
             end do
             if( BND_D ) then
                flxz(KS-1) = 0.0_RP
             endif
             if( BND_U ) then
                flxz(KE  ) = 0.0_RP
             endif
             do k = KS, KE
                RHOT_t(k,i,j) = ( ( flxz(k) - flxz(k-1) ) * RCDZ(k) &
                                + ( random_qx(k,i+1,j) * dd(k,i+1,j) - random_qx(k,i-1,j) * dd(k,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
                                + ( random_qy(k,i,j+1) * dd(k,i,j+1) - random_qy(k,i,j-1) * dd(k,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
                                )
             end do
          end do
          end do

       else

          !$omp parallel do collapse(2)
!OCL XFILL
          !$acc parallel loop async collapse(3) default(present)
          do j = JJS, JJE
          do i = IIS, IIE
          do k = KS, KE
             RHOT_t(k,i,j) = 0.0_RP
          end do
          end do
          end do

       end if

    enddo
    enddo

    !##### Tracers #####
    do iq = 1, QA

       if ( .not. TRACER_ADVC(iq) ) cycle

       do JJS = JS, JE, JBLOCK
       JJE = JJS+JBLOCK-1
       do IIS = IS, IE, IBLOCK
       IIE = IIS+IBLOCK-1

          call calc_flux_phi( &
               qflx_sgs_rhoq(:,:,:,:,iq), &
               DENS, QTRC(:,:,:,iq), Kh, 1.0_RP, &
               GSQRT, J13G, J23G, J33G, MAPF, &
               ATMOS_PHY_TB_SMG_horizontal, &
               ATMOS_PHY_TB_SMG_implicit, &
               a, b, c, dt, &
               IIS, IIE, JJS, JJE, &
               BND_D, BND_U )


          if ( ATMOS_PHY_TB_SMG_backscatter .and. iq == I_QV ) then

             !$omp parallel do collapse(2)
             !$acc parallel loop async collapse(2) default(present)
             do j = JJS-1, JJE+1
             do i = IIS-1, IIE+1

                do k = KS-1, KE+1
                   dd(k,i,j) = sqrt( ( ( QTRC(k+1,i,j,iq) - QTRC(k-1,i,j,iq) ) / ( FDZ(k) + FDZ(k-1) ) )**2 &
                                   + ( ( QTRC(k,i+1,j,iq) - QTRC(k,i-1,j,iq) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                                   + ( ( QTRC(k,i,j+1,iq) - QTRC(k,i,j-1,iq) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                               )
                end do
                if( BND_D ) then
                dd(KS,i,j) = sqrt( ( ( QTRC(KS+1,i,j,iq) - QTRC(KS,i,j,iq) ) * RFDZ(KS) )**2 &
                                 + ( ( QTRC(KS,i+1,j,iq) - QTRC(KS,i-1,j,iq) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                                 + ( ( QTRC(KS,i,j+1,iq) - QTRC(KS,i,j-1,iq) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                                 )
                endif
                if( BND_U ) then
                dd(KE,i,j) = sqrt( ( ( QTRC(KE,i,j,iq) - QTRC(KE-1,i,j,iq) ) * RFDZ(KE-1) )**2 &
                                 + ( ( QTRC(KE,i+1,j,iq) - QTRC(KE,i-1,j,iq) ) / ( FDX(i) + FDX(i-1) ) )**2 &
                                 + ( ( QTRC(KE,i,j+1,iq) - QTRC(KE,i,j-1,iq) ) / ( FDY(j) + FDY(j-1) ) )**2 &
                                 )
                endif
             end do
             end do

             !$omp parallel do collapse(2) &
             !$omp private (flxz)
             !$acc parallel loop async collapse(2) default(present) private(flxz)
             do j = JJS, JJE
             do i = IIS, IIE
                do k = KS-1, KE
                   flxz(k) = ( f2h(k,i,j,1) * random_qz(k+1,i,j) * dd(k+1,i,j) + f2h(k,i,j,2) * random_qz(k,i,j) * dd(k,i,j) )
                end do
                if( BND_D ) then
                   flxz(KS-1) = 0.0_RP
                endif
                if( BND_U ) then
                   flxz(KE  ) = 0.0_RP
                endif
                do k = KS, KE
                   RHOQ_t(k,i,j,iq) = ( ( flxz(k) - flxz(k-1) ) * RCDZ(k) &
                                      + ( random_qx(k,i+1,j) * dd(k,i+1,j) - random_qx(k,i-1,j) * dd(k,i-1,j) ) / ( FDX(i) + FDX(i-1) ) &
                                      + ( random_qy(k,i,j+1) * dd(k,i,j+1) - random_qy(k,i,j-1) * dd(k,i,j-1) ) / ( FDY(j) + FDY(j-1) ) &
                                      )
                end do
             end do
             end do

          else

             !$omp parallel do collapse(2)
!OCL XFILL
             !$acc parallel loop async collapse(3) default(present)
             do j = JJS, JJE
             do i = IIS, IIE
             do k = KS, KE
                RHOQ_t(k,i,j,iq) = 0.0_RP
             end do
             end do
             end do

          end if

       enddo
       enddo

    enddo ! scalar quantities loop
#ifdef DEBUG
    iq = IUNDEF
#endif

    call FILE_HISTORY_in( TKE(:,:,:), 'TKE_SMG', 'turbulent kinetic energy (Smagorinsky)', 'm2/s2', fill_halo=.true. )


    !$acc end data

    return
  end subroutine ATMOS_PHY_TB_smg

#ifdef SCALE_CUDA
  !-----------------------------------------------------------------------------
  !> ATMOS_PHY_TB_smg in CUDA C++ (the default options; see the setup), launched on the OpenACC
  !> queue without waiting. The arrays must be on the device. TKE is returned, not put to history.
  subroutine ATMOS_PHY_TB_smg_cuda( &
       qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, &
       qflx_sgs_rhot, qflx_sgs_rhoq,                &
       MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t,      &
       Nu, Ri, Pr, TKE,                             &
       MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2       )
    use openacc, only: &
       acc_get_cuda_stream, &
       acc_async_noval
    use scale_const, only: &
       EPS => CONST_EPS
    use scale_atmos_grid_cartesC, only: &
       FDZ  => ATMOS_GRID_CARTESC_FDZ,  &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       RFDZ => ATMOS_GRID_CARTESC_RFDZ, &
       FDX  => ATMOS_GRID_CARTESC_FDX,  &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       FDY  => ATMOS_GRID_CARTESC_FDY,  &
       RCDY => ATMOS_GRID_CARTESC_RCDY, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    implicit none
    real(RP), intent(out) :: qflx_sgs_momz(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_momx(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_momy(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_rhot(KA,IA,JA,3)
    real(RP), intent(out) :: qflx_sgs_rhoq(KA,IA,JA,3,QA)
    real(RP), intent(out) :: MOMZ_t(KA,IA,JA), MOMX_t(KA,IA,JA), MOMY_t(KA,IA,JA), RHOT_t(KA,IA,JA)
    real(RP), intent(out) :: RHOQ_t(KA,IA,JA,QA)
    real(RP), intent(out) :: Nu(KA,IA,JA), Ri(KA,IA,JA), Pr(KA,IA,JA), TKE(KA,IA,JA)
    real(RP), intent(in)  :: MOMZ(KA,IA,JA), MOMX(KA,IA,JA), MOMY(KA,IA,JA)
    real(RP), intent(in)  :: POTT(KA,IA,JA), DENS(KA,IA,JA), QTRC(KA,IA,JA,QA), N2(KA,IA,JA)

    real(RP) :: par(10)
    integer  :: iq, n
    !---------------------------------------------------------------------------

    if ( cuda_nq < 0 ) then
       cuda_stream = acc_get_cuda_stream( acc_async_noval )
       allocate( cuda_iq(max(QA,1)) )
       n = 0
       do iq = 1, QA
          if ( TRACER_ADVC(iq) ) then
             n = n + 1
             cuda_iq(n) = iq
          endif
       enddo
       cuda_nq = n
       LOG_INFO("ATMOS_PHY_TB_smg_cuda",*) 'CUDA version of the Smagorinsky scheme: use_cuda, check_cuda = ', &
                                           ATMOS_PHY_TB_SMG_use_cuda, ATMOS_PHY_TB_SMG_check_cuda
    endif

    par = (/ FmC, FhB, PrN, RiC, RRiC, PrNovRiC, ATMOS_PHY_TB_SMG_NU_MAX, EPS, C1o, tke_fact /)

    call undef_momz_faces( qflx_sgs_momz )

    !$acc host_data use_device(MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2, lambda, &
    !$acc     RCDZ, RFDZ, FDZ, RCDX, RFDX, FDX, RCDY, RFDY, FDY, &
    !$acc     qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, qflx_sgs_rhot, qflx_sgs_rhoq, &
    !$acc     MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t, Nu, Ri, Pr, TKE)
    call atmos_phy_tb_smg_cuda_c( KA, KS, KE, IA, IS, IE, JA, JS, JE,                              &
                                  merge(1, 0, BND_D), merge(1, 0, BND_U), cuda_nq, cuda_iq, par, cuda_stream, &
                                  MOMZ, MOMX, MOMY, POTT, DENS, QTRC, N2, lambda,                     &
                                  RCDZ, RFDZ, FDZ, RCDX, RFDX, FDX, RCDY, RFDY, FDY,                  &
                                  qflx_sgs_momz, qflx_sgs_momx, qflx_sgs_momy, qflx_sgs_rhot, qflx_sgs_rhoq, &
                                  MOMZ_t, MOMX_t, MOMY_t, RHOT_t, RHOQ_t, Nu, Ri, Pr, TKE              )
    !$acc end host_data

    return
  end subroutine ATMOS_PHY_TB_smg_cuda
#endif

  !-----------------------------------------------------------------------------
  !> The horizontal fluxes of MOMZ are computed on the faces k = KS..KE-1, and on k = KE when the domain continues
  !> above (vertical decomposition). On the bottom and top faces of the domain they are neither computed nor used;
  !> they are set to UNDEF there, which the history writes as missing values.
  subroutine undef_momz_faces( qflx_sgs_momz )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    implicit none
    real(RP), intent(inout) :: qflx_sgs_momz(KA,IA,JA,3)
    !---------------------------------------------------------------------------

    if ( BND_D ) then
       !$acc kernels async default(present)
       qflx_sgs_momz(KS-1,:,:,XDIR:YDIR) = UNDEF
       !$acc end kernels
    endif
    if ( BND_U ) then
       !$acc kernels async default(present)
       qflx_sgs_momz(KE  ,:,:,XDIR:YDIR) = UNDEF
       !$acc end kernels
    endif

    return
  end subroutine undef_momz_faces


  function mixlen(dz, dx, dy, filter_fact)
    implicit none
    real(RP), intent(in) :: dz
    real(RP), intent(in) :: dx
    real(RP), intent(in) :: dy
    real(RP), intent(in) :: filter_fact
    real(RP) :: mixlen ! (out)

    mixlen = fact(dz, dx, dy) * filter_fact * ( dz * dx * dy )**OneOverThree ! Scotti et al. (1993)

    return
  end function mixlen

  function fact(dz, dx, dy)
    real(RP), intent(in) :: dz
    real(RP), intent(in) :: dx
    real(RP), intent(in) :: dy
    real(RP) :: fact ! (out)

    real(RP), parameter :: oot = -1.0_RP/3.0_RP
    real(RP), parameter :: fot =  5.0_RP/3.0_RP
    real(RP), parameter :: eot = 11.0_RP/3.0_RP
    real(RP), parameter :: tof = -3.0_RP/4.0_RP
    real(RP) :: a1, a2, b1, b2, dmax


    dmax = max(dz, dx, dy)
    if ( dz == dmax ) then
       a1 = dx / dmax
       a2 = dy / dmax
    else if ( dx == dmax ) then
       a1 = dz / dmax
       a2 = dy / dmax
    else ! dy == dmax
       a1 = dz / dmax
       a2 = dx / dmax
    end if
    b1 = atan( a1/a2 )
    b2 = atan( a2/a1 )

   fact = 1.736_RP * (a1*a2)**oot &
         * ( 4.0_RP*p1(b1)*a1**oot + 0.222_RP*p2(b1)*a1**fot + 0.077*p3(b1)*a1**eot - 3.0_RP*b1 &
           + 4.0_RP*p1(b2)*a2**oot + 0.222_RP*p2(b2)*a2**fot + 0.077*p3(b2)*a2**eot - 3.0_RP*b2 &
           )**tof
   return
  end function fact
  function p1(z)
    real(RP), intent(in) :: z
    real(RP) :: p1 ! (out)

    p1 = 2.5_RP * p2(z) - 1.5_RP * sin(z) * cos(z)**TwoOverThree
    return
  end function p1
  function p2(z)
    real(RP), intent(in) :: z
    real(RP) :: p2 ! (out)

    p2 = 0.986_RP * z + 0.073_RP * z**2 - 0.418_RP * z**3 + 0.120_RP * z**4
    return
  end function p2
  function p3(z)
    real(RP), intent(in) :: z
    real(RP) :: p3 ! (out)

    p3 = 0.976_RP * z + 0.188_RP * z**2 - 1.169_RP * z**3 + 0.755_RP * z**4 - 0.151_RP * z**5
    return
  end function p3

end module scale_atmos_phy_tb_smg
