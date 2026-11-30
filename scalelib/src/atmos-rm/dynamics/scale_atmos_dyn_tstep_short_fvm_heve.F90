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
    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_setup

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
       DPRES0, RT2P,                          &
       num_diff, wdamp_coef,        &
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
    real(RP), intent(in)         :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)         :: wdamp_coef(KA)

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
    real(RP) :: POTT (KA,IA,JA) ! potential temperature [K]
    real(RP) :: DPRES(KA,IA,JA) ! pressure - reference pressure

    real(RP) :: pgft  ! pressure gradient force
    real(RP) :: buoyt ! buoyancy force

    ! flux
    real(RP) :: qflx_hi  (KA,IA,JA,3)
    real(RP) :: advch ! horizontal advection
    real(RP) :: advcv ! vertical advection
    real(RP) :: wdamp ! rayleight damping for W
    real(RP) :: div   ! divergence damping

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IFS_OFF, JFS_OFF, KE_OFF
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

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
          enddo
       enddo
    enddo
    !$omp end do nowait

    if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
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


    !$omp parallel private(i,j,k,advcv,advch,div)

    !-----< update momentum (x) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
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


    !$omp parallel private(i,j,k,advcv,advch,div,pgft)

    !-----< update momentum (y) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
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

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp

  !-----------------------------------------------------------------------------
  subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp_comm( &
       DENS_RK, MOMZ_RK, MOMX_RK, MOMY_RK, RHOT_RK,    &
       mflx_hi, tflx_hi,                               &
       DENS0,   MOMZ0,   MOMX0,   MOMY0,   RHOT0,      &
       DENS,    MOMZ,    MOMX,    MOMY,    RHOT,       &
       DENS_t,  MOMZ_t,  MOMX_t,  MOMY_t,  RHOT_t,     &
       DPRES0, RT2P,                          &
       num_diff, wdamp_coef,        &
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
    real(RP), intent(in)         :: num_diff(KA,IA,JA,5,3)
    real(RP), intent(in)         :: wdamp_coef(KA)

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
    real(RP) :: POTT (KA,IA,JA) ! potential temperature [K]
    real(RP) :: DPRES(KA,IA,JA) ! pressure - reference pressure

    real(RP) :: pgft  ! pressure gradient force
    real(RP) :: buoyt ! buoyancy force

    ! flux
    real(RP) :: qflx_hi  (KA,IA,JA,3)
    real(RP) :: advch ! horizontal advection
    real(RP) :: advcv ! vertical advection
    real(RP) :: wdamp ! rayleight damping for W
    real(RP) :: div   ! divergence damping

    integer  :: IIS, IIE
    integer  :: JJS, JJE
    integer  :: IFS_OFF, JFS_OFF, KE_OFF
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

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
          enddo
       enddo
    enddo
    !$omp end do nowait

    if( BND_D .or. BND_U ) then
       !$omp do OMP_SCHEDULE_ collapse(2)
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


    !$omp parallel private(i,j,k,advcv,advch,div,pgft)

    !-----< update momentum (x) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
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


    !$omp parallel private(i,j,k,advcv,advch,div,pgft)

    !-----< update momentum (y) >-----

    !$omp do OMP_SCHEDULE_ collapse(2)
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

    return
  end subroutine ATMOS_DYN_Tstep_short_fvm_heve_comp_comm

end module scale_atmos_dyn_tstep_short_fvm_heve
