!-------------------------------------------------------------------------------
!> module atmosphere / reference state
!!
!! @par Description
!!          Reference state of Atmosphere
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_refstate
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index, only: &
     KAG, KSG, KEG, KHALO, &
     IAL, ISL, IEL, ISLB, IELB, &
     JAL, JSL, JEL, JSLB, JELB, &
     KS_inG, KE_inG, Offset_i, Offset_j
  use scale_atmos_grid_cartesC, only: &
     CZG => ATMOS_GRID_CARTESC_CZG, &
     FZG => ATMOS_GRID_CARTESC_FZG, &
     FDZG => ATMOS_GRID_CARTESC_FDZG, &
     CDZG => ATMOS_GRID_CARTESC_CDZG
  use scale_atmos_grid_cartesC_real, only: &
     REAL_CZG => ATMOS_GRID_CARTESC_REAL_CZG, &
     REAL_FZG => ATMOS_GRID_CARTESC_REAL_FZG, &
     REAL_PHIG => ATMOS_GRID_CARTESC_REAL_PHIG
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_REFSTATE_setup
  public :: ATMOS_REFSTATE_finalize
  public :: ATMOS_REFSTATE_read
  public :: ATMOS_REFSTATE_write
  public :: ATMOS_REFSTATE_update

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical,  public :: ATMOS_REFSTATE_UPDATE_FLAG = .false.

  real(RP), public, allocatable :: ATMOS_REFSTATE_pres(:,:,:) !< refernce pressure [Pa]
  real(RP), public, allocatable :: ATMOS_REFSTATE_temp(:,:,:) !< refernce temperature [K]
  real(RP), public, allocatable :: ATMOS_REFSTATE_dens(:,:,:) !< refernce density [kg/m3]
  real(RP), public, allocatable :: ATMOS_REFSTATE_pott(:,:,:) !< refernce potential temperature [K]
  real(RP), public, allocatable :: ATMOS_REFSTATE_qv  (:,:,:) !< refernce vapor [kg/kg]

  real(RP), public, allocatable :: ATMOS_REFSTATE1D_pres(:) !< 1D refernce pressure [Pa]
  real(RP), public, allocatable :: ATMOS_REFSTATE1D_temp(:) !< 1D refernce temperature [K]
  real(RP), public, allocatable :: ATMOS_REFSTATE1D_dens(:) !< 1D refernce density [kg/m3]
  real(RP), public, allocatable :: ATMOS_REFSTATE1D_pott(:) !< 1D refernce potential temperature [K]
  real(RP), public, allocatable :: ATMOS_REFSTATE1D_qv  (:) !< 1D refernce vapor [kg/kg]

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  private :: ATMOS_REFSTATE_generate_isa
  private :: ATMOS_REFSTATE_generate_uniform
  private :: ATMOS_REFSTATE_generate_zero

  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  character(len=H_LONG),  private :: ATMOS_REFSTATE_IN_BASENAME  = ''                   !< basename of the input  file
  logical,                private :: ATMOS_REFSTATE_IN_CHECK_COORDINATES = .true.
  character(len=H_LONG),  private :: ATMOS_REFSTATE_OUT_BASENAME = ''                   !< basename of the output file
  character(len=H_MID),   private :: ATMOS_REFSTATE_OUT_TITLE    = 'SCALE-RM RefState'  !< title    of the output file
  character(len=H_SHORT), private :: ATMOS_REFSTATE_OUT_DTYPE    = 'DEFAULT'            !< REAL4 or REAL8

  character(len=H_SHORT), private :: ATMOS_REFSTATE_TYPE         = 'UNIFORM'            !< profile type
  real(RP),               private :: ATMOS_REFSTATE_TEMP_SFC     = 300.0_RP             !< surface temperature           [K]
  real(RP),               private :: ATMOS_REFSTATE_RH           =   0.0_RP             !< surface & environment RH      [%]
  real(RP),               private :: ATMOS_REFSTATE_POTT_UNIFORM = 300.0_RP             !< uniform potential temperature [K]
  real(DP),               private :: ATMOS_REFSTATE_UPDATE_DT    =  -1.0_DP

  real(DP),               private :: last_updated                = 0.0_DP             !< time of the last update (0: not updated)

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_REFSTATE_setup( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       CZ, FZ, REAL_CZ, REAL_FZ, REAL_PHI )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    implicit none
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE

    real(RP), intent(in) :: CZ      (  KA)
    real(RP), intent(in) :: FZ      (0:KA)
    real(RP), intent(in) :: REAL_CZ (  KA,IA,JA)
    real(RP), intent(in) :: REAL_FZ (0:KA,IA,JA)
    real(RP), intent(in) :: REAL_PHI(  KA,IA,JA)

    namelist / PARAM_ATMOS_REFSTATE / &
       ATMOS_REFSTATE_IN_BASENAME,  &
       ATMOS_REFSTATE_OUT_BASENAME, &
       ATMOS_REFSTATE_OUT_TITLE,    &
       ATMOS_REFSTATE_OUT_DTYPE,    &
       ATMOS_REFSTATE_TYPE,         &
       ATMOS_REFSTATE_TEMP_SFC,     &
       ATMOS_REFSTATE_RH,           &
       ATMOS_REFSTATE_POTT_UNIFORM, &
       ATMOS_REFSTATE_UPDATE_DT

    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_REFSTATE_setup",*) 'Setup'

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_REFSTATE,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_REFSTATE_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_REFSTATE_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_REFSTATE. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_REFSTATE)

    allocate( ATMOS_REFSTATE_pres(KA,IA,JA) )
    allocate( ATMOS_REFSTATE_temp(KA,IA,JA) )
    allocate( ATMOS_REFSTATE_dens(KA,IA,JA) )
    allocate( ATMOS_REFSTATE_pott(KA,IA,JA) )
    allocate( ATMOS_REFSTATE_qv  (KA,IA,JA) )
    ATMOS_REFSTATE_pres(:,:,:) = UNDEF
    ATMOS_REFSTATE_temp(:,:,:) = UNDEF
    ATMOS_REFSTATE_dens(:,:,:) = UNDEF
    ATMOS_REFSTATE_pott(:,:,:) = UNDEF
    ATMOS_REFSTATE_qv  (:,:,:) = UNDEF

    allocate( ATMOS_REFSTATE1D_pres(KAG) )
    allocate( ATMOS_REFSTATE1D_temp(KAG) )
    allocate( ATMOS_REFSTATE1D_dens(KAG) )
    allocate( ATMOS_REFSTATE1D_pott(KAG) )
    allocate( ATMOS_REFSTATE1D_qv  (KAG) )
    ATMOS_REFSTATE1D_pres(:) = UNDEF
    ATMOS_REFSTATE1D_temp(:) = UNDEF
    ATMOS_REFSTATE1D_dens(:) = UNDEF
    ATMOS_REFSTATE1D_pott(:) = UNDEF
    ATMOS_REFSTATE1D_qv  (:) = UNDEF

    LOG_NEWLINE
    LOG_INFO("ATMOS_REFSTATE_setup",*) 'Reference state settings'
    if ( ATMOS_REFSTATE_IN_BASENAME /= '' ) then
       LOG_INFO_CONT(*) 'Input file of reference state  : ', trim(ATMOS_REFSTATE_IN_BASENAME)
    else
       LOG_INFO_CONT(*) 'Input file of reference state  : Nothing, generate internally'
    endif

    if ( ATMOS_REFSTATE_OUT_BASENAME /= '' ) then
       LOG_INFO_CONT(*) 'Output file of reference state : ', trim(ATMOS_REFSTATE_OUT_BASENAME)
    else
       LOG_INFO_CONT(*) 'Output file of reference state : No output'
    endif

    ! input or generate reference profile
    if ( ATMOS_REFSTATE_IN_BASENAME /= '' ) then

       call ATMOS_REFSTATE_read( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, & ! [IN]
                                 CZG(:), FZG(:),                              & ! [IN]
                                 REAL_CZG(:,:,:), REAL_FZG(:,:,:),            & ! [IN]
                                 REAL_PHIG(:,:,:)                             ) ! [IN]

    else
       if ( ATMOS_REFSTATE_TYPE == 'ISA' ) then

          LOG_INFO_CONT(*) 'Reference type                 : ISA'
          LOG_INFO_CONT(*) 'Surface temperature      [K]   : ', ATMOS_REFSTATE_TEMP_SFC
          LOG_INFO_CONT(*) 'Surface & environment RH [%]   : ', ATMOS_REFSTATE_RH

          call ATMOS_REFSTATE_generate_isa( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, & ! [IN]
                                            CZG(:), FZG(:),                              & ! [IN]
                                            REAL_CZG(:,:,:), REAL_FZG(:,:,:),            & ! [IN]
                                            REAL_PHIG(:,:,:)                             ) ! [IN]

       elseif ( ATMOS_REFSTATE_TYPE == 'UNIFORM' ) then

          LOG_INFO_CONT(*) 'Reference type                 : UNIFORM POTT'
          LOG_INFO_CONT(*) 'Potential temperature          : ', ATMOS_REFSTATE_POTT_UNIFORM

          call ATMOS_REFSTATE_generate_uniform( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, & ! [IN]
                                                CZG(:), FZG(:),                              & ! [IN]
                                                REAL_CZG(:,:,:), REAL_FZG(:,:,:),            & ! [IN]
                                                REAL_PHIG(:,:,:)                             ) ! [IN]

       elseif ( ATMOS_REFSTATE_TYPE == 'ZERO' ) then

          LOG_INFO_CONT(*) 'Reference type                 : ZERO'

          call ATMOS_REFSTATE_generate_zero( KA, IA, JA, KAG )

       elseif ( ATMOS_REFSTATE_TYPE == 'INIT' ) then

          if ( ATMOS_REFSTATE_UPDATE_DT >= 0.0_RP ) then
             ATMOS_REFSTATE_UPDATE_FLAG = .true.
          endif

          LOG_INFO_CONT(*) 'Reference type                 : Generate from initial data'
          LOG_INFO_CONT(*) 'Update state?                  : ', ATMOS_REFSTATE_UPDATE_FLAG
          LOG_INFO_CONT(*) 'Update interval [sec]          : ', ATMOS_REFSTATE_UPDATE_DT

       else
          LOG_ERROR("ATMOS_REFSTATE_setup",*) 'ATMOS_REFSTATE_TYPE must be "ISA", "UNIFORM", "ZERO", or "INIT". Check! : ', trim(ATMOS_REFSTATE_TYPE)
          call PRC_abort
       endif

    endif

    return
  end subroutine ATMOS_REFSTATE_setup

  subroutine ATMOS_REFSTATE_finalize

    deallocate( ATMOS_REFSTATE_pres )
    deallocate( ATMOS_REFSTATE_temp )
    deallocate( ATMOS_REFSTATE_dens )
    deallocate( ATMOS_REFSTATE_pott )
    deallocate( ATMOS_REFSTATE_qv   )

    deallocate( ATMOS_REFSTATE1D_pres )
    deallocate( ATMOS_REFSTATE1D_temp )
    deallocate( ATMOS_REFSTATE1D_dens )
    deallocate( ATMOS_REFSTATE1D_pott )
    deallocate( ATMOS_REFSTATE1D_qv   )

    return
  end subroutine ATMOS_REFSTATE_finalize

  !-----------------------------------------------------------------------------
  !> Read reference state profile
  subroutine ATMOS_REFSTATE_read( &
       KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
       CZG, FZG, REAL_CZG, REAL_FZG, REAL_PHIG )
    use scale_file_cartesC, only: &
       FILE_CARTESC_open, &
       FILE_CARTESC_check_coordinates, &
       FILE_CARTESC_read, &
       FILE_CARTESC_close
    use scale_prc, only: &
       PRC_abort
    use mpi
    use scale_prc_cartesC, only: &
       PRC_LOCAL_COMM_Z
    use scale_comm_cartesC, only: &
       COMM_datatype
    implicit none

    integer,  intent(in) :: KAG, KSG, KEG
    integer,  intent(in) :: IAL, ISL, IEL
    integer,  intent(in) :: JAL, JSL, JEL
    real(RP), intent(in) :: CZG      (  KAG)
    real(RP), intent(in) :: FZG      (0:KAG)
    real(RP), intent(in) :: REAL_CZG (  KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_FZG (0:KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_PHIG(  KAG,IAL,JAL)

    integer :: KKS, KKE
    integer :: fid
    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_REFSTATE_read",*) 'Input reference state profile '

    if ( ATMOS_REFSTATE_IN_BASENAME /= '' ) then

       call FILE_CARTESC_open( ATMOS_REFSTATE_IN_BASENAME, fid )

       if ( ATMOS_REFSTATE_IN_CHECK_COORDINATES ) then
          call FILE_CARTESC_check_coordinates( fid, atmos=.true. )
       end if

       KKS = KS_inG - KHALO
       KKE = KE_inG + KHALO

       ATMOS_REFSTATE1D_pres(:) = 0.0_RP
       ATMOS_REFSTATE1D_temp(:) = 0.0_RP
       ATMOS_REFSTATE1D_dens(:) = 0.0_RP
       ATMOS_REFSTATE1D_pott(:) = 0.0_RP
       ATMOS_REFSTATE1D_qv  (:) = 0.0_RP

       ! 1D
       call FILE_CARTESC_read( fid, 'PRES_ref', 'Z', ATMOS_REFSTATE1D_pres(KKS:KKE) )
       call FILE_CARTESC_read( fid, 'TEMP_ref', 'Z', ATMOS_REFSTATE1D_temp(KKS:KKE) )
       call FILE_CARTESC_read( fid, 'DENS_ref', 'Z', ATMOS_REFSTATE1D_dens(KKS:KKE) )
       call FILE_CARTESC_read( fid, 'POTT_ref', 'Z', ATMOS_REFSTATE1D_pott(KKS:KKE) )
       call FILE_CARTESC_read( fid, 'QV_ref',   'Z', ATMOS_REFSTATE1D_qv  (KKS:KKE) )

       call MPI_Allreduce( MPI_IN_PLACE, ATMOS_REFSTATE1D_pres, KAG, COMM_datatype, MPI_SUM, PRC_LOCAL_COMM_Z, ierr )
       call MPI_Allreduce( MPI_IN_PLACE, ATMOS_REFSTATE1D_temp, KAG, COMM_datatype, MPI_SUM, PRC_LOCAL_COMM_Z, ierr )
       call MPI_Allreduce( MPI_IN_PLACE, ATMOS_REFSTATE1D_dens, KAG, COMM_datatype, MPI_SUM, PRC_LOCAL_COMM_Z, ierr )
       call MPI_Allreduce( MPI_IN_PLACE, ATMOS_REFSTATE1D_pott, KAG, COMM_datatype, MPI_SUM, PRC_LOCAL_COMM_Z, ierr )
       call MPI_Allreduce( MPI_IN_PLACE, ATMOS_REFSTATE1D_qv  , KAG, COMM_datatype, MPI_SUM, PRC_LOCAL_COMM_Z, ierr )

       ! 3D
       call FILE_CARTESC_read( fid, 'PRES_ref3D', 'ZXY', ATMOS_REFSTATE_pres(:,:,:) )
       call FILE_CARTESC_read( fid, 'TEMP_ref3D', 'ZXY', ATMOS_REFSTATE_temp(:,:,:) )
       call FILE_CARTESC_read( fid, 'DENS_ref3D', 'ZXY', ATMOS_REFSTATE_dens(:,:,:) )
       call FILE_CARTESC_read( fid, 'POTT_ref3D', 'ZXY', ATMOS_REFSTATE_pott(:,:,:) )
       call FILE_CARTESC_read( fid, 'QV_ref3D',   'ZXY', ATMOS_REFSTATE_qv  (:,:,:) )

    else
       LOG_ERROR("ATMOS_REFSTATE_read",*) 'refstate file is not specified.'
       call PRC_abort
    endif

    call ATMOS_REFSTATE_calc3D( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                CZG(:), FZG(:), REAL_CZG(:,:,:), REAL_FZG(:,:,:), REAL_PHIG(:,:,:) )


    return
  end subroutine ATMOS_REFSTATE_read

  !-----------------------------------------------------------------------------
  !> Write reference state profile
  subroutine ATMOS_REFSTATE_write
    use scale_file_cartesC, only: &
       FILE_CARTESC_write
    implicit none

    logical, save :: first = .true.
    integer :: KKS, KKE
    !---------------------------------------------------------------------------

    if ( .not. first ) return
    first = .false.

    if ( ATMOS_REFSTATE_OUT_BASENAME /= '' ) then

       LOG_NEWLINE
       LOG_INFO("ATMOS_REFSTATE_write",*) 'Output reference state profile '

       KKS = KS_inG - KHALO
       KKE = KE_inG + KHALO

       ! 1D
       call FILE_CARTESC_write( ATMOS_REFSTATE1D_pres(KKS:KKE), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE, & ! [IN]
                          'PRES_ref', 'Reference profile of pres.', 'Pa', 'Z',   ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE1D_temp(KKS:KKE), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE, & ! [IN]
                          'TEMP_ref', 'Reference profile of temp.', 'K', 'Z',    ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE1D_dens(KKS:KKE), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE, & ! [IN]
                          'DENS_ref', 'Reference profile of rho', 'kg/m3', 'Z',  ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE1D_pott(KKS:KKE), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE, & ! [IN]
                          'POTT_ref', 'Reference profile of theta', 'K', 'Z',    ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE1D_qv(KKS:KKE),   ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE, & ! [IN]
                          'QV_ref',   'Reference profile of qv', 'kg/kg', 'Z',   ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]

       ! 3D
       call FILE_CARTESC_write( ATMOS_REFSTATE_pres(:,:,:), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE,   & ! [IN]
                          'PRES_ref3D', 'Reference profile of pres.', 'Pa', 'ZXY',   ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE_temp(:,:,:), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE,   & ! [IN]
                          'TEMP_ref3D', 'Reference profile of temp.', 'K', 'ZXY',    ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE_dens(:,:,:), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE,   & ! [IN]
                          'DENS_ref3D', 'Reference profile of rho', 'kg/m3', 'ZXY',  ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE_pott(:,:,:), ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE,   & ! [IN]
                          'POTT_ref3D', 'Reference profile of theta', 'K', 'ZXY',    ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]
       call FILE_CARTESC_write( ATMOS_REFSTATE_qv(:,:,:),   ATMOS_REFSTATE_OUT_BASENAME, ATMOS_REFSTATE_OUT_TITLE,   & ! [IN]
                          'QV_ref3D',   'Reference profile of qv', 'kg/kg', 'ZXY',   ATMOS_REFSTATE_OUT_DTYPE  ) ! [IN]

    endif

    return
  end subroutine ATMOS_REFSTATE_write

  !-----------------------------------------------------------------------------
  !> Generate reference state profile (International Standard Atmosphere)
  subroutine ATMOS_REFSTATE_generate_isa( &
       KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
       CZG, FZG, REAL_CZG, REAL_FZG, REAL_PHIG )
    use scale_const, only: &
       EPSvap => CONST_EPSvap, &
       Pstd => CONST_Pstd
    use scale_atmos_profile, only: &
       PROFILE_isa => ATMOS_PROFILE_isa
    use scale_atmos_hydrostatic, only: &
       HYDROSTATIC_buildrho => ATMOS_HYDROSTATIC_buildrho
    use scale_atmos_saturation, only: &
       SATURATION_psat_all => ATMOS_SATURATION_psat_all, &
       SATURATION_dens2qsat_all => ATMOS_SATURATION_dens2qsat_all
    implicit none
    integer, intent(in) :: KAG, KSG, KEG
    integer, intent(in) :: IAL, ISL, IEL
    integer, intent(in) :: JAL, JSL, JEL

    real(RP), intent(in) :: CZG      (  KAG)
    real(RP), intent(in) :: FZG      (0:KAG)
    real(RP), intent(in) :: REAL_CZG (  KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_FZG (0:KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_PHIG(  KAG,IAL,JAL)

    real(RP) :: temp(KAG)
    real(RP) :: pres(KAG)
    real(RP) :: dens(KAG)
    real(RP) :: pott(KAG)
    real(RP) :: qv  (KAG)
    real(RP) :: qc  (KAG)

    real(RP) :: temp_sfc
    real(RP) :: pres_sfc
    real(RP) :: pott_sfc
    real(RP) :: qv_sfc
    real(RP) :: qc_sfc

    real(RP) :: qsat(KAG)
    real(RP) :: psat_sfc

    integer  :: k
    !---------------------------------------------------------------------------

    pott_sfc = ATMOS_REFSTATE_TEMP_SFC
    pres_sfc = Pstd

    call PROFILE_isa( KAG, KSG, KEG, & ! [IN]
                      pott_sfc, pres_sfc, & ! [IN]
                      CZG(:),              & ! [IN]
                      pott(:)             ) ! [OUT]

    qv(:)  = 0.0_RP
    qc(:)  = 0.0_RP
    qv_sfc = 0.0_RP
    qc_sfc = 0.0_RP

    ! make density & pressure profile in dry condition
    call HYDROSTATIC_buildrho( KAG, KSG, KEG, &
                               pott(:), qv(:), qc(:),              & ! [IN]
                               pres_sfc, pott_sfc, qv_sfc, qc_sfc, & ! [IN]
                               CZG(:), FZG(:),                       & ! [IN]
                               dens(:), temp(:), pres(:),          & ! [OUT]
                               temp_sfc                            ) ! [OUT]

    ! calc QV from RH
    call SATURATION_psat_all( temp_sfc, psat_sfc )
    call SATURATION_dens2qsat_all( KAG, KSG, KEG, &
                                   temp(:),  dens(:), & ! [IN]
                                   qsat(:)            ) ! [OUT]

    psat_sfc = ATMOS_REFSTATE_RH * 1.E-2_RP * psat_sfc ! rh * e
    qv_sfc = EPSvap * psat_sfc / ( pres_sfc - (1.0_RP-EPSvap) * psat_sfc )
    do k = KSG, KEG
       qv(k) = ATMOS_REFSTATE_RH * 1.E-2_RP * qsat(k)
    enddo

    ! make density & pressure profile in moist condition
    call HYDROSTATIC_buildrho( KAG, KSG, KEG, &
                               pott(:), qv(:), qc(:),              & ! [IN]
                               pres_sfc, pott_sfc, qv_sfc, qc_sfc, & ! [IN]
                               CZG(:), FZG(:),                       & ! [IN]
                               dens(:), temp(:), pres(:),          & ! [OUT]
                               temp_sfc                            ) ! [OUT]

    ATMOS_REFSTATE1D_pres(:) = pres(:)
    ATMOS_REFSTATE1D_temp(:) = temp(:)
    ATMOS_REFSTATE1D_dens(:) = dens(:)
    ATMOS_REFSTATE1D_pott(:) = pott(:)
    ATMOS_REFSTATE1D_qv  (:) = qv(:)

    call ATMOS_REFSTATE_calc3D( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                CZG(:), FZG(:), REAL_CZG(:,:,:), REAL_FZG(:,:,:), REAL_PHIG(:,:,:) )

    return
  end subroutine ATMOS_REFSTATE_generate_isa

  !-----------------------------------------------------------------------------
  !> Generate reference state profile (Uniform Potential Temperature)
  subroutine ATMOS_REFSTATE_generate_uniform( &
       KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
       CZG, FZG, REAL_CZG, REAL_FZG, REAL_PHIG )
    use scale_const, only: &
       EPSvap => CONST_EPSvap, &
       Pstd   => CONST_Pstd
    use scale_atmos_hydrostatic, only: &
       HYDROSTATIC_buildrho => ATMOS_HYDROSTATIC_buildrho
    use scale_atmos_saturation, only: &
       SATURATION_psat_all => ATMOS_SATURATION_psat_all, &
       SATURATION_dens2qsat_all => ATMOS_SATURATION_dens2qsat_all
    implicit none
    integer, intent(in) :: KAG, KSG, KEG
    integer, intent(in) :: IAL, ISL, IEL
    integer, intent(in) :: JAL, JSL, JEL

    real(RP), intent(in) :: CZG      (  KAG)
    real(RP), intent(in) :: FZG      (0:KAG)
    real(RP), intent(in) :: REAL_CZG (  KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_FZG (0:KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_PHIG(  KAG,IAL,JAL)

    real(RP) :: temp(KAG)
    real(RP) :: pres(KAG)
    real(RP) :: dens(KAG)
    real(RP) :: pott(KAG)
    real(RP) :: qv  (KAG)
    real(RP) :: qc  (KAG)

    real(RP) :: temp_sfc
    real(RP) :: pres_sfc
    real(RP) :: pott_sfc
    real(RP) :: qv_sfc
    real(RP) :: qc_sfc

    real(RP) :: qsat(KAG)
    real(RP) :: psat_sfc

    integer  :: k
    !---------------------------------------------------------------------------

    pres_sfc = Pstd
    pott_sfc = ATMOS_REFSTATE_TEMP_SFC
    qv_sfc   = 0.0_RP
    qc_sfc   = 0.0_RP

    do k = 1, KAG
       pott(k) = ATMOS_REFSTATE_POTT_UNIFORM
       qv  (k) = 0.0_RP
       qc  (k) = 0.0_RP
    enddo

    ! make density & pressure profile in dry condition
    call HYDROSTATIC_buildrho( KAG, KSG, KEG, &
                               pott(:), qv(:), qc(:),              & ! [IN]
                               pres_sfc, pott_sfc, qv_sfc, qc_sfc, & ! [IN]
                               CZG(:), FZG(:),                       & ! [IN]
                               dens(:), temp(:), pres(:),          & ! [OUT]
                               temp_sfc                            ) ! [OUT]

    ! calc QV from RH
    call SATURATION_psat_all( temp_sfc, psat_sfc )
    call SATURATION_dens2qsat_all( KAG, KSG, KEG, &
                                   temp(:), dens(:), & ! [IN]
                                   qsat(:)           ) ! [OUT]

    psat_sfc = ATMOS_REFSTATE_RH * 1.E-2_RP * psat_sfc ! rh * e
    qv_sfc = EPSvap * psat_sfc / ( pres_sfc - (1.0_RP - EPSvap) * psat_sfc )
    do k = KSG, KEG
       qv(k) = ATMOS_REFSTATE_RH * 1.E-2_RP * qsat(k)
    enddo

    ! make density & pressure profile in moist condition
    call HYDROSTATIC_buildrho( KAG, KSG, KEG, &
                               pott(:), qv(:), qc(:),              & ! [IN]
                               pres_sfc, pott_sfc, qv_sfc, qc_sfc, & ! [IN]
                               CZG(:), FZG(:),                       & ! [IN]
                               dens(:), temp(:), pres(:),          & ! [OUT]
                               temp_sfc                            ) ! [OUT]

    ATMOS_REFSTATE1D_pres(:) = pres(:)
    ATMOS_REFSTATE1D_temp(:) = temp(:)
    ATMOS_REFSTATE1D_dens(:) = dens(:)
    ATMOS_REFSTATE1D_pott(:) = pott(:)
    ATMOS_REFSTATE1D_qv  (:) = qv(:)

    call ATMOS_REFSTATE_calc3D( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                CZG(:), FZG(:), REAL_CZG(:,:,:), REAL_FZG(:,:,:), REAL_PHIG(:,:,:) )

    return
  end subroutine ATMOS_REFSTATE_generate_uniform

  !-----------------------------------------------------------------------------
  !> Generate reference state profile (None reference state)
  subroutine ATMOS_REFSTATE_generate_zero( KA, IA, JA, KAG )
    implicit none
    integer, intent(in) :: KA, IA, JA, KAG

    integer :: k, i, j
    !---------------------------------------------------------------------------

    do k = 1, KAG
       ATMOS_REFSTATE1D_pres(k) = 0.0_RP
       ATMOS_REFSTATE1D_temp(k) = 0.0_RP
       ATMOS_REFSTATE1D_dens(k) = 0.0_RP
       ATMOS_REFSTATE1D_pott(k) = 0.0_RP
       ATMOS_REFSTATE1D_qv  (k) = 0.0_RP
    end do

    do j = 1, JA
    do i = 1, IA
    do k = 1, KA
       ATMOS_REFSTATE_dens(k,i,j) = 0.0_RP
       ATMOS_REFSTATE_temp(k,i,j) = 0.0_RP
       ATMOS_REFSTATE_pres(k,i,j) = 0.0_RP
       ATMOS_REFSTATE_pott(k,i,j) = 0.0_RP
       ATMOS_REFSTATE_qv  (k,i,j) = 0.0_RP
    enddo
    enddo
    enddo

    return
  end subroutine ATMOS_REFSTATE_generate_zero

  !-----------------------------------------------------------------------------
  !> Update reference state profile (Horizontal average)
  subroutine ATMOS_REFSTATE_update( &
       KA, KS, KE, IA, IS, IE, ISB, IEB, JA, JS, JE, JSB, JEB, &
       DENS, POTT, TEMP, PRES, QV,                          &
       CZ, FZ, FDZ, RCDZ, REAL_CZ, REAL_FZ, REAL_PHI, AREA, &
       nowsec,                                              &
       force                                                )
    use scale_statistics, only: &
       STATISTICS_horizontal_mean
    use scale_interp_vert, only: &
       INTERP_VERT_xi2z
    use scale_atmos_grid_cartesC_gconv, only: &
       GCONV_3Dto2Dtopology
    implicit none

    integer,  intent(in) :: KA, KS, KE
    integer,  intent(in) :: IA, IS, IE, ISB, IEB
    integer,  intent(in) :: JA, JS, JE, JSB, JEB
    real(RP), intent(in) :: DENS    (KA,IA,JA)
    real(RP), intent(in) :: POTT    (KA,IA,JA)
    real(RP), intent(in) :: TEMP    (KA,IA,JA)
    real(RP), intent(in) :: PRES    (KA,IA,JA)
    real(RP), intent(in) :: QV      (KA,IA,JA)
    real(RP), intent(in) :: CZ      (  KA)
    real(RP), intent(in) :: FZ      (0:KA)
    real(RP), intent(in) :: FDZ     (  KA-1)
    real(RP), intent(in) :: RCDZ    (  KA)
    real(RP), intent(in) :: REAL_CZ (  KA,IA,JA)
    real(RP), intent(in) :: REAL_FZ (0:KA,IA,JA)
    real(RP), intent(in) :: REAL_PHI(  KA,IA,JA)
    real(RP), intent(in) :: AREA    (     IA,JA)
    real(DP), intent(in) :: nowsec
    logical, intent(in), optional :: force

    real(RP) :: work(KAG,IAL,JAL)
    logical  :: force_

    real(RP) :: area2(IAL,JAL)
    real(RP) :: RCDZG(KAG)
    real(RP) :: work2(KAG,IAL,JAL)

    integer  :: k, kk
    !---------------------------------------------------------------------------

    if ( present(force) ) then
       force_ = force
    else
       force_ = .false.
    end if

    if ( ATMOS_REFSTATE_IN_BASENAME /= '' ) then
       return
    endif

    if ( force_ .or. ( nowsec - last_updated >= ATMOS_REFSTATE_UPDATE_DT ) ) then
       LOG_INFO("ATMOS_REFSTATE_update",*) 'update reference state'

       RCDZG(:) = 1.0_RP / CDZG(:)
       area2(:,:) = area(Offset_i+1:Offset_i+IAL, Offset_j+1:Offset_j+JAL)

       call GCONV_3Dto2Dtopology( TEMP, 1, work2 )

       call INTERP_VERT_xi2z( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                              CZG(:), REAL_CZG(:,:,:), work2(:,:,:),       & ! [IN]
                              work(:,:,:)                                  ) ! [OUT]
       call STATISTICS_horizontal_mean( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                        work(:,:,:), area2(:,:), & ! [IN]
                                        ATMOS_REFSTATE1D_temp(:) ) ! [IN]

       call GCONV_3Dto2Dtopology( PRES, 1, work2 )

       call INTERP_VERT_xi2z( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                              CZG(:), REAL_CZG(:,:,:), work2(:,:,:),       & ! [IN]
                              work(:,:,:)                                  ) ! [OUT]
       call STATISTICS_horizontal_mean( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                        work(:,:,:), area2(:,:), & ! [IN]
                                        ATMOS_REFSTATE1D_pres(:) ) ! [OUT]

       call GCONV_3Dto2Dtopology( DENS, 1, work2 )

       call INTERP_VERT_xi2z( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                              CZG(:), REAL_CZG(:,:,:), work2(:,:,:),       & ! [IN]
                              work(:,:,:)                                  ) ! [OUT]

       call STATISTICS_horizontal_mean( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                        work(:,:,:), area2(:,:), & ! [IN]
                                        ATMOS_REFSTATE1D_dens(:) ) ! [OUT]

       call GCONV_3Dto2Dtopology( POTT, 1, work2 )

       call INTERP_VERT_xi2z( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                              CZG(:), REAL_CZG(:,:,:), work2(:,:,:),       & ! [IN]
                              work(:,:,:)                                  ) ! [OUT]

       call STATISTICS_horizontal_mean( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                        work(:,:,:), area2(:,:), & ! [IN]
                                        ATMOS_REFSTATE1D_pott(:) ) ! [OUT]

       call GCONV_3Dto2Dtopology( QV, 1, work2 )

       call INTERP_VERT_xi2z( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                              CZG(:), REAL_CZG(:,:,:), work2(:,:,:),       & ! [IN]
                              work(:,:,:)                                  ) ! [OUT]

       call STATISTICS_horizontal_mean( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                        work(:,:,:), area2(:,:), & ! [IN]
                                        ATMOS_REFSTATE1D_qv(:)   ) ! [OUT]

       do k = KEG-1, KSG, -1 ! fill undefined value
          if( ATMOS_REFSTATE1D_dens(k) <= 0.0_RP ) ATMOS_REFSTATE1D_dens(k) = ATMOS_REFSTATE1D_dens(k+1)
          if( ATMOS_REFSTATE1D_temp(k) <= 0.0_RP ) ATMOS_REFSTATE1D_temp(k) = ATMOS_REFSTATE1D_temp(k+1)
          if( ATMOS_REFSTATE1D_pres(k) <= 0.0_RP ) ATMOS_REFSTATE1D_pres(k) = ATMOS_REFSTATE1D_pres(k+1)
          if( ATMOS_REFSTATE1D_pott(k) <= 0.0_RP ) ATMOS_REFSTATE1D_pott(k) = ATMOS_REFSTATE1D_pott(k+1)
          if( ATMOS_REFSTATE1D_qv  (k) <= 0.0_RP ) ATMOS_REFSTATE1D_qv  (k) = ATMOS_REFSTATE1D_qv  (k+1)
       enddo

       call ATMOS_REFSTATE_smoothing( KAG, KSG, KEG, FDZG(:), RCDZG(:), ATMOS_REFSTATE1D_pott(:) )
       call ATMOS_REFSTATE_smoothing( KAG, KSG, KEG, FDZG(:), RCDZG(:), ATMOS_REFSTATE1D_qv(:) )

       call ATMOS_REFSTATE_calc3D( KAG, KSG, KEG, IAL, ISLB, IELB, JAL, JSLB, JELB, &
                                   CZG(:), FZG(:), REAL_CZG(:,:,:), REAL_FZG(:,:,:), REAL_PHIG(:,:,:) )

       last_updated = nowsec


       LOG_NEWLINE
       LOG_INFO("ATMOS_REFSTATE_update",*) 'Generated reference state of atmosphere:'
       LOG_INFO_CONT(*) '============================================================================='
       LOG_INFO_CONT(*) '   z*-coord.:    pressure: temperature:     density:   pot.temp.: water vapor'
       do k = KS, KE
          kk = k-KS+KS_inG
          LOG_INFO_CONT('(6F13.5)')   CZG(kk),                    &
                                                    ATMOS_REFSTATE1D_pres(kk), &
                                                    ATMOS_REFSTATE1D_temp(kk), &
                                                    ATMOS_REFSTATE1D_dens(kk), &
                                                    ATMOS_REFSTATE1D_pott(kk), &
                                                    ATMOS_REFSTATE1D_qv  (kk)
       enddo
       LOG_INFO_CONT(*) '============================================================================='

       ! output reference profile
       call ATMOS_REFSTATE_write

    endif

    return
  end subroutine ATMOS_REFSTATE_update

  !-----------------------------------------------------------------------------
  !> apply 1D reference to 3D (terrain-following) with re-calc hydrostatic balance
  subroutine ATMOS_REFSTATE_calc3D( &
       KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
       CZG, FZG, REAL_CZG, REAL_FZG, REAL_PHIG )
    use scale_const, only: &
       UNDEF => CONST_UNDEF, &
       Rdry  => CONST_Rdry,  &
       CPdry => CONST_CPdry, &
       P00   => CONST_PRE00
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait
    use scale_interp_vert, only: &
       INTERP_VERT_z2xi
    use scale_atmos_hydrostatic, only: &
       HYDROSTATIC_buildrho_atmos     => ATMOS_HYDROSTATIC_buildrho_atmos,     &
       HYDROSTATIC_buildrho_atmos_rev => ATMOS_HYDROSTATIC_buildrho_atmos_rev
    use scale_atmos_grid_cartesC_gconv, only: &
       GCONV_2Dto3Dtopology
    implicit none
    integer, intent(in) :: KAG, KSG, KEG
    integer, intent(in) :: IAL, ISL, IEL
    integer, intent(in) :: JAL, JSL, JEL

    real(RP), intent(in) :: CZG      (  KAG)
    real(RP), intent(in) :: FZG      (0:KAG)
    real(RP), intent(in) :: REAL_CZG (  KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_FZG (0:KAG,IAL,JAL)
    real(RP), intent(in) :: REAL_PHIG(  KAG,IAL,JAL)

    real(RP) :: dens(KAG,IAL,JAL)
    real(RP) :: temp(KAG,IAL,JAL)
    real(RP) :: pres(KAG,IAL,JAL)
    real(RP) :: pott(KAG,IAL,JAL)
    real(RP) :: qv  (KAG,IAL,JAL)
    real(RP) :: qc  (KAG,IAL,JAL)
    real(RP) :: dz  (KAG,IAL,JAL)

    real(RP) :: dens_toa_1D
    real(RP) :: temp_toa_1D
    real(RP) :: pres_toa_1D
    real(RP) :: qc_1D
    real(RP) :: dz_1D

    real(RP) :: work(KAG,IAL,JAL)
    real(RP) :: RovCP

    integer  :: k, i, j
    !---------------------------------------------------------------------------

    RovCP = Rdry / CPdry

    !--- potential temperature
    do j = JSL, JEL
    do i = ISL, IEL
       work(:,i,j) = ATMOS_REFSTATE1D_pott(:)
    enddo
    enddo

    call INTERP_VERT_z2xi( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, & ! [IN]
                           REAL_CZG(:,:,:), CZG(:), & ! [IN]
                           work(:,:,:),             & ! [IN]
                           pott(:,:,:)              ) ! [OUT]

    !--- water vapor
    do j = JSL, JEL
    do i = ISL, IEL
       work(:,i,j) = ATMOS_REFSTATE1D_qv(:)
    enddo
    enddo

    call INTERP_VERT_z2xi( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, & ! [IN]
                           REAL_CZG(:,:,:), CZG(:), & ! [IN]
                           work(:,:,:),             & ! [IN]
                           qv(:,:,:)                ) ! [OUT]

    !--- build up density to TOA (1D)
    qc_1D = 0.0_RP
    dz_1D = FZG(KEG) - CZG(KEG)

    call HYDROSTATIC_buildrho_atmos( ATMOS_REFSTATE1D_pott(KEG), & ! [IN]
                                     ATMOS_REFSTATE1D_qv  (KEG), & ! [IN]
                                     qc_1D,                      & ! [IN]
                                     ATMOS_REFSTATE1D_dens(KEG), & ! [IN]
                                     ATMOS_REFSTATE1D_pott(KEG), & ! [IN]
                                     ATMOS_REFSTATE1D_qv  (KEG), & ! [IN]
                                     qc_1D,                      & ! [IN]
                                     dz_1D,                      & ! [IN]
                                     KEG+1,                      & ! [IN]
                                     dens_toa_1D,                & ! [OUT]
                                     temp_toa_1D,                & ! [OUT]
                                     pres_toa_1D                 ) ! [OUT]

    ! build down density from TOA (3D)
    do j = JSL, JEL
    do i = ISL, IEL
       dz(KSG-1,i,j) = REAL_CZG(KSG,i,j) - REAL_FZG(KSG-1,i,j) ! distance from surface to cell center
       do k = KSG, KEG-1
          dz(k,i,j) = REAL_CZG(k+1,i,j) - REAL_CZG(k,i,j) ! distance from cell center to cell center
       enddo
       dz(KEG,i,j) = REAL_FZG(KEG,i,j) - REAL_CZG(KEG,i,j) ! distance from cell center to TOA
    enddo
    enddo

    do j = JSL, JEL
    do i = ISL, IEL
       dens(KEG+1,i,j) = dens_toa_1D
       temp(KEG+1,i,j) = temp_toa_1D
       pres(KEG+1,i,j) = pres_toa_1D
       pott(KEG+1,i,j) = pott(KEG,i,j)
       qv  (KEG+1,i,j) = qv  (KEG,i,j)
    enddo
    enddo

    do j = JSL, JEL
    do i = ISL, IEL
       pott(KSG-1,i,j) = pott(KSG,i,j)
       qv  (KSG-1,i,j) = qv  (KSG,i,j)
    enddo
    enddo

    qc(:,:,:) = 0.0_RP

    call HYDROSTATIC_buildrho_atmos_rev( IAL, ISL, IEL, JAL, JSL, JEL, &
                                         pott(KEG,:,:), qv(KEG,:,:), qc(KEG,:,:),                        & ! [IN]
                                         dens(KEG+1,:,:), pott(KEG+1,:,:), qv(KEG+1,:,:), qc(KEG+1,:,:), & ! [IN]
                                         dz(KEG,:,:), KEG+1,                                             & ! [IN]
                                         dens(KEG  ,:,:), temp(KEG  ,:,:), pres(KEG  ,:,:)               ) ! [OUT]

    call HYDROSTATIC_buildrho_atmos_rev( KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
                                         pott(:,:,:), qv(:,:,:), qc(:,:,:), & ! [IN]
                                         dz  (:,:,:),                       & ! [IN]
                                         dens(:,:,:),                       & ! [INOUT]
                                         temp(:,:,:), pres(:,:,:)           ) ! [OUT]

    ! boundary condition
    do j = JSL, JEL
    do i = ISL, IEL

       temp(1:KSG-1, i,j)  = temp(KSG,i,j)
       temp(KEG+1:KAG,i,j) = temp_toa_1D

       qv  (1:KSG-1, i,j)  = qv  (KSG,i,j)
       qv  (KEG+1:KAG,i,j) = qv  (KEG,i,j)

       pres(1:KSG-2, i,j)  = UNDEF
       pres(KSG-1,   i,j)  = pres(KSG+1,i,j) &
                                        - dens(KSG  ,i,j) * ( REAL_PHIG(KSG-1,i,j) - REAL_PHIG(KSG+1,i,j) )
       pres(KEG+1,   i,j)  = pres(KEG-1,i,j) &
                                        - dens(KEG  ,i,j) * ( REAL_PHIG(KEG+1,i,j) - REAL_PHIG(KEG-1,i,j) )
       pres(KEG+2:KAG,i,j) = UNDEF

       dens(1:KSG-2, i,j)  = UNDEF
       dens(KSG-1,   i,j)  = pres(KSG-1,i,j) / ( temp(KSG-1,i,j) * Rdry )
       dens(KEG+1,   i,j)  = pres(KEG+1,i,j) / ( temp(KEG+1,i,j) * Rdry )
       dens(KEG+2:KAG,i,j) = UNDEF

       pott(1:KSG-2, i,j)  = UNDEF
       pott(KSG-1,   i,j)  = temp(KSG-1,i,j) * ( P00 / pres(KSG-1,i,j) )**RovCP
       pott(KEG+1,   i,j)  = temp(KEG+1,i,j) * ( P00 / pres(KEG+1,i,j) )**RovCP
       pott(KEG+2:KAG,i,j) = UNDEF
    enddo
    enddo

    call GCONV_2Dto3Dtopology( dens, 1, ATMOS_REFSTATE_dens, .true.)
    call GCONV_2Dto3Dtopology( temp, 1, ATMOS_REFSTATE_temp, .true.)
    call GCONV_2Dto3Dtopology( pres, 1, ATMOS_REFSTATE_pres, .true.)
    call GCONV_2Dto3Dtopology( pott, 1, ATMOS_REFSTATE_pott, .true.)
    call GCONV_2Dto3Dtopology( qv,   1, ATMOS_REFSTATE_qv,   .true.)

    ! during the run (an update, or an in-run resume) the dynamics keeps these arrays on the GPU, and
    ! COMM_vars8 exchanges the halos there: the new values go to the GPU first, and come back with the halos
    !$acc update device(ATMOS_REFSTATE_dens, ATMOS_REFSTATE_temp, ATMOS_REFSTATE_pres, ATMOS_REFSTATE_pott, &
    !$acc               ATMOS_REFSTATE_qv) if_present
    call COMM_vars8( ATMOS_REFSTATE_dens(:,:,:), 1 )
    call COMM_vars8( ATMOS_REFSTATE_temp(:,:,:), 2 )
    call COMM_vars8( ATMOS_REFSTATE_pres(:,:,:), 3 )
    call COMM_vars8( ATMOS_REFSTATE_pott(:,:,:), 4 )
    call COMM_vars8( ATMOS_REFSTATE_qv  (:,:,:), 5 )
    call COMM_wait ( ATMOS_REFSTATE_dens(:,:,:), 1, .false. )
    call COMM_wait ( ATMOS_REFSTATE_temp(:,:,:), 2, .false. )
    call COMM_wait ( ATMOS_REFSTATE_pres(:,:,:), 3, .false. )
    call COMM_wait ( ATMOS_REFSTATE_pott(:,:,:), 4, .false. )
    call COMM_wait ( ATMOS_REFSTATE_qv  (:,:,:), 5, .false. )
    !$acc wait
    !$acc update host(ATMOS_REFSTATE_dens, ATMOS_REFSTATE_temp, ATMOS_REFSTATE_pres, ATMOS_REFSTATE_pott, &
    !$acc             ATMOS_REFSTATE_qv) if_present

    return
  end subroutine ATMOS_REFSTATE_calc3D

  !-----------------------------------------------------------------------------
!OCL SERIAL
  subroutine ATMOS_REFSTATE_smoothing( &
       KA, KS, KE, &
       FDZ, RCDZ, &
       phi )
    use scale_const, only: &
       EPS => CONST_EPS
    implicit none
    integer, intent(in) :: KA, KS, KE

    real(RP), intent(in) :: FDZ (KA-1)
    real(RP), intent(in) :: RCDZ(KA)

    real(RP), intent(inout) :: phi(KA)

    real(RP) :: dev (KA)
    real(RP) :: correction(KA)
    real(RP) :: fact(KA)

    integer, parameter :: iter_max = 100
    real(RP) :: sig0, sig1, zerosw
    logical  :: updated
    integer  :: k, iter
    !---------------------------------------------------------------------------

    dev(KS) = 0.0_RP
    dev(KE) = 0.0_RP

    correction(KS-1:KS+1) = 0.0_RP
    correction(KE-1:KE+1) = 0.0_RP

    fact(KS-1:KS+1) = 0.0_RP
    fact(KE-1:KE+1) = 0.0_RP

    do iter = 1, iter_max
       updated = .false.

       do k = KS+1, KE-1
          dev(k) = phi(k) - ( FDZ(k-1)*phi(k+1) + FDZ(k)*phi(k-1) ) / ( FDZ(k) + FDZ(k-1) )
       enddo

       do k = KS+2, KE-2
          sig0 = dev(k) * dev(k-1)
          sig1 = dev(k) * dev(k+1)
          if ( sig0 < -EPS .and. sig1 < -EPS ) then
             correction(k) = dev(k) &
                     / ( 2.0_RP*RCDZ(k) + ( FDZ(k-1)*RCDZ(k+1) + FDZ(k)*RCDZ(k-1) ) / ( FDZ(k) + FDZ(k-1) ) )
             updated = .true.
          else
             correction(k) = 0.0_RP
          end if
       enddo

       sig1 = dev(KS+1) * dev(KS+2)
       if ( sig1 < -EPS ) then
          correction(KS+1) = dev(KS+1) &
                     / ( 2.0_RP*RCDZ(KS+1) + (FDZ(KS)*RCDZ(KS+2)+FDZ(KS+1)*RCDZ(KS))/(FDZ(KS+1)+FDZ(KS)) )
          updated = .true.
       else
          correction(KS+1) = 0.0_RP
       end if

       sig0 = dev(KE-1) * dev(KE-2)
       if ( sig0 < -EPS ) then
          correction(KE-1) = dev(KE-1) &
                     / ( 2.0_RP*RCDZ(KE-1) + (FDZ(KE-2)*RCDZ(KE)+FDZ(KE-1)*RCDZ(KE-2))/(FDZ(KE-1)+FDZ(KE-2)) )
          updated = .true.
       else
          correction(KE-1) = 0.0_RP
       end if

       if ( .NOT. updated ) exit

       do k = KS+1, KE-1
          zerosw = 0.5_RP - sign( 0.5_RP, abs(correction(k))-EPS ) ! if correction(k) == 0 then fact(k) = 0.0
          fact(k) = correction(k) / ( correction(k) - correction(k+1) - correction(k-1) + zerosw )
       enddo

       do k = KS, KE
          phi(k) = phi(k) + ( correction(k+1) * fact(k+1)          &
                            - correction(k  ) * fact(k  ) * 2.0_RP &
                            + correction(k-1) * fact(k-1)          ) * RCDZ(k)
       enddo

       if ( iter == iter_max ) then
          LOG_INFO("ATMOS_REFSTATE_smoothing",*) "iteration not converged!", phi
       endif
    enddo

    return
  end subroutine ATMOS_REFSTATE_smoothing

end module scale_atmos_refstate
