!-------------------------------------------------------------------------------
!> module atmosphere / grid / cartesC
!!
!! @par Description
!!          Atmospheric grid module for the cartesianC coordinate
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module scale_atmos_grid_cartesC
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_GRID_CARTESC_setup
  public :: ATMOS_GRID_CARTESC_allocate
  public :: ATMOS_GRID_CARTESC_generate
  public :: ATMOS_GRID_CARTESC_finalize

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  character(len=7), public, parameter :: ATMOS_GRID_CARTESC_NAME = 'cartesC'

  real(RP), public              :: DZ, DX, DY

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CZ   (:) !< center coordinate [m]: z, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FZ   (:) !< face   coordinate [m]: z, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDZ  (:) !< z-length of control volume [m]
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDZ  (:) !< z-length of grid(i+1) to grid(i) [m]
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RCDZ (:) !< reciprocal of center-dz
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RFDZ (:) !< reciprocal of face-dz
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFZ (:) !< center buffer factor (0-1): z
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFZ (:) !< face   buffer factor (0-1): z

  ! land
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_LCZ  (:) !< center coordinate [m]: z, local land
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_LFZ (:)  !< face   coordinate [m]: z, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_LCDZ(:)  !< z-length of control volume [m]

  ! horizontal
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CX   (:) !< center coordinate [m]: x, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CY   (:) !< center coordinate [m]: y, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FX   (:) !< face   coordinate [m]: x, local
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FY   (:) !< face   coordinate [m]: y, local

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDX  (:) !< x-length of control volume [m]
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDY  (:) !< y-length of control volume [m]
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDX  (:) !< x-length of grid(i+1) to grid(i) [m]
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDY  (:) !< y-length of grid(j+1) to grid(j) [m]

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RCDX (:) !< reciprocal of center-dx
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RCDY (:) !< reciprocal of center-dy
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RFDX (:) !< reciprocal of face-dx
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_RFDY (:) !< reciprocal of face-dy

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFX (:) !< center buffer factor (0-1): x
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFY (:) !< center buffer factor (0-1): y
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFX (:) !< face   buffer factor (0-1): x
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFY (:) !< face   buffer factor (0-1): y

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CZG  (:) !< center coordinate [m]: z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CXG  (:) !< center coordinate [m]: x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CYG  (:) !< center coordinate [m]: y, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FZG  (:) !< face   coordinate [m]: z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FXG  (:) !< face   coordinate [m]: x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FYG  (:) !< face   coordinate [m]: y, global

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDZG (:) !< center coordinate [m]: z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDXG (:) !< center coordinate [m]: x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CDYG (:) !< center coordinate [m]: y, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDZG (:) !< center coordinate [m]: z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDXG (:) !< center coordinate [m]: x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FDYG (:) !< center coordinate [m]: y, global

  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFZG(:) !< center buffer factor (0-1): z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFXG(:) !< center buffer factor (0-1): x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_CBFYG(:) !< center buffer factor (0-1): y, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFZG(:) !< face   buffer factor (0-1): z, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFXG(:) !< face   buffer factor (0-1): x, global
  real(RP), public, allocatable :: ATMOS_GRID_CARTESC_FBFYG(:) !< face   buffer factor (0-1): y, global

  real(RP), public              :: ATMOS_GRID_CARTESC_DOMAIN_CENTER_X !< center position of global domain [m]: x
  real(RP), public              :: ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y !< center position of global domain [m]: y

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
  subroutine ATMOS_GRID_CARTESC_setup( &
       basename, &
       aggregate )
    use scale_prc, only: &
       PRC_abort
    use scale_file, only: &
       FILE_AGGREGATE
    implicit none
    character(len=*), intent(in), optional :: basename
    logical,          intent(in), optional :: aggregate

    character(len=H_LONG) :: ATMOS_GRID_CARTESC_IN_BASENAME  = ''
    logical               :: ATMOS_GRID_CARTESC_IN_AGGREGATE

    real(RP)              :: OFFSET_X     = 0.0_RP
    real(RP)              :: OFFSET_Y     = 0.0_RP

    real(RP)              :: BUFFER_DZ  =  0.0_RP !< thickness of buffer region [m]: z
    real(RP)              :: BUFFER_DX  =  0.0_RP !< thickness of buffer region [m]: x
    real(RP)              :: BUFFER_DY  =  0.0_RP !< thickness of buffer region [m]: y
    real(RP)              :: BUFFFACT   =  1.0_RP !< default strech factor for dx/dy/dz of buffer region
    real(RP)              :: BUFFFACT_Z = -1.0_RP !< strech factor for dz of buffer region
    real(RP)              :: BUFFFACT_X = -1.0_RP !< strech factor for dx of buffer region
    real(RP)              :: BUFFFACT_Y = -1.0_RP !< strech factor for dy of buffer region

    integer               :: BUFFER_NZ = -1    !< thickness of buffer region by number of grids: z
    integer               :: BUFFER_NX = -1    !< thickness of buffer region by number of grids: x
    integer               :: BUFFER_NY = -1    !< thickness of buffer region by number of grids: y

    integer,    parameter :: FZ_MAX = 300 !< limit of index size for user defined z
    real(RP)              :: FZG(FZ_MAX)  !< user defined center coordinate [m]: z, local=global

    namelist / PARAM_ATMOS_GRID_CARTESC / &
       ATMOS_GRID_CARTESC_IN_BASENAME,  &
       ATMOS_GRID_CARTESC_IN_AGGREGATE, &
       DZ,         &
       DX,         &
       DY,         &
       BUFFER_DZ,  &
       BUFFER_DX,  &
       BUFFER_DY,  &
       BUFFER_NZ,  &
       BUFFER_NX,  &
       BUFFER_NY,  &
       BUFFFACT,   &
       BUFFFACT_Z, &
       BUFFFACT_X, &
       BUFFFACT_Y, &
       FZG,        &
       OFFSET_X, &
       OFFSET_Y

    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_setup",*) 'Setup'

    if ( KMAX < 1 ) then
       LOG_INFO("ATMOS_GRID_CARTESC_setup",*) 'Skip because KMAX < 1'
       return
    end if

    FZG(:) = -1.0_RP

    if ( present(basename)  ) ATMOS_GRID_CARTESC_IN_BASENAME = basename
    if ( present(aggregate) ) then
       ATMOS_GRID_CARTESC_IN_AGGREGATE = aggregate
    else
       ATMOS_GRID_CARTESC_IN_AGGREGATE = FILE_AGGREGATE
    end if

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_GRID_CARTESC,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_GRID_CARTESC_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_GRID_CARTESC_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_GRID_CARTESC. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_GRID_CARTESC)


    call ATMOS_GRID_CARTESC_allocate

    if ( ATMOS_GRID_CARTESC_IN_BASENAME /= '' ) then

       call ATMOS_GRID_CARTESC_read( ATMOS_GRID_CARTESC_IN_BASENAME, ATMOS_GRID_CARTESC_IN_AGGREGATE )

    else

       call ATMOS_GRID_CARTESC_generate( &
            DZ, DX, DY, FZG(:), FZ_MAX,        &
            OFFSET_X, OFFSET_Y,                &
            BUFFER_DZ, BUFFER_DX, BUFFER_DY,   &
            BUFFER_NZ, BUFFER_NX, BUFFER_NY,   &
            BUFFFACT,                          &
            BUFFFACT_Z, BUFFFACT_X, BUFFFACT_Y )

    end if

    call ATMOS_GRID_CARTESC_output_info

    ! device copies for the routines on the GPU (the grid does not change afterwards)
    !$acc enter data copyin(ATMOS_GRID_CARTESC_CZ, ATMOS_GRID_CARTESC_FZ, ATMOS_GRID_CARTESC_CDZ, &
    !$acc                   ATMOS_GRID_CARTESC_CDX, ATMOS_GRID_CARTESC_CDY, ATMOS_GRID_CARTESC_FDZ, &
    !$acc                   ATMOS_GRID_CARTESC_FDX, ATMOS_GRID_CARTESC_FDY, ATMOS_GRID_CARTESC_RCDZ, &
    !$acc                   ATMOS_GRID_CARTESC_RCDX, ATMOS_GRID_CARTESC_RCDY, ATMOS_GRID_CARTESC_RFDZ, &
    !$acc                   ATMOS_GRID_CARTESC_RFDX, ATMOS_GRID_CARTESC_RFDY, &
    !$acc                   ATMOS_GRID_CARTESC_CX, ATMOS_GRID_CARTESC_CY, ATMOS_GRID_CARTESC_FX, ATMOS_GRID_CARTESC_FY)

    return
  end subroutine ATMOS_GRID_CARTESC_setup

  subroutine ATMOS_GRID_CARTESC_finalize
    implicit none
    !---------------------------------------------------------------------------

    ! local domain
    deallocate( ATMOS_GRID_CARTESC_CZ )
    deallocate( ATMOS_GRID_CARTESC_CX )
    deallocate( ATMOS_GRID_CARTESC_CY )
    deallocate( ATMOS_GRID_CARTESC_FZ )
    deallocate( ATMOS_GRID_CARTESC_FX )
    deallocate( ATMOS_GRID_CARTESC_FY )

    deallocate( ATMOS_GRID_CARTESC_CDZ )
    deallocate( ATMOS_GRID_CARTESC_CDX )
    deallocate( ATMOS_GRID_CARTESC_CDY )
    deallocate( ATMOS_GRID_CARTESC_FDZ )
    deallocate( ATMOS_GRID_CARTESC_FDX )
    deallocate( ATMOS_GRID_CARTESC_FDY )

    deallocate( ATMOS_GRID_CARTESC_RCDZ )
    deallocate( ATMOS_GRID_CARTESC_RCDX )
    deallocate( ATMOS_GRID_CARTESC_RCDY )
    deallocate( ATMOS_GRID_CARTESC_RFDZ )
    deallocate( ATMOS_GRID_CARTESC_RFDX )
    deallocate( ATMOS_GRID_CARTESC_RFDY )

    deallocate( ATMOS_GRID_CARTESC_CBFZ )
    deallocate( ATMOS_GRID_CARTESC_CBFX )
    deallocate( ATMOS_GRID_CARTESC_CBFY )
    deallocate( ATMOS_GRID_CARTESC_FBFZ )
    deallocate( ATMOS_GRID_CARTESC_FBFX )
    deallocate( ATMOS_GRID_CARTESC_FBFY )

    ! global domain
    deallocate( ATMOS_GRID_CARTESC_CZG )
    deallocate( ATMOS_GRID_CARTESC_CXG )
    deallocate( ATMOS_GRID_CARTESC_CYG )
    deallocate( ATMOS_GRID_CARTESC_FZG )
    deallocate( ATMOS_GRID_CARTESC_FXG )
    deallocate( ATMOS_GRID_CARTESC_FYG )

    deallocate( ATMOS_GRID_CARTESC_CDZG )
    deallocate( ATMOS_GRID_CARTESC_CDXG )
    deallocate( ATMOS_GRID_CARTESC_CDYG )
    deallocate( ATMOS_GRID_CARTESC_FDZG )
    deallocate( ATMOS_GRID_CARTESC_FDXG )
    deallocate( ATMOS_GRID_CARTESC_FDYG )

    deallocate( ATMOS_GRID_CARTESC_CBFZG )
    deallocate( ATMOS_GRID_CARTESC_CBFXG )
    deallocate( ATMOS_GRID_CARTESC_CBFYG )
    deallocate( ATMOS_GRID_CARTESC_FBFZG )
    deallocate( ATMOS_GRID_CARTESC_FBFXG )
    deallocate( ATMOS_GRID_CARTESC_FBFYG )

    return
  end subroutine ATMOS_GRID_CARTESC_finalize

  !-----------------------------------------------------------------------------
  ! private
  !-----------------------------------------------------------------------------

  subroutine ATMOS_GRID_CARTESC_allocate
    implicit none
    !---------------------------------------------------------------------------

    ! local domain
    allocate( ATMOS_GRID_CARTESC_CZ  (  KA) )
    allocate( ATMOS_GRID_CARTESC_CX  (  IA) )
    allocate( ATMOS_GRID_CARTESC_CY  (  JA) )
    allocate( ATMOS_GRID_CARTESC_FZ  (0:KA) )
    allocate( ATMOS_GRID_CARTESC_FX  (0:IA) )
    allocate( ATMOS_GRID_CARTESC_FY  (0:JA) )

    allocate( ATMOS_GRID_CARTESC_CDZ (KA)   )
    allocate( ATMOS_GRID_CARTESC_CDX (IA)   )
    allocate( ATMOS_GRID_CARTESC_CDY (JA)   )
    allocate( ATMOS_GRID_CARTESC_FDZ (KA-1) )
    allocate( ATMOS_GRID_CARTESC_FDX (IA-1) )
    allocate( ATMOS_GRID_CARTESC_FDY (JA-1) )

    allocate( ATMOS_GRID_CARTESC_RCDZ(KA)   )
    allocate( ATMOS_GRID_CARTESC_RCDX(IA)   )
    allocate( ATMOS_GRID_CARTESC_RCDY(JA)   )
    allocate( ATMOS_GRID_CARTESC_RFDZ(KA-1) )
    allocate( ATMOS_GRID_CARTESC_RFDX(IA-1) )
    allocate( ATMOS_GRID_CARTESC_RFDY(JA-1) )

    allocate( ATMOS_GRID_CARTESC_CBFZ(  KA) )
    allocate( ATMOS_GRID_CARTESC_CBFX(  IA) )
    allocate( ATMOS_GRID_CARTESC_CBFY(  JA) )
    allocate( ATMOS_GRID_CARTESC_FBFZ(0:KA) )
    allocate( ATMOS_GRID_CARTESC_FBFX(0:IA) )
    allocate( ATMOS_GRID_CARTESC_FBFY(0:JA) )

    ! global domain
    allocate( ATMOS_GRID_CARTESC_CZG  (  KAG) )
    allocate( ATMOS_GRID_CARTESC_CXG  (  IAG) )
    allocate( ATMOS_GRID_CARTESC_CYG  (  JAG) )
    allocate( ATMOS_GRID_CARTESC_FZG  (0:KAG) )
    allocate( ATMOS_GRID_CARTESC_FXG  (0:IAG) )
    allocate( ATMOS_GRID_CARTESC_FYG  (0:JAG) )

    allocate( ATMOS_GRID_CARTESC_CDZG (KAG)   )
    allocate( ATMOS_GRID_CARTESC_CDXG (IAG)   )
    allocate( ATMOS_GRID_CARTESC_CDYG (JAG)   )
    allocate( ATMOS_GRID_CARTESC_FDZG (KAG-1) )
    allocate( ATMOS_GRID_CARTESC_FDXG (IAG-1) )
    allocate( ATMOS_GRID_CARTESC_FDYG (JAG-1) )

    allocate( ATMOS_GRID_CARTESC_CBFZG(  KAG) )
    allocate( ATMOS_GRID_CARTESC_CBFXG(  IAG) )
    allocate( ATMOS_GRID_CARTESC_CBFYG(  JAG) )
    allocate( ATMOS_GRID_CARTESC_FBFZG(0:KAG) )
    allocate( ATMOS_GRID_CARTESC_FBFXG(0:IAG) )
    allocate( ATMOS_GRID_CARTESC_FBFYG(0:JAG) )

    return
  end subroutine ATMOS_GRID_CARTESC_allocate

  !-----------------------------------------------------------------------------
  !> Read horizontal&vertical grid
  subroutine ATMOS_GRID_CARTESC_read( &
       basename, aggregate )
    use scale_file, only: &
       FILE_open_grid,     &
       FILE_zarr_inq_var,  &
       FILE_get_attribute, &
       FILE_read
    use scale_prc, only: &
       PRC_myrank, &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_2Drank
    implicit none

    character(len=*), intent(in) :: basename
    logical, intent(in), optional :: aggregate

    integer :: fid
    logical :: zarr
    integer :: i, j, ii, jj

    real(RP) :: FDZG(0:KAG), FDXG(0:IAG), FDYG(0:JAG)
    real(RP) :: FDX(0:IA), FDY(0:JA)
    !---------------------------------------------------------------------------


    call FILE_open_grid( basename, fid, zarr, rankid=PRC_myrank, aggregate=aggregate )

    if ( zarr ) then ! the grid of the whole domain: this process takes its part as ATMOS_GRID_CARTESC_generate
       call check_index( 'imaxg', IMAXG )
       call check_index( 'jmaxg', JMAXG )
       call check_index( 'kmaxg', KMAX  )
       call check_index( 'ihalo', IHALO )
       call check_index( 'jhalo', JHALO )
       call check_index( 'khalo', KHALO )
       call check_length( 'CZ',  KA  )
       call check_length( 'CXG', IAG )
       call check_length( 'CYG', JAG )

       call FILE_read( fid, 'CZ',   ATMOS_GRID_CARTESC_CZ  (:) )
       call FILE_read( fid, 'FZ',   ATMOS_GRID_CARTESC_FZ  (:) )
       call FILE_read( fid, 'CDZ',  ATMOS_GRID_CARTESC_CDZ (:) )
       call FILE_read( fid, 'FDZ',  ATMOS_GRID_CARTESC_FDZ (:) )
       call FILE_read( fid, 'CBFZ', ATMOS_GRID_CARTESC_CBFZ(:) )
       call FILE_read( fid, 'FBFZ', ATMOS_GRID_CARTESC_FBFZ(:) )
       ATMOS_GRID_CARTESC_RCDZ(:) = 1.0_RP / ATMOS_GRID_CARTESC_CDZ(:)
       ATMOS_GRID_CARTESC_RFDZ(:) = 1.0_RP / ATMOS_GRID_CARTESC_FDZ(:)
       call read_zg

       call FILE_read( fid, 'CXG',   ATMOS_GRID_CARTESC_CXG  (:) )
       call FILE_read( fid, 'CYG',   ATMOS_GRID_CARTESC_CYG  (:) )
       call FILE_read( fid, 'FXG',   ATMOS_GRID_CARTESC_FXG  (:) )
       call FILE_read( fid, 'FYG',   ATMOS_GRID_CARTESC_FYG  (:) )
       call FILE_read( fid, 'CDXG',  ATMOS_GRID_CARTESC_CDXG (:) )
       call FILE_read( fid, 'CDYG',  ATMOS_GRID_CARTESC_CDYG (:) )
       call FILE_read( fid, 'FDXG',                    FDXG  (:) )
       call FILE_read( fid, 'FDYG',                    FDYG  (:) )
       call FILE_read( fid, 'CBFXG', ATMOS_GRID_CARTESC_CBFXG(:) )
       call FILE_read( fid, 'CBFYG', ATMOS_GRID_CARTESC_CBFYG(:) )
       call FILE_read( fid, 'FBFXG', ATMOS_GRID_CARTESC_FBFXG(:) )
       call FILE_read( fid, 'FBFYG', ATMOS_GRID_CARTESC_FBFYG(:) )
       ATMOS_GRID_CARTESC_FDXG(:) = FDXG(1:IAG-1)
       ATMOS_GRID_CARTESC_FDYG(:) = FDYG(1:JAG-1)

       do i = 0, IA
          ii = i + PRC_2Drank(PRC_myrank,1) * IMAX
          ATMOS_GRID_CARTESC_FX  (i) = ATMOS_GRID_CARTESC_FXG  (ii)
          ATMOS_GRID_CARTESC_FBFX(i) = ATMOS_GRID_CARTESC_FBFXG(ii)
       enddo
       do i = 1, IA
          ii = i + PRC_2Drank(PRC_myrank,1) * IMAX
          ATMOS_GRID_CARTESC_CX  (i) = ATMOS_GRID_CARTESC_CXG  (ii)
          ATMOS_GRID_CARTESC_CBFX(i) = ATMOS_GRID_CARTESC_CBFXG(ii)
          ATMOS_GRID_CARTESC_CDX (i) = ATMOS_GRID_CARTESC_CDXG (ii)  ! the stored metrics (also of a REAL4 store)
          ATMOS_GRID_CARTESC_RCDX(i) = 1.0_RP / ATMOS_GRID_CARTESC_CDX(i)
       enddo
       do i = 1, IA-1
          ii = i + PRC_2Drank(PRC_myrank,1) * IMAX
          ATMOS_GRID_CARTESC_FDX (i) = FDXG(ii)
          ATMOS_GRID_CARTESC_RFDX(i) = 1.0_RP / ATMOS_GRID_CARTESC_FDX(i)
       enddo

       do j = 0, JA
          jj = j + PRC_2Drank(PRC_myrank,2) * JMAX
          ATMOS_GRID_CARTESC_FY  (j) = ATMOS_GRID_CARTESC_FYG  (jj)
          ATMOS_GRID_CARTESC_FBFY(j) = ATMOS_GRID_CARTESC_FBFYG(jj)
       enddo
       do j = 1, JA
          jj = j + PRC_2Drank(PRC_myrank,2) * JMAX
          ATMOS_GRID_CARTESC_CY  (j) = ATMOS_GRID_CARTESC_CYG  (jj)
          ATMOS_GRID_CARTESC_CBFY(j) = ATMOS_GRID_CARTESC_CBFYG(jj)
          ATMOS_GRID_CARTESC_CDY (j) = ATMOS_GRID_CARTESC_CDYG (jj)
          ATMOS_GRID_CARTESC_RCDY(j) = 1.0_RP / ATMOS_GRID_CARTESC_CDY(j)
       enddo
       do j = 1, JA-1
          jj = j + PRC_2Drank(PRC_myrank,2) * JMAX
          ATMOS_GRID_CARTESC_FDY (j) = FDYG(jj)
          ATMOS_GRID_CARTESC_RFDY(j) = 1.0_RP / ATMOS_GRID_CARTESC_FDY(j)
       enddo

       ATMOS_GRID_CARTESC_DOMAIN_CENTER_X = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(IHALO) + ATMOS_GRID_CARTESC_FXG(IAG-IHALO) )
       ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(JHALO) + ATMOS_GRID_CARTESC_FYG(JAG-JHALO) )

       return
    end if

    call FILE_read( fid, 'CZ', ATMOS_GRID_CARTESC_CZ(:) )
    call FILE_read( fid, 'CX', ATMOS_GRID_CARTESC_CX(:) )
    call FILE_read( fid, 'CY', ATMOS_GRID_CARTESC_CY(:) )

    call FILE_read( fid, 'FZ', ATMOS_GRID_CARTESC_FZ(:) )
    call FILE_read( fid, 'FX', ATMOS_GRID_CARTESC_FX(:) )
    call FILE_read( fid, 'FY', ATMOS_GRID_CARTESC_FY(:) )

    call FILE_read( fid, 'CDZ', ATMOS_GRID_CARTESC_CDZ(:) )
    call FILE_read( fid, 'CDX', ATMOS_GRID_CARTESC_CDX(:) )
    call FILE_read( fid, 'CDY', ATMOS_GRID_CARTESC_CDY(:) )

    call FILE_read( fid, 'FDZ', ATMOS_GRID_CARTESC_FDZ(:) )
    call FILE_read( fid, 'FDX',                    FDX(:) )
    call FILE_read( fid, 'FDY',                    FDY(:) )
    ATMOS_GRID_CARTESC_FDX(:) = FDX(1:IA-1)
    ATMOS_GRID_CARTESC_FDY(:) = FDY(1:JA-1)

    ATMOS_GRID_CARTESC_RCDZ(:) = 1.0_RP / ATMOS_GRID_CARTESC_CDZ(:)
    ATMOS_GRID_CARTESC_RCDX(:) = 1.0_RP / ATMOS_GRID_CARTESC_CDX(:)
    ATMOS_GRID_CARTESC_RCDY(:) = 1.0_RP / ATMOS_GRID_CARTESC_CDY(:)
    ATMOS_GRID_CARTESC_RFDZ(:) = 1.0_RP / ATMOS_GRID_CARTESC_FDZ(:)
    ATMOS_GRID_CARTESC_RFDX(:) = 1.0_RP / ATMOS_GRID_CARTESC_FDX(:)
    ATMOS_GRID_CARTESC_RFDY(:) = 1.0_RP / ATMOS_GRID_CARTESC_FDY(:)

    call FILE_read( fid, 'CBFZ', ATMOS_GRID_CARTESC_CBFZ(:) )
    call FILE_read( fid, 'CBFX', ATMOS_GRID_CARTESC_CBFX(:) )
    call FILE_read( fid, 'CBFY', ATMOS_GRID_CARTESC_CBFY(:) )
    call FILE_read( fid, 'FBFZ', ATMOS_GRID_CARTESC_FBFZ(:) )
    call FILE_read( fid, 'FBFX', ATMOS_GRID_CARTESC_FBFX(:) )
    call FILE_read( fid, 'FBFY', ATMOS_GRID_CARTESC_FBFY(:) )

    call FILE_read( fid, 'CXG', ATMOS_GRID_CARTESC_CXG(:) )
    call FILE_read( fid, 'CYG', ATMOS_GRID_CARTESC_CYG(:) )
    call FILE_read( fid, 'FXG', ATMOS_GRID_CARTESC_FXG(:) )
    call FILE_read( fid, 'FYG', ATMOS_GRID_CARTESC_FYG(:) )

    call FILE_read( fid, 'CDXG', ATMOS_GRID_CARTESC_CDXG(:) )
    call FILE_read( fid, 'CDYG', ATMOS_GRID_CARTESC_CDYG(:) )
    call FILE_read( fid, 'FDXG',                    FDXG(:) )
    call FILE_read( fid, 'FDYG',                    FDYG(:) )
    ATMOS_GRID_CARTESC_FDXG(:) = FDXG(1:IAG-1)
    ATMOS_GRID_CARTESC_FDYG(:) = FDYG(1:JAG-1)
    call FILE_read( fid, 'CBFXG', ATMOS_GRID_CARTESC_CBFXG(:) )
    call FILE_read( fid, 'CBFYG', ATMOS_GRID_CARTESC_CBFYG(:) )
    call FILE_read( fid, 'FBFXG', ATMOS_GRID_CARTESC_FBFXG(:) )
    call FILE_read( fid, 'FBFYG', ATMOS_GRID_CARTESC_FBFYG(:) )
    call read_zg ! the global vertical grid, used by the real grid and the reference state

    ATMOS_GRID_CARTESC_DOMAIN_CENTER_X = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(IHALO) + ATMOS_GRID_CARTESC_FXG(IAG-IHALO) )
    ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(JHALO) + ATMOS_GRID_CARTESC_FYG(JAG-JHALO) )

    return

  contains

    subroutine read_zg
      call FILE_read( fid, 'CZG',   ATMOS_GRID_CARTESC_CZG  (:) )
      call FILE_read( fid, 'FZG',   ATMOS_GRID_CARTESC_FZG  (:) )
      call FILE_read( fid, 'CDZG',  ATMOS_GRID_CARTESC_CDZG (:) )
      call FILE_read( fid, 'FDZG',                    FDZG  (:) )
      call FILE_read( fid, 'CBFZG', ATMOS_GRID_CARTESC_CBFZG(:) )
      call FILE_read( fid, 'FBFZG', ATMOS_GRID_CARTESC_FBFZG(:) )
      ATMOS_GRID_CARTESC_FDZG(:) = FDZG(1:KAG-1)
    end subroutine read_zg

    subroutine check_index( name, n )  ! the interior and halo sizes of the grid in the store
      character(len=*), intent(in) :: name
      integer,          intent(in) :: n
      integer :: buf(1)
      logical :: existed
      call FILE_get_attribute( fid, 'global', 'scale_atmos_grid_cartesC_index_'//name, buf, existed=existed )
      if ( .not. existed .or. buf(1) /= n ) then
         LOG_ERROR("ATMOS_GRID_CARTESC_read",*) 'the grid of the store ', trim(basename), '.zarr is not the grid of this run: ', &
                                                name, ' ', buf(1), ', this run ', n
         call PRC_abort
      end if
    end subroutine check_index

    subroutine check_length( name, n )
      character(len=*), intent(in) :: name
      integer,          intent(in) :: n
      integer :: dtype, ndims, shape(1)
      logical :: found
      call FILE_zarr_inq_var( fid, name, dtype, ndims, shape, found )
      if ( .not. found .or. ndims /= 1 .or. shape(1) /= n ) then
         LOG_ERROR("ATMOS_GRID_CARTESC_read",*) 'the grid of the store ', trim(basename), '.zarr is not the grid of this run: ', &
                                                trim(name), ' has ', shape(1), ' points, this run ', n
         call PRC_abort
      end if
    end subroutine check_length

  end subroutine ATMOS_GRID_CARTESC_read

  !-----------------------------------------------------------------------------
  !> Generate horizontal&vertical grid
  subroutine ATMOS_GRID_CARTESC_generate( &
       DZ, DX, DY, FZG, FZ_MAX,           &
       OFFSET_X, OFFSET_Y,                &
       BUFFER_DZ, BUFFER_DX, BUFFER_DY,   &
       BUFFER_NZ, BUFFER_NX, BUFFER_NY,   &
       BUFFFACT,                          &
       BUFFFACT_Z, BUFFFACT_X, BUFFFACT_Y )
    use scale_prc, only: &
       PRC_abort, &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_2Drank,  &
       PRC_NUM_X,   &
       PRC_NUM_Y
    implicit none
    real(RP), intent(in) :: DZ, DX, DY
    real(RP), intent(in), optional :: FZG(:)
    integer,  intent(in), optional :: FZ_MAX
    real(RP), intent(in), optional :: OFFSET_X, OFFSET_Y
    real(RP), intent(in), optional :: BUFFER_DZ, BUFFER_DX, BUFFER_DY
    integer,  intent(in), optional :: BUFFER_NZ, BUFFER_NX, BUFFER_NY
    real(RP), intent(in), optional :: BUFFFACT
    real(RP), intent(in), optional :: BUFFFACT_Z, BUFFFACT_X, BUFFFACT_Y

    real(RP), allocatable :: buffz(:), buffx(:), buffy(:)
    real(RP)              :: bufftotz, bufftotx, bufftoty
    real(RP)              :: fact

    integer :: kbuff, ibuff, jbuff
    integer :: kmain, imain, jmain

    real(RP) :: dz_tmp

    logical :: use_user_input

    integer :: k, i, j, ii, jj, kk
    !---------------------------------------------------------------------------

    !##### coordinate in global domain #####

    allocate( buffx(0:IAG) )
    allocate( buffy(0:JAG) )


    ! X-direction
    ! calculate buffer grid size

    fact = -1.0_RP
    if ( present(BUFFFACT_X) ) fact = BUFFFACT_X
    if ( fact < 0.0_RP .and. present(BUFFFACT) ) fact = BUFFFACT
    if ( fact < 0.0_RP ) fact = 1.0_RP

    buffx(0) = DX
    bufftotx = 0.0_RP
    ibuff = -1
    if ( present(BUFFER_NX) ) ibuff = BUFFER_NX
    if ( ibuff > 0 ) then
       if ( 2*ibuff > IMAXG ) then
          LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer grid size (', ibuff, &
                     'x2) must be smaller than global domain size (X). Use smaller BUFFER_NX!'
          call PRC_abort
       endif

       do i = 1, ibuff
          buffx(i) = buffx(i-1) * fact
          bufftotx = bufftotx + buffx(i)
       enddo
       imain = IMAXG - 2*ibuff
    else if ( present(BUFFER_DZ) ) then
       do i = 1, IAG
          if( bufftotx >= BUFFER_DX ) exit
          buffx(i) = buffx(i-1) * fact
          bufftotx = bufftotx + buffx(i)
       enddo
       ibuff = i - 1
       imain = IMAXG - 2*ibuff

       if ( imain < 0 ) then
          LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer length (', bufftotx, &
                     'x2[m]) must be smaller than global domain size (X). Use smaller BUFFER_DX!'
          call PRC_abort
       endif
    else
       ibuff = 0
       imain = IMAXG
    endif

    ! horizontal coordinate (global domain)
    if ( present(OFFSET_X) ) then
       ATMOS_GRID_CARTESC_FXG(IHALO) = OFFSET_X
    else
       ATMOS_GRID_CARTESC_FXG(IHALO) = 0.0_RP
    end if
    do i = IHALO-1, 0, -1
       ATMOS_GRID_CARTESC_FXG(i) = ATMOS_GRID_CARTESC_FXG(i+1) - buffx(ibuff)
    enddo

    do i = 1, IHALO
       ATMOS_GRID_CARTESC_CXG(i) = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(i)+ATMOS_GRID_CARTESC_FXG(i-1) )
    enddo

    if ( ibuff > 0 ) then
       do i = IHALO+1, IHALO+ibuff
          ATMOS_GRID_CARTESC_FXG(i) = ATMOS_GRID_CARTESC_FXG(i-1) + buffx(ibuff+IHALO+1-i)
          ATMOS_GRID_CARTESC_CXG(i) = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(i)+ATMOS_GRID_CARTESC_FXG(i-1) )
       enddo
    endif

    do i = IHALO+ibuff+1, IHALO+ibuff+imain
       ATMOS_GRID_CARTESC_FXG(i) = ATMOS_GRID_CARTESC_FXG(i-1) + DX
       ATMOS_GRID_CARTESC_CXG(i) = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(i)+ATMOS_GRID_CARTESC_FXG(i-1) )
    enddo

    if ( ibuff > 0 ) then
       do i = IHALO+ibuff+imain+1, IHALO+ibuff+imain+ibuff
          ATMOS_GRID_CARTESC_FXG(i) = ATMOS_GRID_CARTESC_FXG(i-1) + buffx(i-IHALO-ibuff-imain)
          ATMOS_GRID_CARTESC_CXG(i) = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(i)+ATMOS_GRID_CARTESC_FXG(i-1) )
       enddo
    endif

    do i = IHALO+ibuff+imain+ibuff+1, IHALO+ibuff+imain+ibuff+IHALO
       ATMOS_GRID_CARTESC_FXG(i) = ATMOS_GRID_CARTESC_FXG(i-1) + buffx(ibuff)
       ATMOS_GRID_CARTESC_CXG(i) = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(i)+ATMOS_GRID_CARTESC_FXG(i-1) )
    enddo

    do i = 1, IAG
       ATMOS_GRID_CARTESC_CDXG(i) = ATMOS_GRID_CARTESC_FXG(i) - ATMOS_GRID_CARTESC_FXG(i-1)
    end do
    do i = 1, IAG-1
       ATMOS_GRID_CARTESC_FDXG(i) = ATMOS_GRID_CARTESC_CXG(i+1)-ATMOS_GRID_CARTESC_CXG(i)
    end do

    ! calc buffer factor (global domain)
    ATMOS_GRID_CARTESC_CBFXG(:) = 0.0_RP
    ATMOS_GRID_CARTESC_FBFXG(:) = 0.0_RP
    do i = 1, IHALO
       ATMOS_GRID_CARTESC_CBFXG(i) = 1.0_RP
    enddo
    do i = 0, IHALO
       ATMOS_GRID_CARTESC_FBFXG(i) = 1.0_RP
    enddo

    if ( ibuff > 0 ) then
       do i = IHALO+1, IHALO+ibuff
          ATMOS_GRID_CARTESC_CBFXG(i) = (bufftotx+ATMOS_GRID_CARTESC_FXG(IHALO)-ATMOS_GRID_CARTESC_CXG(i)) / bufftotx
          ATMOS_GRID_CARTESC_FBFXG(i) = (bufftotx+ATMOS_GRID_CARTESC_FXG(IHALO)-ATMOS_GRID_CARTESC_FXG(i)) / bufftotx
       enddo

       do i = IHALO+ibuff+imain+1, IHALO+ibuff+imain+ibuff
          ATMOS_GRID_CARTESC_CBFXG(i) = (bufftotx-ATMOS_GRID_CARTESC_FXG(IAG-IHALO)+ATMOS_GRID_CARTESC_CXG(i)) / bufftotx
          ATMOS_GRID_CARTESC_FBFXG(i) = (bufftotx-ATMOS_GRID_CARTESC_FXG(IAG-IHALO)+ATMOS_GRID_CARTESC_FXG(i)) / bufftotx
       enddo
    endif

    do i = IHALO+ibuff+imain+ibuff+1, IHALO+ibuff+imain+ibuff+IHALO
       ATMOS_GRID_CARTESC_CBFXG(i) = 1.0_RP
       ATMOS_GRID_CARTESC_FBFXG(i) = 1.0_RP
    enddo

    ATMOS_GRID_CARTESC_CBFXG(:) = max( min( ATMOS_GRID_CARTESC_CBFXG(:), 1.0_RP ), 0.0_RP )
    ATMOS_GRID_CARTESC_FBFXG(:) = max( min( ATMOS_GRID_CARTESC_FBFXG(:), 1.0_RP ), 0.0_RP )

    ! Y-direction
    ! calculate buffer grid size

    fact = -1.0_RP
    if ( present(BUFFFACT_Y) ) fact = BUFFFACT_Y
    if ( fact < 0.0_RP .and. present(BUFFFACT) )fact = BUFFFACT
    if ( fact < 0.0_RP ) fact = 1.0_RP

    buffy(0) = DY
    bufftoty = 0.0_RP
    jbuff = -1
    if ( present(BUFFER_NY) ) jbuff = BUFFER_NY
    if ( jbuff > 0 ) then
       if ( 2*jbuff > JMAXG ) then
          LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer grid size (', jbuff, &
                     'x2) must be smaller than global domain size (Y). Use smaller BUFFER_NY!'
          call PRC_abort
       endif

       do j = 1, jbuff
          buffy(j) = buffy(j-1) * fact
          bufftoty = bufftoty + buffy(j)
       enddo
       jmain = JMAXG - 2*jbuff
    else if ( present(BUFFER_DY) ) then
       do j = 1, JAG
          if( bufftoty >= BUFFER_DY ) exit
          buffy(j) = buffy(j-1) * fact
          bufftoty = bufftoty + buffy(j)
       enddo
       jbuff = j - 1
       jmain = JMAXG - 2*jbuff

       if ( jmain < 0 ) then
          LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer length (', bufftoty, &
                     'x2[m]) must be smaller than global domain size (Y). Use smaller BUFFER_DY!'
          call PRC_abort
       endif
    else
       jbuff = 0
       jmain = JMAXG
    endif

    ! horizontal coordinate (global domain)
    if ( present(OFFSET_Y) ) then
       ATMOS_GRID_CARTESC_FYG(JHALO) = OFFSET_Y
    else
       ATMOS_GRID_CARTESC_FYG(JHALO) = 0.0_RP
    end if
    do j = JHALO-1, 0, -1
       ATMOS_GRID_CARTESC_FYG(j) = ATMOS_GRID_CARTESC_FYG(j+1) - buffy(jbuff)
    enddo

    do j = 1, JHALO
       ATMOS_GRID_CARTESC_CYG(j) = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(j)+ATMOS_GRID_CARTESC_FYG(j-1) )
    enddo

    if ( jbuff > 0 ) then
       do j = JHALO+1, JHALO+jbuff
          ATMOS_GRID_CARTESC_FYG(j) = ATMOS_GRID_CARTESC_FYG(j-1) + buffy(jbuff+JHALO+1-j)
          ATMOS_GRID_CARTESC_CYG(j) = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(j)+ATMOS_GRID_CARTESC_FYG(j-1) )
       enddo
    endif

    do j = JHALO+jbuff+1, JHALO+jbuff+jmain
       ATMOS_GRID_CARTESC_FYG(j) = ATMOS_GRID_CARTESC_FYG(j-1) + DY
       ATMOS_GRID_CARTESC_CYG(j) = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(j)+ATMOS_GRID_CARTESC_FYG(j-1) )
    enddo

    if ( jbuff > 0 ) then
       do j = JHALO+jbuff+jmain+1, JHALO+jbuff+jmain+jbuff
          ATMOS_GRID_CARTESC_FYG(j) = ATMOS_GRID_CARTESC_FYG(j-1) + buffy(j-JHALO-jbuff-jmain)
          ATMOS_GRID_CARTESC_CYG(j) = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(j)+ATMOS_GRID_CARTESC_FYG(j-1) )
       enddo
    endif

    do j = JHALO+jbuff+jmain+jbuff+1, JHALO+jbuff+jmain+jbuff+JHALO
       ATMOS_GRID_CARTESC_FYG(j) = ATMOS_GRID_CARTESC_FYG(j-1) + buffy(jbuff)
       ATMOS_GRID_CARTESC_CYG(j) = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(j)+ATMOS_GRID_CARTESC_FYG(j-1) )
    enddo

    do j = 1, JAG
       ATMOS_GRID_CARTESC_CDYG(j) = ATMOS_GRID_CARTESC_FYG(j) - ATMOS_GRID_CARTESC_FYG(j-1)
    end do
    do j = 1, JAG-1
       ATMOS_GRID_CARTESC_FDYG(j) = ATMOS_GRID_CARTESC_CYG(j+1)-ATMOS_GRID_CARTESC_CYG(j)
    end do

    ! calc buffer factor (global domain)
    ATMOS_GRID_CARTESC_CBFYG(:) = 0.0_RP
    ATMOS_GRID_CARTESC_FBFYG(:) = 0.0_RP
    do j = 1, JHALO
       ATMOS_GRID_CARTESC_CBFYG(j) = 1.0_RP
    enddo
    do j = 0, JHALO
       ATMOS_GRID_CARTESC_FBFYG(j) = 1.0_RP
    enddo

    if ( jbuff > 0 ) then
       do j = JHALO+1, JHALO+jbuff
          ATMOS_GRID_CARTESC_CBFYG(j) = (bufftoty+ATMOS_GRID_CARTESC_FYG(JHALO)-ATMOS_GRID_CARTESC_CYG(j)) / bufftoty
          ATMOS_GRID_CARTESC_FBFYG(j) = (bufftoty+ATMOS_GRID_CARTESC_FYG(JHALO)-ATMOS_GRID_CARTESC_FYG(j)) / bufftoty
       enddo

       do j = JHALO+jbuff+jmain+1, JHALO+jbuff+jmain+jbuff
          ATMOS_GRID_CARTESC_CBFYG(j) = (bufftoty-ATMOS_GRID_CARTESC_FYG(JAG-JHALO)+ATMOS_GRID_CARTESC_CYG(j)) / bufftoty
          ATMOS_GRID_CARTESC_FBFYG(j) = (bufftoty-ATMOS_GRID_CARTESC_FYG(JAG-JHALO)+ATMOS_GRID_CARTESC_FYG(j)) / bufftoty
       enddo
    endif

    do j = JHALO+jbuff+jmain+jbuff+1, JHALO+jbuff+jmain+jbuff+JHALO
       ATMOS_GRID_CARTESC_CBFYG(j) = 1.0_RP
       ATMOS_GRID_CARTESC_FBFYG(j) = 1.0_RP
    enddo
    ATMOS_GRID_CARTESC_CBFYG(:) = max( min( ATMOS_GRID_CARTESC_CBFYG(:), 1.0_RP ), 0.0_RP )
    ATMOS_GRID_CARTESC_FBFYG(:) = max( min( ATMOS_GRID_CARTESC_FBFYG(:), 1.0_RP ), 0.0_RP )

    deallocate( buffx )
    deallocate( buffy )

    !##### coordinate in local domain #####

    allocate( buffz(0:KAG) )

    use_user_input = .false.
    if ( present(FZG) ) then
       if ( maxval(FZG(:)) > 0.0_RP ) then ! try to use input from namelist
          LOG_INFO("ATMOS_GRID_CARTESC_generate",*) 'Z coordinate is given from NAMELIST.'

          if ( KMAXG < 2 ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'KMAXG must be larger than 1. Check!', KMAXG
             call PRC_abort
          endif

          if ( KMAXG > FZ_MAX ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'KMAX must be smaller than ', FZ_MAX, '. Check!', KMAXG
             call PRC_abort
          endif

          if ( minval(FZG(1:KMAXG)) <= 0.0_RP ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'FZ must be positive. Check! minval(FZ(1:KMAX))=', minval(FZG(1:KMAXG))
             call PRC_abort
          endif

          use_user_input = .true.
       endif
    end if

    if ( use_user_input ) then ! input from namelist

       ! Z-direction
       ! calculate buffer grid size

       kbuff = -1
       if ( present(BUFFER_NZ) ) kbuff = BUFFER_NZ
       if ( kbuff > 0 ) then
          if ( kbuff > KMAXG ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer grid size (', kbuff, &
                        ') must be smaller than global domain size (Z). Use smaller BUFFER_NZ!'
             call PRC_abort
          endif

          bufftotz = 0.0_RP
          do k = KMAXG, KMAXG-kbuff+1, -1
             bufftotz = bufftotz + ( FZG(k) - FZG(k-1) )
          enddo
          kmain = KMAXG - kbuff
       else if ( present(BUFFER_DZ) ) then
          if ( BUFFER_DZ > FZG(KMAXG) ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer length (', BUFFER_DZ, &
                        '[m]) must be smaller than global domain size (Z). Use smaller BUFFER_DZ!'
             call PRC_abort
          endif

          bufftotz = 0.0_RP
          do k = KMAXG, 2, -1
             if( bufftotz >= BUFFER_DZ ) exit
             bufftotz = bufftotz + ( FZG(k) - FZG(k-1) )
          enddo
          kbuff = KMAXG - k
          kmain = k
       else
          bufftotz = 0.0_RP
          kbuff = 0
          kmain = KMAXG
       endif

       ! vertical coordinate (local=global domain)
       ATMOS_GRID_CARTESC_FZG(KHALO) = 0.0_RP

       dz_tmp = FZG(1)
       do k = KHALO-1, 0, -1
          ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k+1) - dz_tmp
       enddo

       do k = KHALO+1, KAG-KHALO
          ATMOS_GRID_CARTESC_FZG(k) = FZG(k-KS+1)
       enddo

       dz_tmp = FZG(KMAX) - FZG(KMAX-1)
       do k = KAG-KHALO+1, KAG
          ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k-1) + dz_tmp
       enddo

       do k = 1, KAG
          ATMOS_GRID_CARTESC_CZG(k) = 0.5_RP * ( ATMOS_GRID_CARTESC_FZG(k)+ATMOS_GRID_CARTESC_FZG(k-1) )
       enddo

    else ! calc using DZ

       ! Z-direction
       ! calculate buffer grid size

       fact = -1.0_RP
       if ( present(BUFFFACT_Z) ) fact = BUFFFACT_Z
       if ( fact < 0.0_RP .and. present(BUFFFACT) ) fact = BUFFFACT
       if ( fact < 0.0_RP ) fact = 1.0_RP

       buffz(0) = DZ
       bufftotz = 0.0_RP
       kbuff = -1
       if ( present(BUFFER_NZ) ) kbuff = BUFFER_NZ
       if ( kbuff > 0 ) then
          if ( kbuff > KMAXG ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer grid size (', kbuff, &
                        ') must be smaller than global domain size (Z). Use smaller BUFFER_NZ!'
             call PRC_abort
          endif

          do k = 1, kbuff
             buffz(k) = buffz(k-1) * fact
             bufftotz = bufftotz + buffz(k)
          enddo
          kmain = KMAXG - kbuff
       else if ( present(BUFFER_DZ) ) then
          do k = 1, KAG
             if( bufftotz >= BUFFER_DZ ) exit
             buffz(k) = buffz(k-1) * fact
             bufftotz = bufftotz + buffz(k)
          enddo
          kbuff = k - 1
          kmain = KMAXG - kbuff

          if ( kmain < 0 ) then
             LOG_ERROR("ATMOS_GRID_CARTESC_generate",*) 'Buffer length (', bufftotz, &
                        '[m]) must be smaller than global domain size (Z). Use smaller BUFFER_DZ!'
             call PRC_abort
          endif
       else
          kbuff = 0
          kmain = KMAXG
       endif

       ! vertical coordinate (global domain)
       ATMOS_GRID_CARTESC_FZG(KHALO) = 0.0_RP
       do k = KHALO-1, 0, -1
          ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k+1) - DZ
       enddo

       do k = 1, KHALO
          ATMOS_GRID_CARTESC_CZG(k) = 0.5_RP * ( ATMOS_GRID_CARTESC_FZG(k)+ATMOS_GRID_CARTESC_FZG(k-1) )
       enddo

       do k = KHALO+1, KHALO+kmain
          ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k-1) + DZ
          ATMOS_GRID_CARTESC_CZG(k) = 0.5_RP * ( ATMOS_GRID_CARTESC_FZG(k)+ATMOS_GRID_CARTESC_FZG(k-1) )
       enddo

       if ( kbuff > 0 ) then
          do k = KHALO+kmain+1, KAG-KHALO
             ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k-1) + buffz(k-KS-kmain+1)
             ATMOS_GRID_CARTESC_CZG(k) = 0.5_RP * ( ATMOS_GRID_CARTESC_FZG(k)+ATMOS_GRID_CARTESC_FZG(k-1) )
          enddo
       endif

       do k = KAG-KHALO+1, KAG
          ATMOS_GRID_CARTESC_FZG(k) = ATMOS_GRID_CARTESC_FZG(k-1) + buffz(kbuff)
          ATMOS_GRID_CARTESC_CZG(k) = 0.5_RP * ( ATMOS_GRID_CARTESC_FZG(k)+ATMOS_GRID_CARTESC_FZG(k-1) )
       enddo

    endif

    do k = 1, KAG
       ATMOS_GRID_CARTESC_CDZG(k) = ATMOS_GRID_CARTESC_FZG(k) - ATMOS_GRID_CARTESC_FZG(k-1)
    end do
    do k = 1, KAG-1
       ATMOS_GRID_CARTESC_FDZG(k) = ATMOS_GRID_CARTESC_CZG(k+1)-ATMOS_GRID_CARTESC_CZG(k)
    end do

    ! calc buffer factor (global domain)
    ATMOS_GRID_CARTESC_CBFZG(:) = 0.0_RP
    ATMOS_GRID_CARTESC_FBFZG(:) = 0.0_RP
    do k = 1, KHALO
       ATMOS_GRID_CARTESC_CBFZG(k) = 1.0_RP
    enddo
    do k = 0, KHALO
       ATMOS_GRID_CARTESC_FBFZG(k) = 1.0_RP
    enddo

    if ( kbuff > 0 ) then
       do k = KHALO+kmain+1, KAG-KHALO
          ATMOS_GRID_CARTESC_CBFZG(k) = (bufftotz-ATMOS_GRID_CARTESC_FZG(KE)+ATMOS_GRID_CARTESC_CZG(k)) / bufftotz
          ATMOS_GRID_CARTESC_FBFZG(k) = (bufftotz-ATMOS_GRID_CARTESC_FZG(KE)+ATMOS_GRID_CARTESC_FZG(k)) / bufftotz
       enddo
    endif

    do k = KAG-KHALO+1, KAG
       ATMOS_GRID_CARTESC_CBFZG(k) = 1.0_RP
       ATMOS_GRID_CARTESC_FBFZG(k) = 1.0_RP
    enddo
    ATMOS_GRID_CARTESC_CBFZG(:) = max( min( ATMOS_GRID_CARTESC_CBFZG(:), 1.0_RP ), 0.0_RP )
    ATMOS_GRID_CARTESC_FBFZG(:) = max( min( ATMOS_GRID_CARTESC_FBFZG(:), 1.0_RP ), 0.0_RP )

    deallocate( buffz )

    ! Z-direction
    ! vertical coordinate (local domain)
    do k = 0, KA
       kk = k + PRC_2Drank(PRC_myrank,3) * KMAX

       ATMOS_GRID_CARTESC_FZ(k) = ATMOS_GRID_CARTESC_FZG(kk)
    enddo

    kk = PRC_2Drank(PRC_myrank,3) * KMAX
    ATMOS_GRID_CARTESC_FBFZ(0) = ATMOS_GRID_CARTESC_FBFZG(kk)
    do k = 1, KA
       kk = k + PRC_2Drank(PRC_myrank,3) * KMAX

       ATMOS_GRID_CARTESC_CZ  (k) = ATMOS_GRID_CARTESC_CZG  (kk)
       ATMOS_GRID_CARTESC_CBFZ(k) = ATMOS_GRID_CARTESC_CBFZG(kk)
       ATMOS_GRID_CARTESC_FBFZ(k) = ATMOS_GRID_CARTESC_FBFZG(kk)

       ATMOS_GRID_CARTESC_CDZ (k) = ATMOS_GRID_CARTESC_FZ(k) - ATMOS_GRID_CARTESC_FZ(k-1)
       ATMOS_GRID_CARTESC_RCDZ(k) = 1.0_RP / ATMOS_GRID_CARTESC_CDZ(k)
    enddo

    do k = 1, KA-1
       ATMOS_GRID_CARTESC_FDZ (k) = ATMOS_GRID_CARTESC_CZ(k+1)-ATMOS_GRID_CARTESC_CZ(k)
       ATMOS_GRID_CARTESC_RFDZ(k) = 1.0_RP / ATMOS_GRID_CARTESC_FDZ(k)
    enddo

    ! X-direction
    ! horizontal coordinate (local domain)
    do i = 0, IA
       ii = i + PRC_2Drank(PRC_myrank,1) * IMAX

       ATMOS_GRID_CARTESC_FX(i) = ATMOS_GRID_CARTESC_FXG(ii)
    enddo

    ii = PRC_2Drank(PRC_myrank,1) * IMAX
    ATMOS_GRID_CARTESC_FBFX(0) = ATMOS_GRID_CARTESC_FBFXG(ii)
    do i = 1, IA
       ii = i + PRC_2Drank(PRC_myrank,1) * IMAX

       ATMOS_GRID_CARTESC_CX  (i) = ATMOS_GRID_CARTESC_CXG  (ii)
       ATMOS_GRID_CARTESC_CBFX(i) = ATMOS_GRID_CARTESC_CBFXG(ii)
       ATMOS_GRID_CARTESC_FBFX(i) = ATMOS_GRID_CARTESC_FBFXG(ii)

       ATMOS_GRID_CARTESC_CDX (i) = ATMOS_GRID_CARTESC_FX(i) - ATMOS_GRID_CARTESC_FX(i-1)
       ATMOS_GRID_CARTESC_RCDX(i) = 1.0_RP / ATMOS_GRID_CARTESC_CDX(i)
    enddo

    do i = 1, IA-1
       ATMOS_GRID_CARTESC_FDX (i) = ATMOS_GRID_CARTESC_CX(i+1)-ATMOS_GRID_CARTESC_CX(i)
       ATMOS_GRID_CARTESC_RFDX(i) = 1.0_RP / ATMOS_GRID_CARTESC_FDX(i)
    enddo

    ! Y-direction
    ! horizontal coordinate (local domain)
    do j = 0, JA
       jj = j + PRC_2Drank(PRC_myrank,2) * JMAX

       ATMOS_GRID_CARTESC_FY(j) = ATMOS_GRID_CARTESC_FYG(jj)
    enddo

    jj = PRC_2Drank(PRC_myrank,2) * JMAX
    ATMOS_GRID_CARTESC_FBFY(0) = ATMOS_GRID_CARTESC_FBFYG(jj)
    do j = 1, JA
       jj = j + PRC_2Drank(PRC_myrank,2) * JMAX

       ATMOS_GRID_CARTESC_CY  (j) = ATMOS_GRID_CARTESC_CYG  (jj)
       ATMOS_GRID_CARTESC_CBFY(j) = ATMOS_GRID_CARTESC_CBFYG(jj)
       ATMOS_GRID_CARTESC_FBFY(j) = ATMOS_GRID_CARTESC_FBFYG(jj)

       ATMOS_GRID_CARTESC_CDY (j) = ATMOS_GRID_CARTESC_FY(j) - ATMOS_GRID_CARTESC_FY(j-1)
       ATMOS_GRID_CARTESC_RCDY(j) = 1.0_RP / ATMOS_GRID_CARTESC_CDY(j)
    enddo

    do j = 1, JA-1
       ATMOS_GRID_CARTESC_FDY (j) = ATMOS_GRID_CARTESC_CY(j+1)-ATMOS_GRID_CARTESC_CY(j)
       ATMOS_GRID_CARTESC_RFDY(j) = 1.0_RP / ATMOS_GRID_CARTESC_FDY(j)
    enddo

    ATMOS_GRID_CARTESC_DOMAIN_CENTER_X = 0.5_RP * ( ATMOS_GRID_CARTESC_FXG(IHALO) + ATMOS_GRID_CARTESC_FXG(IAG-IHALO) )
    ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y = 0.5_RP * ( ATMOS_GRID_CARTESC_FYG(JHALO) + ATMOS_GRID_CARTESC_FYG(JAG-JHALO) )

    ! report
    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_generate",*)                   'Grid information '
    LOG_INFO_CONT('(1x,A,3(1x,F9.3))') 'delta Z, X, Y [m]        :', DZ, DX, DY

    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_generate",*)                'Main/buffer Grid (global) :'
    LOG_INFO_CONT('(1x,2(A,I6))')   'Z: buffer = ', kbuff,' x 1, main = ',kmain
    LOG_INFO_CONT('(1x,2(A,I6))')   'X: buffer = ', ibuff,' x 2, main = ',imain
    LOG_INFO_CONT('(1x,2(A,I6))')   'Y: buffer = ', jbuff,' x 2, main = ',jmain

    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_generate",*)                'Domain size [km] (global) :'
    LOG_INFO_CONT('(1x,7(A,F9.3))') 'Z:', &
                                                  ATMOS_GRID_CARTESC_FZG(0)              *1.E-3_RP, ' -HALO-                    ',   &
                                                  ATMOS_GRID_CARTESC_FZG(KHALO)          *1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_CZG(KHALO+1)        *1.E-3_RP, ' - ',        &
                                                  ATMOS_GRID_CARTESC_CZG(KAG-KHALO-kbuff)*1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_FZG(KAG-KHALO-kbuff)*1.E-3_RP, ' -buffer- ', &
                                                  ATMOS_GRID_CARTESC_FZG(KAG-KHALO)      *1.E-3_RP, ' -HALO- ',   &
                                                  ATMOS_GRID_CARTESC_FZG(KAG)            *1.E-3_RP
    LOG_INFO_CONT('(1x,8(A,F9.3))') 'X:', &
                                                  ATMOS_GRID_CARTESC_FXG(0)              *1.E-3_RP, ' -HALO- ',   &
                                                  ATMOS_GRID_CARTESC_FXG(IHALO)          *1.E-3_RP, ' -buffer- ', &
                                                  ATMOS_GRID_CARTESC_FXG(IHALO+ibuff)    *1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_CXG(IHALO+ibuff+1)  *1.E-3_RP, ' - ',        &
                                                  ATMOS_GRID_CARTESC_CXG(IAG-IHALO-ibuff)*1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_FXG(IAG-IHALO-ibuff)*1.E-3_RP, ' -buffer- ', &
                                                  ATMOS_GRID_CARTESC_FXG(IAG-IHALO)      *1.E-3_RP, ' -HALO- ',   &
                                                  ATMOS_GRID_CARTESC_FXG(IAG)            *1.E-3_RP
    LOG_INFO_CONT('(1x,8(A,F9.3))') 'Y:', &
                                                  ATMOS_GRID_CARTESC_FYG(0)              *1.E-3_RP, ' -HALO- ',   &
                                                  ATMOS_GRID_CARTESC_FYG(JHALO)          *1.E-3_RP, ' -buffer- ', &
                                                  ATMOS_GRID_CARTESC_FYG(JHALO+jbuff)    *1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_CYG(JHALO+jbuff+1)  *1.E-3_RP, ' - ',        &
                                                  ATMOS_GRID_CARTESC_CYG(JAG-JHALO-jbuff)*1.E-3_RP, ' | ',        &
                                                  ATMOS_GRID_CARTESC_FYG(JAG-JHALO-jbuff)*1.E-3_RP, ' -buffer- ', &
                                                  ATMOS_GRID_CARTESC_FYG(JAG-JHALO)      *1.E-3_RP, ' -HALO- ',   &
                                                  ATMOS_GRID_CARTESC_FYG(JAG)            *1.E-3_RP

    return
  end subroutine ATMOS_GRID_CARTESC_generate

  !-----------------------------------------------------------------------------
  !> Output information
  subroutine ATMOS_GRID_CARTESC_output_info
    integer :: k

    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_output_info",*)                'Center Position of Grid (global) :'
    LOG_INFO_CONT('(1x,A,F12.3)')   'X: ', ATMOS_GRID_CARTESC_DOMAIN_CENTER_X
    LOG_INFO_CONT('(1x,A,F12.3)')   'Y: ', ATMOS_GRID_CARTESC_DOMAIN_CENTER_Y


    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_output_info",*)                'Domain size [km] (local) :'
    LOG_INFO_CONT('(1x,6(A,F9.3))') 'X:',                                                          &
                                                  ATMOS_GRID_CARTESC_FX(0) *1.E-3_RP, ' -HALO- ', ATMOS_GRID_CARTESC_FX(IS-1)*1.E-3_RP, ' | ', &
                                                  ATMOS_GRID_CARTESC_CX(IS)*1.E-3_RP, ' - ',      ATMOS_GRID_CARTESC_CX(IE)  *1.E-3_RP, ' | ', &
                                                  ATMOS_GRID_CARTESC_FX(IE)*1.E-3_RP, ' -HALO- ', ATMOS_GRID_CARTESC_FX(IA)  *1.E-3_RP
    LOG_INFO_CONT('(1x,6(A,F9.3))') 'Y:',                    &
                                                  ATMOS_GRID_CARTESC_FY(0) *1.E-3_RP, ' -HALO- ', ATMOS_GRID_CARTESC_FY(JS-1)*1.E-3_RP, ' | ', &
                                                  ATMOS_GRID_CARTESC_CY(JS)*1.E-3_RP, ' - ',      ATMOS_GRID_CARTESC_CY(JE)  *1.E-3_RP, ' | ', &
                                                  ATMOS_GRID_CARTESC_FY(JE)*1.E-3_RP, ' -HALO- ', ATMOS_GRID_CARTESC_FY(JA)  *1.E-3_RP


    LOG_NEWLINE
    LOG_INFO("ATMOS_GRID_CARTESC_output_info",'(1x,A)') 'Vertical Coordinate'
    LOG_INFO_CONT('(1x,A)') '|===============================================|'
    LOG_INFO_CONT('(1x,A)') '|    k        z       zh       dz   buffer    k |'
    LOG_INFO_CONT('(1x,A)') '|           [m]      [m]      [m]   factor      |'

    do k = KA, KE+1, -1
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)')  '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' |'
    LOG_INFO_CONT('(1x,A,I5,F9.2,A,2F9.2,A)') '|',k,ATMOS_GRID_CARTESC_CZ(k),'         ',ATMOS_GRID_CARTESC_CDZ(k), ATMOS_GRID_CARTESC_CBFZ(k),'      |'
    enddo

    k = KE
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)')  '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' | KE = TOA'
    LOG_INFO_CONT('(1x,A,I5,F9.2,A,2F9.2,A)') '|',k,ATMOS_GRID_CARTESC_CZ(k),'         ',ATMOS_GRID_CARTESC_CDZ(k), ATMOS_GRID_CARTESC_CBFZ(k),'      |'

    do k = KE-1, KS, -1
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)')  '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' |'
    LOG_INFO_CONT('(1x,A,I5,F9.2,A,2F9.2,A)') '|',k,ATMOS_GRID_CARTESC_CZ(k),'         ',ATMOS_GRID_CARTESC_CDZ(k), ATMOS_GRID_CARTESC_CBFZ(k),'      |'
    enddo

    k = KS-1
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)')  '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' | KS-1 = surface'
    LOG_INFO_CONT('(1x,A,I5,F9.2,A,2F9.2,A)') '|',k,ATMOS_GRID_CARTESC_CZ(k),'         ',ATMOS_GRID_CARTESC_CDZ(k), ATMOS_GRID_CARTESC_CBFZ(k),'      |'

    do k = KS-2, 1, -1
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)')  '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' |'
    LOG_INFO_CONT('(1x,A,I5,F9.2,A,2F9.2,A)') '|',k,ATMOS_GRID_CARTESC_CZ(k),'         ',ATMOS_GRID_CARTESC_CDZ(k), ATMOS_GRID_CARTESC_CBFZ(k),'      |'
    enddo

    k = 0
    LOG_INFO_CONT('(1x,A,F9.2,A,F9.2,I5,A)') '|              ',ATMOS_GRID_CARTESC_FZ(k),'         ', ATMOS_GRID_CARTESC_FBFZ(k),k,' |'

    LOG_INFO_CONT('(1x,A)') '|===============================================|'


    return
  end subroutine ATMOS_GRID_CARTESC_output_info

end module scale_atmos_grid_cartesC
