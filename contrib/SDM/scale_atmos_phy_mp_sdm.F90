!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics
!!
!! @par Description
!!          Cloud Microphysics by Super Droplet Method (SDM)
!!
!! - Reference
!!  - Shima et al., 2009:
!!    The super-droplet method for the numerical simulation of clouds and precipitation:
!!    A particle-based and probabilistic microphysics model coupled with a non-hydrostatic model.
!!    Quart. J. Roy. Meteorol. Soc., 135: 1307-1320
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
#include "scale_openmp.h"
module scale_atmos_phy_mp_sdm
   !$ use omp_lib
   use scale_precision
   use scale_io
   use scale_prof
   use scale_file, only: &
      FILE_aio_wait   ! the SD files use NetCDF directly: wait for the output worker first
#ifdef SCALE_CUDA
   use m_sdm_gpu
   use openacc, only: &
      acc_get_cuda_stream, &
      acc_async_noval
#endif
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_IDX, &
      IP_VEL, &
      IP_POS, &
      tracking_id

   !-----------------------------------------------------------------------------
   implicit none
   private
   !-----------------------------------------------------------------------------
   !
   !++ Public procedure
   !
   !-----------------------------------------------------------------------------
   public :: ATMOS_PHY_MP_sdm_setup
   public :: ATMOS_PHY_MP_sdm_random_setup
   public :: ATMOS_PHY_MP_sdm_tracer_setup
   public :: ATMOS_PHY_MP_sdm_finalize
   public :: ATMOS_PHY_MP_sdm_coalescence_report
   public :: ATMOS_PHY_MP_sdm_tendency
   public :: ATMOS_PHY_MP_sdm_restart_create
   public :: ATMOS_PHY_MP_sdm_check_slots_zarr
   public :: ATMOS_PHY_MP_sdm_restart_read

   public :: ATMOS_PHY_MP_sdm_sd2_2mombulk_of_11category

   !-----------------------------------------------------------------------------
   !
   !++ Public parameters & variables
   !
   !-----------------------------------------------------------------------------

   character(len=H_SHORT), public :: ATMOS_PHY_MP_SDM_TRACER_TYPE = ''
   integer, public :: ATMOS_PHY_MP_sdm_ntracers
   integer, public :: ATMOS_PHY_MP_sdm_nwaters
   integer, public :: ATMOS_PHY_MP_sdm_nices
   integer, public :: ATMOS_PHY_MP_sdm_nccn
   character(len=H_SHORT), public, allocatable :: ATMOS_PHY_MP_sdm_tracer_names(:)
   character(len=H_MID)  , public, allocatable :: ATMOS_PHY_MP_sdm_tracer_descriptions(:)
   character(len=H_SHORT), public, allocatable :: ATMOS_PHY_MP_sdm_tracer_units(:)
   logical, public, allocatable :: ATMOS_PHY_MP_sdm_tracer_advc(:)
   logical, public :: flag_restart_out
   !-----------------------------------------------------------------------------
   !
   !++ Private parameters & variables
   !
   integer, private :: QA_MP
   integer, private, parameter :: I_QV = 1

   ! namelist variables
   character(len=H_LONG),  save :: SDM_RESTART_IN_BASENAME  = ''
   character(len=H_LONG),  save :: SDM_RESTART_OUT_BASENAME = ''
   character(len=H_LONG),  save :: SDM_HISTORY_BASENAME = ""
   character(len=H_SHORT), save :: SDM_HISTORY_REAL_DATATYPE = "REAL4"
   logical,                save :: SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED = .true.

   logical, save     :: MP_do_condensation = .true.
   logical, save     :: MP_do_autoconversion = .true.
   logical, save     :: MP_do_precipitation  = .true.
   logical, save     :: MP_do_movement = .true.

   ! coalescence: "adaptive" (a cell takes substeps so that the expected events of every pair of super-droplets fit
   ! their multiplicities, doc/COALESCENCE_SUBSTEP.md) or "none" (one step; the events beyond the multiplicities
   ! are dropped, Shima et al., 2009)
   character(len=H_SHORT), save :: SDM_coalescence_substep = "none"
   logical, save     :: coal_substep = .false.    ! SDM_coalescence_substep = "adaptive"
   ! ventilation factor of the falling droplets in the condensation / evaporation (doc/CONDENSATION_VENTILATION.md)
   logical, save     :: SDM_ventilation = .false.

   real(RP_MP), save :: SDM_sdnmlvol = 1.E+6_RP_MP ! Normal volume for number concentration of S.D. [m3]
   real(RP_MP), save :: SDM_inisdnc  = 128.0_RP_MP ! Number of super droplets per sdm_nmlvol at initial [1/m^3]
   real(RP_MP), save :: SDM_zupper   = 1.E+4_RP_MP ! Hightest initial position of super droplet [m]
   integer, save     :: SDM_extbuf   = 30          ! Rate to buffer size of super droplets for extra [%]
   !character(len=H_SHORT), save :: SDM_colkrnl  = "Hall"  ! Kernel type for coalescence process (Golovin, Long, Hall, NO (no col_effi hydrodynamic)
   !logical, save                :: SDM_colbrwn  = .false. ! Flag of Brownian Coagulation and Scavenge process

   logical, save     :: SDM_FLAG_tracking = .false.                 ! option to enable particle tracking

   real(RP_MP), save :: SDM_rqc2qr   = 40.0_RP_MP                   ! Threshold of radius between qc and qr [um]

   logical, save     :: SDM_Do_coalescence_noncloudy_grids = .true. ! option to switch off coalescence process in non-cloudy grids
   integer, save     :: SDM_DCI_Order = 2                           ! spatial accuracy of divergence conservative interpolation
   logical :: SDM_INIT_Use_dens = .false.                           ! Initialize number of SDs using DENS refstate profile
   logical :: SDM_Use_qmc = .false.                                 ! Use quasi monte calro method to make initial values
   logical :: SDM_Movement_Use_int = .false.                        ! Use integer to represent particle position
   logical :: SDM_COMM_split = .false.
#ifdef SCALE_CUDA
   logical :: SDM_use_cuda = .true.                                 ! run the SDM on the GPU (SDs resident on the device)
#else
   logical :: SDM_use_cuda = .false.
#endif
   logical :: SDM_check_cuda = .false.                              ! SDM on the CPU, each ported process also on the GPU
   integer :: SDM_cuda_seed = 20231102                              ! key of the Philox random numbers of the GPU version
   logical :: gpu_loaded = .false.                                  ! SDs have been copied to the device
   logical :: gpu_resident = .false.                                ! fluid and work arrays of the SDM grid stay on the device
   integer, allocatable :: gpu_sst0(:), gpu_sen0(:)                 ! block ranges of the initial layout (restart files)
#ifdef SCALE_CUDA
   real(RP_MP), allocatable :: gpu_ss(:,:,:), gpu_eq_a(:,:,:), gpu_dtivfdk(:,:,:)  ! condensation coefficients
   interface
      !> job(arg) is called by the output worker of scale_file_netcdf.c after the queued NetCDF calls;
      !> bytes: the size of its data (counted in the data queued to the worker)
      function file_aio_job_c( job, arg, bytes ) result( error ) bind(C, name='file_aio_job_c')
        use iso_c_binding, only: c_funptr, c_ptr, c_size_t, c_int
        type(c_funptr),    value :: job
        type(c_ptr),       value :: arg
        integer(c_size_t), value :: bytes
        integer(c_int) :: error
      end function file_aio_job_c
   end interface
#endif

   ! file id
   integer, save :: fid
   ! particle system id
   integer, save :: pid

   real(RP_MP), save:: sdininum_s2c
   integer, save:: bufsiz_s2c

   ! dimension
   integer, save :: sdnum_s2c
   integer, save :: sdnumasl_s2c
   ! prognostic variables
   ! index of particle position (default)
   real(RP_MP),     allocatable, save :: sdrk_s2c(:)
   real(RP_MP),     allocatable, save :: sdri_s2c(:)
   real(RP_MP),     allocatable, save :: sdrj_s2c(:)
   ! index of particle position (quantization)
   integer(IP_POS), allocatable, save :: sdqk_s2c(:)
   integer(IP_POS), allocatable, save :: sdqi_s2c(:)
   integer(IP_POS), allocatable, save :: sdqj_s2c(:)
   ! Attributes for SD
   integer(IP_ND),  allocatable, save :: sdn_s2c(:)     ! multipilicity
   real(RP_MP),     allocatable, save :: sdr_s2c(:)
   real(RP_MP),     allocatable, save :: sdasl_s2c(:) ! aeosol mass of s.d.
   ! Optional attribute
   type(tracking_id),            save :: sdtrackid_s2c

   ! 1-dimensional cell-index in particles
   integer(IP_IDX), allocatable, save :: idx(:)

   ! inverse of area and volume
   real(RP), allocatable, save  :: iarea(:,:), ivolume(:,:,:)

   logical, save :: flag_restart_in           = .false.
   logical, save :: flag_first_call           = .true.
   logical, save :: flag_first_history_output = .true.

   ! aerosol parameter
   real(RP_MP), allocatable, save :: aslmw(:)      ! molecular mass of chemical material contained as water-soluble aerosol in S.D.
   real(RP_MP), allocatable, save :: aslion(:)     ! ion of chemical material contained as water-soluble aerosol in S.D.
   real(RP_MP), allocatable, save :: aslrho(:)     ! density of chemical material contained as water-soluble aerosol in S.D.

   character(len=H_SHORT) :: aerosol_type = "VZ2011"
   real(RP_MP) :: n1   = 90.E+6_RP_MP    !! [1/m3]
   real(RP_MP) :: n2   = 15.E+6_RP_MP
   real(RP_MP) :: rb1  = 3.0E-08_RP_MP   !! [m]
   real(RP_MP) :: rb2  = 1.4E-07_RP_MP
   real(RP_MP) :: sgm1 = 1.28_RP_MP      !! [-]
   real(RP_MP) :: sgm2 = 1.75_RP_MP
   real(RP_MP) :: rmax = 5.0E-06_RP_MP   !! [m]
   real(RP_MP) :: rmin = 1.0E-08_RP_MP
   real(RP_MP) :: mass = 115.11_RP_MP
   real(RP_MP) :: ion = 2.0_RP_MP
   real(RP_MP) :: rho = 1.78E+6_RP_MP

   ! For I/O
   real(RP) :: DZ, DX, DY
   real(RP), allocatable :: OFFSET_Z(:)
   real(RP), allocatable :: OFFSET_X(:)
   real(RP), allocatable :: OFFSET_Y(:)

   ! spatial blocking
   integer :: KA2, KS2, KE2
   integer :: IA2, IS2, IE2
   integer :: JA2, JS2, JE2
   integer :: nb=1, nbz=1, nbx=1, nby=1
   integer :: KHALO=2, IHALO=2, JHALO=2
   integer, allocatable :: sst(:)
   integer, allocatable :: sen(:), sen2(:)
   integer, allocatable :: sdvnum(:)
   integer, allocatable :: KSBA(:), KEBA(:)
   integer, allocatable :: ISBA(:), IEBA(:)
   integer, allocatable :: JSBA(:), JEBA(:)

   ! working arrays
   logical(1), allocatable      :: is_activated(:)
   logical(1), allocatable      :: is_activated_t(:,:)
   real(RP_MP),     allocatable :: pwork_t_rp(:,:)
   integer(IP_POS), allocatable :: pwork_t_ip(:,:)
   integer, allocatable         :: coales_pair_t(:,:)

   ! grid id for halo communication
   integer :: gid
   logical :: recv_dir(26)

   real(RP), allocatable :: DENS1(:,:,:)
   real(RP), allocatable :: MOMZ1(:,:,:)
   real(RP), allocatable :: MOMX1(:,:,:)
   real(RP), allocatable :: MOMY1(:,:,:)
   real(RP), allocatable :: RHOT1(:,:,:)
   real(RP), allocatable :: QTRC1(:,:,:,:)
   real(RP), allocatable :: Qdry1(:,:,:)
   real(RP), allocatable :: TEMP1(:,:,:), PRES1(:,:,:)
   real(RP), allocatable :: CPtot1(:,:,:)
   real(RP), allocatable :: CVtot1(:,:,:)
   real(RP), allocatable :: SFLX_rain1(:,:)
   real(RP), allocatable :: RWORK(:,:,:,:)
   real(RP), allocatable :: RWORK2(:,:,:,:,:)
   real(RP), allocatable :: HWORK(:,:,:,:)   ! history fields computed on the GPU: NH, NC, NR, SND

   integer, parameter :: ZDIR=1
   integer, parameter :: XDIR=2
   integer, parameter :: YDIR=3
   integer :: I_COMM_DENS_SDM
   integer :: I_COMM_VEL_SDM(3)
   integer :: I_COMM_DVEL_SDM(2,3)
   integer :: I_COMM_DENS_GCONV = 1
   integer :: I_COMM_MOMZ_GCONV = 1
   integer :: I_COMM_MOMX_GCONV = 1
   integer :: I_COMM_MOMY_GCONV = 1
   integer :: I_COMM_RHOT_GCONV = 1
   integer :: I_COMM_QV_GCONV   = 1
   integer :: I_COMM_DENS_t_GCONV  = 1
   integer :: I_COMM_MOMZ_t_GCONV  = 1
   integer :: I_COMM_RHOT_t_GCONV  = 1
   integer :: I_COMM_RHOQV_t_GCONV = 1

   !-----------------------------------------------------------------------------
contains
#ifdef SCALE_CUDA
  !-----------------------------------------------------------------------------
  !> 1 if this process is its own neighbour on both sides in x (dir = 1) or y (dir = 2), as the GPU
  !! motion wraps the SDs there
  function sdm_gpu_wrap( dir ) result(w)
    use iso_c_binding, only: c_int
    use scale_prc, only: &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_next_2D => PRC_next_2Dtopology, &
       PRC_W, PRC_E, PRC_S, PRC_N
    integer, intent(in) :: dir
    integer(c_int) :: w
    w = 0
    if( dir == 1 ) then
       if( PRC_next_2D(PRC_W) == PRC_myrank .and. PRC_next_2D(PRC_E) == PRC_myrank ) w = 1
    else
       if( PRC_next_2D(PRC_S) == PRC_myrank .and. PRC_next_2D(PRC_N) == PRC_myrank ) w = 1
    endif
  end function sdm_gpu_wrap
#endif

   !-----------------------------------------------------------------------------
   !> Configure
   subroutine ATMOS_PHY_MP_sdm_tracer_setup
      use scale_prc, only:  &
         PRC_abort
      implicit none
      integer :: ierr

      NAMELIST / PARAM_ATMOS_PHY_MP_SDM_TRACER / &
         ATMOS_PHY_MP_SDM_TRACER_TYPE

      !---------------------------------------------------------------------------

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_MP_SDM_TRACER,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("ATMOS_PHY_MP_sdm_tracer_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("ATMOS_PHY_MP_sdm_tracer_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_MP_SDM_TRACER. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_PHY_MP_SDM_TRACER)

      if( ATMOS_PHY_MP_SDM_TRACER_TYPE == '' ) then
         ! regist only water vapor
         QA_MP = 1
         ATMOS_PHY_MP_sdm_ntracers = QA_MP
         ATMOS_PHY_MP_sdm_nwaters = 0
         ATMOS_PHY_MP_sdm_nices = 0

         allocate( ATMOS_PHY_MP_sdm_tracer_names       (QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_descriptions(QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_units       (QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_advc        (QA_MP) )

         ATMOS_PHY_MP_sdm_tracer_names(1:1) = (/ &
            'QV' /)

         ATMOS_PHY_MP_sdm_tracer_descriptions(1:1) = (/ &
            'Ratio of Water Vapor mass to total mass (Specific humidity)' /)

         ATMOS_PHY_MP_sdm_tracer_units(1:1) = (/ &
            'kg/kg' /)

         ATMOS_PHY_MP_sdm_tracer_advc(1:1) = (/ &
            .true. /)

      elseif( ATMOS_PHY_MP_SDM_TRACER_TYPE == '2MOM_11CATEGORY' ) then
         QA_MP = 11
         ATMOS_PHY_MP_sdm_ntracers = QA_MP
         ATMOS_PHY_MP_sdm_nwaters = 2
         ATMOS_PHY_MP_sdm_nices = 3

         allocate( ATMOS_PHY_MP_sdm_tracer_names       (QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_descriptions(QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_units       (QA_MP) )
         allocate( ATMOS_PHY_MP_sdm_tracer_advc        (QA_MP) )

         ATMOS_PHY_MP_SDM_tracer_names(1:QA_MP) = (/ &
            'QV', &
            'QC', 'QR', 'QI', 'QS', 'QG', &
            'NC', 'NR', 'NI', 'NS', 'NG' /)

         ATMOS_PHY_MP_SDM_tracer_descriptions(1:QA_MP) = (/ &
            'Ratio of Water Vapor mass to total mass (Specific humidity)', &
            'Ratio of Cloud Water mass to total mass                    ', &
            'Ratio of Rain Water mass to total mass                     ', &
            'Ratio of Cloud Ice mass ratio to total mass                ', &
            'Ratio of Snow miass ratio to total mass                    ', &
            'Ratio of Graupel mass ratio to total mass                  ', &
            'Cloud Water Number Density                                 ', &
            'Rain Water Number Density                                  ', &
            'Cloud Ice Number Density                                   ', &
            'Snow Number Density                                        ', &
            'Graupel Number Density                                     '/)

         ATMOS_PHY_MP_SDM_tracer_units(1:QA_MP) = (/ &
            'kg/kg ', &
            'kg/kg ', 'kg/kg ', 'kg/kg ', 'kg/kg ', 'kg/kg ', &
            'num/kg', 'num/kg', 'num/kg', 'num/kg', 'num/kg'  /)

         ATMOS_PHY_MP_sdm_tracer_advc(1) = .true.
         ATMOS_PHY_MP_sdm_tracer_advc(2:11) = .false.

      endif

      return
   end subroutine ATMOS_PHY_MP_sdm_tracer_setup

   !-------------------------------------------------------------
   ! generate random number set for SDM
   subroutine ATMOS_PHY_MP_sdm_random_setup
      use m_sdm_random_mt, only: &
         RANDOM_setup, &
         RANDOM_restart_write
      implicit none

      call RANDOM_setup
      call RANDOM_restart_write

      return
   end subroutine ATMOS_PHY_MP_sdm_random_setup

   !-----------------------------------------------------------------------------
   !> Setup Cloud Microphysics
   !-----------------------------------------------------------------------------
   subroutine ATMOS_PHY_MP_sdm_setup( &
      KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, GRID_FZ, GRID_FX, GRID_FY ) !, REAL_AREA, REAL_VOL )
      use scale_prc, only:  &
         PRC_abort
      use scale_const, only: &
         UNDEF => CONST_UNDEF
      use m_sdm_common, only: &
         num_threads, &
         mass_amsul, &
         ion_amsul, &
         rho_amsul, &
         GBLOCK, QGRID, INVALID_POS, SHIFT_BITS!, OFFSET1, OFFSET2
#ifdef SCALE_CUDA
      use scale_prc, only: &
         PRC_myrank
      use m_sdm_coalescence, only: &
         sdm_coales_kernel_table
#endif
      use m_sdm_boundary, only: &
         sdm_boundary_setup
      use m_sdm_file, only: &
         FILE_PARTICLE_setup
      use m_sdm_random_mt, only: &
         RANDOM_setup
      use m_sdm_qrandom, only: &
         QRANDOM_setup
      use scale_time, only: &
         TIME_NOWDAYSEC, &
         TIME_DTSEC_ATMOS_PHY_MP
      use scale_prc_cartesC, only: &
         PRC_W, &
         PRC_N, &
         PRC_E, &
         PRC_S
      implicit none

      NAMELIST / PARAM_ATMOS_PHY_MP_SDM / &
         SDM_RESTART_IN_BASENAME,      &
         SDM_RESTART_OUT_BASENAME,     &
         SDM_HISTORY_BASENAME, &
         SDM_HISTORY_REAL_DATATYPE, &
         SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, &
         MP_do_condensation,   &
         MP_do_autoconversion, &
         MP_do_precipitation,  &
         MP_do_movement,       &
         SDM_coalescence_substep, &
         SDM_ventilation, &
         SDM_FLAG_tracking,   &
         SDM_sdnmlvol,        &
         SDM_inisdnc,         &
         SDM_zupper,          &
         SDM_use_cuda,        &
         SDM_check_cuda,      &
         SDM_cuda_seed,       &
         SDM_extbuf !,          &
         !SDM_colbrwn,         &
         !SDM_colkrnl

      NAMELIST / PARAM_ATMOS_PHY_MP_SDM_bin / &
         SDM_rqc2qr

      NAMELIST / PARAM_ATMOS_PHY_MP_SDM_performance / &
         SDM_Do_coalescence_noncloudy_grids, &
         SDM_DCI_Order, &
         nbz, nbx, nby, &
         nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz, &
         KHALO, IHALO, JHALO, &
         SDM_Use_qmc, &
         SDM_INIT_Use_dens, &
         SDM_movement_use_int, &
         SDM_COMM_split
         !OFFSET_BITS
#ifdef SCALE_CUDA
      real(RP_MP) :: gpu_ecoll_t(22,0:16)
      integer(8)  :: first_step
#endif

      integer,  intent(in) :: KA1, KS1, KE1
      integer,  intent(in) :: IA1, IS1, IE1
      integer,  intent(in) :: JA1, JS1, JE1
      real(RP), intent(in) :: GRID_FZ(0:KA1), GRID_FX(0:IA1), GRID_FY(0:JA1)
      !real(RP), intent(in) :: REAL_VOL(KA1,IA1,JA1), REAL_AREA(IA1,JA1)

      integer :: nbz_bx=-1, nby_bx=-1, nbz_by=-1, nbx_by=-1, nbx_bz=-1, nby_bz=-1
      real(RP) :: DX, DY, DZ
      real(RP) :: xmax_sdm, ymax_sdm      ! Distance in X, Y-direction

      integer :: ierr
      integer :: i, j, k, n, s

      !---------------------------------------------------------------------------

      LOG_NEWLINE
      LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Setup'
      LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Super Droplet Method'

      ! Get the number of threads
      num_threads=1
      !$ num_threads=omp_get_max_threads()

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_MP_SDM,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_MP_SDM. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_PHY_MP_SDM)

      select case( trim(SDM_coalescence_substep) )
      case( "adaptive" )
         coal_substep = .true.
      case( "none" )
         coal_substep = .false.
      case default
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'SDM_coalescence_substep must be "adaptive" or "none": ', &
              trim(SDM_coalescence_substep)
         call PRC_abort
      end select

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_MP_SDM_bin,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_MP_SDM_bin. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_PHY_MP_SDM_bin)

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_MP_SDM_performance,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_MP_SDM_performance. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_PHY_MP_SDM_performance)

#ifndef SCALE_CUDA
      if( SDM_check_cuda .or. SDM_use_cuda ) then
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'SDM_use_cuda and SDM_check_cuda need the CUDA build (SCALE_ENABLE_CUDA=T)'
         call PRC_abort
      endif
#else
      ! the check mode computes the SDM on the CPU and each ported process again on the GPU
      if( SDM_check_cuda ) SDM_use_cuda = .false.
      if( ( SDM_check_cuda .or. SDM_use_cuda ) .and. ( SDM_Movement_Use_int .or. SDM_DCI_Order /= 2 ) ) then
         LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'The GPU version of the SDM needs SDM_Movement_Use_int = .false. ', &
                                               'and SDM_DCI_Order = 2; set them, or set SDM_use_cuda = .false. ', &
                                               'in PARAM_ATMOS_PHY_MP_SDM to run the SDM on the CPU'
         call PRC_abort
      endif
      LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'SDM on the GPU (SDM_use_cuda): ', SDM_use_cuda, &
                                           ', check mode (SDM_check_cuda): ', SDM_check_cuda
#endif

      nb = nbz*nbx*nby
      KA2 = (KE1-KS1+1)/nbz + 2*KHALO
      KS2 = KHALO+1
      KE2 = KA2 - KHALO
      IA2 = (IE1-IS1+1)/nbx + 2*IHALO
      IS2 = IHALO+1
      IE2 = IA2 - IHALO
      JA2 = (JE1-JS1+1)/nby + 2*JHALO
      JS2 = JHALO+1
      JE2 = JA2 - JHALO

      if( nbz_bx == -1 ) nbz_bx = nbz
      if( nby_bx == -1 ) nby_bx = nby
      if( nbz_by == -1 ) nbz_by = nbz
      if( nbx_by == -1 ) nbx_by = nbx
      if( nbx_bz == -1 ) nbx_bz = nbx
      if( nby_bz == -1 ) nby_bz = nby

      if( SDM_RESTART_IN_BASENAME == '' ) then
         flag_restart_in = .false.
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'Not found restart file for SDM. Generate SDs by sampling.'
      else
         flag_restart_in = .true.
      endif

      if( SDM_RESTART_OUT_BASENAME == '' ) then
         flag_restart_out = .false.
      else
         flag_restart_out = .true.
      endif

      call FILE_PARTICLE_setup

      if( sdm_zupper > GRID_FZ(KE1) ) then
         sdm_zupper = GRID_FZ(KE1)
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) "sdm_zupper was set to", sdm_zupper
      else

         do k = KS1-1, KE1
            if( GRID_FZ(k) == sdm_zupper ) then
               exit
            endif
         enddo

         if( k == KE1+1 ) then
            do k = KS1-1, KE1
               if( GRID_FZ(k) >= sdm_zupper ) then
                  sdm_zupper = GRID_FZ(k)
                  exit
               endif
            enddo
            LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) "sdm_zupper was adjusted to", sdm_zupper
         endif

      endif

      allocate( ivolume(KA1,IA1,JA1) )
      allocate( iarea(IA1,JA1) )

      do j = 1, JA1
         do i = 1, IA1
            do k = 1, KA1
               DZ = GRID_FZ(k) - GRID_FZ(k-1)
               DX = GRID_FX(i) - GRID_FX(i-1)
               DY = GRID_FY(j) - GRID_FY(j-1)

               ivolume(k,i,j) = 1.0_RP_MP / (DX*DY*DZ)
            enddo
         enddo
      enddo

      do j = 1, JA1
         do i = 1, IA1
            DX = GRID_FX(i) - GRID_FX(i-1)
            DY = GRID_FY(j) - GRID_FY(j-1)

            iarea(i,j) = 1.0_RP_MP / (DX*DY)
         enddo
      enddo

      sdnumasl_s2c = 1

      !OFFSET2 = -2_8**OFFSET_BITS
      !OFFSET1 = -( OFFSET2 + 1 )
      !GBLOCK = 4
      !do while ( GBLOCK <= KE2-KS2+1 )
      !   GBLOCK = GBLOCK*2
      !enddo
      !QGRID = -OFFSET2/ GBLOCK
      !SHIFT_BITS = 1
      !do while( shifta(QGRID, SHIFT_BITS) > 1 )
      !   SHIFT_BITS = SHIFT_BITS + 1
      !enddo
      !INVALID_POS = -2_8**(IP_POS*8-1)

      !### setting number of super-droplets at initial ###!
      xmax_sdm = GRID_FX(IE1)-GRID_FX(IS1-1)
      ymax_sdm = GRID_FY(JE1)-GRID_FY(JS1-1)

      sdininum_s2c = real(xmax_sdm,kind=RP_MP) * real(ymax_sdm,kind=RP_MP) &
         * real(sdm_zupper,kind=RP_MP) * real(sdm_inisdnc,kind=RP_MP)/real(sdm_sdnmlvol,kind=RP_MP)

      bufsiz_s2c = nint( real(xmax_sdm,kind=RP_MP) * real(ymax_sdm,kind=RP_MP) &
         * real(GRID_FZ(KE1) - GRID_FZ(KS1-1),kind=RP_MP) * real(sdm_inisdnc,kind=RP_MP)/real(sdm_sdnmlvol,kind=RP_MP) *(real(sdm_extbuf)*1.E-2_RP_MP) )

      sdnum_s2c = nint(sdininum_s2c) + bufsiz_s2c

      call sdm_boundary_setup(pid, sdnumasl_s2c, bufsiz_s2c, SDM_movement_use_int, SDM_FLAG_tracking, &
         nbz, nbx, nby, nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz, SDM_COMM_split )

      !--- Allocate arrays for SDM
      allocate(sdn_s2c(1:sdnum_s2c))
      if( SDM_movement_use_int ) then
         allocate(sdqi_s2c(1:sdnum_s2c))
         allocate(sdqj_s2c(1:sdnum_s2c))
         allocate(sdqk_s2c(1:sdnum_s2c))
      else
         allocate(sdri_s2c(1:sdnum_s2c))
         allocate(sdrj_s2c(1:sdnum_s2c))
         allocate(sdrk_s2c(1:sdnum_s2c))
      endif
      allocate( idx(1:sdnum_s2c) )

      allocate(sdr_s2c(1:sdnum_s2c))
      allocate(sdasl_s2c(1:sdnum_s2c*sdnumasl_s2c))

      if( SDM_FLAG_tracking ) then
         allocate(sdtrackid_s2c%id(1:sdnum_s2c))
         allocate(sdtrackid_s2c%irank(1:sdnum_s2c))
         allocate(sdtrackid_s2c%prank(1:sdnum_s2c))
      else
         allocate(sdtrackid_s2c%id(1:1))
         allocate(sdtrackid_s2c%irank(1:1))
         allocate(sdtrackid_s2c%prank(1:1))
      endif

      do n = 1, sdnum_s2c
         sdn_s2c(n)     = 0
         sdr_s2c(n)     = 0.0_RP_MP
      enddo

      do s = 1, sdnumasl_s2c*sdnum_s2c
         sdasl_s2c(s) = 0.0_RP_MP
      enddo

      allocate( aslmw(sdnumasl_s2c) )
      allocate( aslion(sdnumasl_s2c) )
      allocate( aslrho(sdnumasl_s2c) )

      aslmw = 0
      aslion = 0
      aslrho = 0

      allocate( OFFSET_Z(nb), OFFSET_X(nb), OFFSET_Y(nb) )
      allocate( sst(nb), sen(nb), sen2(nb), sdvnum(nb) )
      allocate( KSBA(nb), KEBA(nb) )
      allocate( ISBA(nb), IEBA(nb) )
      allocate( JSBA(nb), JEBA(nb) )

      ! working array
      allocate( DENS1(KA1,IA1,JA1) )
      allocate( MOMZ1(KA1,IA1,JA1) )
      allocate( MOMX1(KA1,IA1,JA1) )
      allocate( MOMY1(KA1,IA1,JA1) )
      allocate( RHOT1(KA1,IA1,JA1) )
      allocate( QTRC1(KA1,IA1,JA1,QA_MP) )
      allocate( Qdry1(KA1,IA1,JA1) )
      allocate( TEMP1(KA1,IA1,JA1) )
      allocate( PRES1(KA1,IA1,JA1) )
      allocate( CPtot1(KA1,IA1,JA1) )
      allocate( CVtot1(KA1,IA1,JA1) )
      allocate( SFLX_rain1(IA1,JA1) )

      allocate( RWORK(KA1,IA1,JA1,3) )
      allocate( RWORK2(KA1,IA1,JA1,2,3) )
      ! the velocity derivatives in the halo columns read levels outside KS:KE, which no routine writes
      RWORK(:,:,:,:) = 0.0_RP
      RWORK2(:,:,:,:,:) = 0.0_RP

#ifdef SCALE_CUDA
      if( SDM_check_cuda .or. SDM_use_cuda ) then
         if( sdnumasl_s2c /= 1 ) then
            LOG_ERROR("ATMOS_PHY_MP_sdm_setup",*) 'SDM_check_cuda supports one aerosol species only'
            call PRC_abort
         endif
         call sdm_gpu_init( KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, sdnum_s2c, &
                            sdm_gpu_wrap(1) * sdm_gpu_wrap(2), merge(1, 0, SDM_check_cuda) )
         call sdm_gpu_set_stream( acc_get_cuda_stream( acc_async_noval ) )
         call sdm_coales_kernel_table( gpu_ecoll_t )
         ! the counter of the Philox random numbers continues after a restart (0 from the initial time 0)
         first_step = 0
         if( TIME_DTSEC_ATMOS_PHY_MP > 0.0_DP ) first_step = nint( TIME_NOWDAYSEC / TIME_DTSEC_ATMOS_PHY_MP, kind=8 )
         call sdm_gpu_coalescence_setup( gpu_ecoll_t, SDM_cuda_seed, PRC_myrank, first_step )
         LOG_INFO("ATMOS_PHY_MP_sdm_setup",*) 'GPU coalescence: first counter of the random numbers = ', first_step
         allocate( gpu_ss(KA1,IA1,JA1), gpu_eq_a(KA1,IA1,JA1), gpu_dtivfdk(KA1,IA1,JA1) )
         gpu_ss(:,:,:) = 0.0_RP_MP
         gpu_eq_a(:,:,:) = 1.0_RP_MP
         gpu_dtivfdk(:,:,:) = 0.0_RP_MP
         call sdm_gpu_set_grid( ivolume, iarea )
      endif
      if( SDM_use_cuda ) then
         allocate( HWORK(KA1,IA1,JA1,4) )
         HWORK(:,:,:,:) = 0.0_RP
         ! the SDM grid arrays stay on the device; the tendency routine takes device-resident arrays
         !$acc enter data create(DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1, &
         !$acc                   SFLX_rain1) &
         !$acc            copyin(RWORK, RWORK2, HWORK, gpu_ss, gpu_eq_a, gpu_dtivfdk)
         gpu_resident = .true.
      endif
#endif

      call RANDOM_setup
      if( SDM_Use_qmc ) then
         call QRANDOM_setup(4_8) ! pass dimension of state space (x,y,z,r)
      endif

      gid = 2
      recv_dir = .false.
      recv_dir(PRC_W) = .true.
      recv_dir(PRC_N) = .true.
      recv_dir(PRC_E) = .true.
      recv_dir(PRC_S) = .true.

      return
   end subroutine ATMOS_PHY_MP_sdm_setup

   !-----------------------------------------------------------------------------
   !> the SD restart store holds the same number of slots for every process: a run that writes the
   !> SD restart as a store with different numbers (widths rounded differently) stops at the start
   subroutine ATMOS_PHY_MP_sdm_check_slots_zarr
      use mpi
      use scale_prc, only: &
         PRC_abort, &
         PRC_LOCAL_COMM_WORLD
      use scale_file_cartesC, only: &
         FILE_CARTESC_zarr
      integer :: smin, smax, ierr

      if( .not. ( flag_restart_out .and. FILE_CARTESC_zarr() ) ) return
      call MPI_Allreduce( sdnum_s2c, smin, 1, MPI_INTEGER, MPI_MIN, PRC_LOCAL_COMM_WORLD, ierr )
      call MPI_Allreduce( sdnum_s2c, smax, 1, MPI_INTEGER, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )
      if( smin /= smax ) then
         LOG_ERROR("ATMOS_PHY_MP_sdm_check_slots_zarr",*) 'SD slots from ', smin, ' to ', smax, ' per process: the Zarr SD ', &
                                                          'restart needs the same number on every process; set FILE_CARTESC_FORMAT = NETCDF'
         call PRC_abort
      endif
   end subroutine ATMOS_PHY_MP_sdm_check_slots_zarr

   subroutine ATMOS_PHY_MP_sdm_finalize
      use m_sdm_boundary, only: &
         sdm_boundary_finalize
      use m_sdm_file, only: &
         FILE_PARTICLE_finalize
      use m_sdm_random_mt, only: &
         RANDOM_finalize

      if( SDM_movement_use_int ) then
         deallocate( sdqk_s2c, sdqi_s2c, sdqj_s2c )
      else
         deallocate( sdrk_s2c, sdri_s2c, sdrj_s2c )
      endif
      deallocate( idx )

      deallocate( sdn_s2c, sdr_s2c, sdasl_s2c )

      deallocate( sdtrackid_s2c%id )
      deallocate( sdtrackid_s2c%irank )
      deallocate( sdtrackid_s2c%prank )

      deallocate( iarea, ivolume )
      deallocate( aslmw, aslion, aslrho )
      deallocate( OFFSET_Z, OFFSET_X, OFFSET_Y )
      deallocate( sst, sen, sdvnum )
      deallocate( KSBA, KEBA )
      deallocate( ISBA, IEBA )
      deallocate( JSBA, JEBA )

      deallocate( is_activated )
      deallocate( is_activated_t )
      deallocate( pwork_t_rp )
      if( SDM_movement_use_int ) then
         deallocate( pwork_t_ip )
      endif
      deallocate( coales_pair_t )
#ifdef SCALE_CUDA
      if( gpu_resident ) then
         !$acc exit data delete(DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1, &
         !$acc                  SFLX_rain1, RWORK, RWORK2, HWORK, gpu_ss, gpu_eq_a, gpu_dtivfdk)
         gpu_resident = .false.
         deallocate( HWORK )
      endif
#endif
      deallocate( RWORK, RWORK2 )

      deallocate( DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1, SFLX_rain1 )

      call sdm_boundary_finalize(pid)
      call FILE_aio_wait
      call FILE_PARTICLE_finalize
      call RANDOM_finalize
#ifdef SCALE_CUDA
      if( SDM_check_cuda .or. SDM_use_cuda ) call sdm_gpu_finalize
#endif

   end subroutine ATMOS_PHY_MP_sdm_finalize

   !-----------------------------------------------------------------------------
   !> totals of the coalescence over the run (all processes) in the LOG: the pairs whose events were capped by the
   !> multiplicities and the collisions lost by the cap (the collision deficit), and the substeps of
   !> SDM_coalescence_substep = "adaptive"
   subroutine ATMOS_PHY_MP_sdm_coalescence_report
      use mpi
      use scale_prc, only: &
         PRC_LOCAL_COMM_WORLD
      use m_sdm_coalescence, only: &
         sdm_coales_stats
      real(DP) :: stats(5), total(4), largest
      integer :: ierr

      stats(:) = sdm_coales_stats(:)
#ifdef SCALE_CUDA
      if( SDM_use_cuda ) call sdm_gpu_coalescence_stats( stats )
#endif
      call MPI_Allreduce( stats(1:4), total, 4, MPI_DOUBLE_PRECISION, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
      call MPI_Allreduce( stats(5), largest, 1, MPI_DOUBLE_PRECISION, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )

      LOG_NEWLINE
      LOG_INFO("ATMOS_PHY_MP_sdm_coalescence_report",*) 'Coalescence over the run (all processes)'
      LOG_INFO_CONT(*) 'pairs capped by the multiplicities : ', total(1)
      LOG_INFO_CONT(*) 'collisions lost by the cap         : ', total(2)
      if( coal_substep ) then
         LOG_INFO_CONT(*) 'steps of a cell with substeps      : ', total(3)
         LOG_INFO_CONT(*) 'substeps beyond the first         : ', total(4)
         LOG_INFO_CONT(*) 'largest substeps of a cell        : ', nint(largest)
      endif

   end subroutine ATMOS_PHY_MP_sdm_coalescence_report

   !-----------------------------------------------------------------------------
   !> Cloud Microphysics
   !-----------------------------------------------------------------------------
   subroutine ATMOS_PHY_MP_sdm_tendency( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, &
      DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, &
      TEMP, PRES, Qdry, CPtot, CVtot, CCN, dt, TIME_DOend, &
      GRID_FZ, GRID_FX, GRID_FY, &
      DENS_t, MOMZ_t, RHOU_t, RHOV_t, RHOT_t, RHOQ_t, &
      EVAPORATE, SFLX_rain, SFLX_snow )
      use scale_file_history, only: &
         FILE_HISTORY_reg, FILE_HISTORY_query, FILE_HISTORY_put
      use scale_comm_cartesC, only: &
         COMM_vars_init, &
         COMM_vars8_init
      use m_sdm_common, only: &
         nt => num_threads, &
         INVALID, &
         INVALID_POS
      use m_sdm_idutil, only: &
         get_particle_cell_index
      use m_sdm_sd2fluid, only: &
         sdm_sd2qhqcqr,sdm_sd2nhncnr,sdm_sd2nsd
      use m_sdm_condensation_water, only: &
         sdm_is_activated
      use scale_const, only: &
         CONST_PI, CONST_DWATR
      use m_sdm_file, only: &
         sdm_history_create, &
         sdm_history_check_blocks, &
         sdm_history_write, &
         sdm_history_close
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      implicit none

      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      integer,  intent(in) :: KA1, KS1, KE1
      integer,  intent(in) :: IA1, IS1, IE1
      integer,  intent(in) :: JA1, JS1, JE1
      ! current states of prognostic variables
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: MOMZ(KA,IA,JA)
      real(RP), intent(in) :: MOMX(KA,IA,JA)
      real(RP), intent(in) :: MOMY(KA,IA,JA)
      real(RP), intent(in) :: RHOT(KA,IA,JA)
      real(RP), intent(in) :: QTRC(KA,IA,JA,QA_MP)
      ! diagnostic variables
      real(RP), intent(in) :: TEMP(KA,IA,JA), PRES(KA,IA,JA)
      real(RP), intent(in) :: Qdry(KA,IA,JA)
      real(RP), intent(in) :: CPtot(KA,IA,JA)
      real(RP), intent(in) :: CVtot(KA,IA,JA)
      real(RP), intent(in) :: CCN(KA,IA,JA)
      real(DP), intent(in) :: dt
      logical,  intent(in) :: TIME_DOend  !< finish program in this step?
      ! coordinates
      real(RP), intent(in) :: GRID_FZ(0:KA1), GRID_FX(0:IA1), GRID_FY(0:JA1)
      ! tendency
      real(RP), intent(out) :: DENS_t(KA,IA,JA)
      real(RP), intent(out) :: MOMZ_t(KA,IA,JA)
      real(RP), intent(out) :: RHOU_t(KA,IA,JA)
      real(RP), intent(out) :: RHOV_t(KA,IA,JA)
      real(RP), intent(out) :: RHOT_t(KA,IA,JA)
      real(RP), intent(out) :: RHOQ_t(KA,IA,JA,QA_MP)

      real(RP), intent(out) :: EVAPORATE(KA,IA,JA)   !---- evaporated cloud number concentration [/m3]
      real(RP), intent(out) :: SFLX_rain(IA,JA)      !! rain flux at surface (used in land and urban model)
      real(RP), intent(out) :: SFLX_snow(IA,JA)      !! snow flux at surface (used in land and urban model)

      integer :: num_cloud_droplets

      integer :: itemid
      integer :: itemid_snd
      integer :: itemid_qh, itemid_qc, itemid_qr, itemid_qhyd
      integer :: itemid_nh, itemid_nc, itemid_nr
      logical :: do_puthist
      logical :: do_puthist_snd
      logical :: do_puthist_qh, do_puthist_qc, do_puthist_qr, do_puthist_qhyd
      logical :: do_puthist_nh, do_puthist_nc, do_puthist_nr
      logical :: gpu_hydro    ! QH, QC, QR, QHYD, NH, NC, NR and SND computed on the GPU
      logical :: need_blocks  ! history needs the SDs in the CPU block layout

      integer  :: n, i, j, k         ! index

      integer :: sdnum_t ! number of super droplets (truncated unnecessary buffer)
      integer :: interv, interv_z, interv_x, interv_y
      integer :: sst_t, sen_t
      integer :: KSB, KEB, ISB, IEB, JSB, JEB
      integer :: dim
      real(RP) :: CDF(KA1), CDF2(KA1)

      real(RP) :: ivolumeB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: DENSB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: SNDB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QHB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QCB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QRB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NHB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NCB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NRB(KS2:KE2,IS2:IE2,JS2:JE2)

      !---------------------------------------------------------------------------

      LOG_PROGRESS(*) 'atmosphere / physics / microphysics / SDM'

      call FILE_HISTORY_reg( 'SD',   'Super Droplets', '', itemid, ndims=0)
      call FILE_HISTORY_reg( 'SND',  'SD Number Density',  'num/kg', itemid_snd)
      call FILE_HISTORY_reg( 'QH_sd',   'mixing ratio of haze water',  'kg/kg', itemid_qh)
      call FILE_HISTORY_reg( 'QC_sd',   'mixing ratio of cloud water',  'kg/kg', itemid_qc)
      call FILE_HISTORY_reg( 'QR_sd',   'mixing ratio of rain water',  'kg/kg', itemid_qr)
      call FILE_HISTORY_reg( 'NH_sd',   'Haze droplets Number Density',  'num/kg', itemid_nh)
      call FILE_HISTORY_reg( 'NC_sd',   'Cloud droplets Number Density',  'num/kg', itemid_nc)
      call FILE_HISTORY_reg( 'NR_sd',   'Rain droplets Number Density',  'num/kg', itemid_nr)
      call FILE_HISTORY_reg( 'QHYD_sd', 'mixing ratio of liquid water and ice in SDM',  'kg/kg', itemid_qhyd)

      call FILE_HISTORY_query( itemid,      & ! [IN]
         do_puthist   )                       ! [OUT]
      call FILE_HISTORY_query( itemid_snd,  & ! [IN]
         do_puthist_snd   )                   ! [OUT]
      call FILE_HISTORY_query( itemid_qh,   & ! [IN]
         do_puthist_qh   )                    ! [OUT]
      call FILE_HISTORY_query( itemid_qc,   & ! [IN]
         do_puthist_qc   )                    ! [OUT]
      call FILE_HISTORY_query( itemid_qr,   & ! [IN]
         do_puthist_qr   )                    ! [OUT]
      call FILE_HISTORY_query( itemid_qhyd, & ! [IN]
         do_puthist_qhyd   )                  ! [OUT]
      call FILE_HISTORY_query( itemid_nh,   & ! [IN]
         do_puthist_nh   )                    ! [OUT]
      call FILE_HISTORY_query( itemid_nc,   & ! [IN]
         do_puthist_nc   )                    ! [OUT]
      call FILE_HISTORY_query( itemid_nr,   & ! [IN]
         do_puthist_nr   )                    ! [OUT]

      ! the CPU version works on host arrays
      !$acc update host(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, TEMP, PRES, Qdry, CPtot, CVtot) &
      !$acc        if_present if(.not. gpu_resident)

      call copy_variables( &
         DENS, MOMZ, MOMX, MOMY, RHOT, QTRC(:,:,:,I_QV:I_QV), Qdry, TEMP, PRES, CPtot, CVtot, &
         DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1(:,:,:,I_QV:I_QV), Qdry1, TEMP1, PRES1, CPtot1, CVtot1 )

      if( flag_first_call ) then

         if( itemid > 0 ) call sdm_history_check_blocks( KE2-KS2+1, IE2-IS2+1, JE2-JS2+1 )

#ifdef SCALE_CUDA
         if( SDM_check_cuda .or. SDM_use_cuda ) then
            ! the free slots of the device blocks: the buffer of the CPU blocks below (bufsiz_s2c distributed
            ! over the whole height proportional to the air density, as CDF2), per cell of every level
            block
              real(DP) :: gpu_buf(KA1)
              real(DP) :: wsum
              wsum = 0.0_DP
              do k = KS1, KE1
                 wsum = wsum + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
              enddo
              gpu_buf(:) = 0.0_DP
              do k = KS1, KE1
                 gpu_buf(k) = real(bufsiz_s2c, DP) * ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) ) &
                            / wsum / real( (IE1-IS1+1) * (JE1-JS1+1), DP )
              enddo
              call sdm_gpu_set_buffer( gpu_buf, KA1 )
            end block
         endif
#endif

         ! the initial SDs are made from the fields on the host (on the device in the resident GPU mode, with
         ! the coefficients of their equilibrium radii from the host)
         !$acc update host(DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1) &
         !$acc        if(gpu_resident)

         call PROF_rapstart('MP_SDM_init', 2)

         if( SDM_INIT_Use_dens ) then

            CDF(1:KS1-1) = 0
            do k = KS1, KE1
               if( GRID_FZ(k) <= sdm_zupper ) then
                  CDF(k) = CDF(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
               else
                  CDF(k) = CDF(k-1)
               endif
            enddo
            if( CDF(KE1) /= 0 ) then
               CDF(1:KE1) = CDF(1:KE1) / CDF(KE1)
            endif
            CDF(KE1+1:KA1) = 1

            CDF2(1:KS1-1) = 0
            do k = KS1, KE1
               CDF2(k) = CDF2(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
            enddo
            if( CDF2(KE1) /= 0 ) then
               CDF2(1:KE1) = CDF2(1:KE1) / CDF2(KE1)
            endif
            CDF2(KE1+1:KA1) = 1

         else

            CDF(1:KS1-1) = 0
            do k = KS1, KE1
               if( GRID_FZ(k) <= sdm_zupper ) then
                  CDF(k) = CDF(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
               else
                  CDF(k) = CDF(k-1)
               endif
            enddo
            if( CDF(KE1) /= 0 ) then
               CDF(1:KE1) = CDF(1:KE1) / CDF(KE1)
            endif
            CDF(KE1+1:KA1) = 1

            CDF2(1:KS1-1) = 0
            do k = KS1, KE1
               CDF2(k) = CDF2(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
            enddo
            if( CDF2(KE1) /= 0 ) then
               CDF2(1:KE1) = CDF2(1:KE1) / CDF2(KE1)
            endif
            CDF2(KE1+1:KA1) = 1

         endif

         DZ = GRID_FZ(1) - GRID_FZ(0)
         DX = GRID_FX(1) - GRID_FX(0)
         DY = GRID_FY(1) - GRID_FY(0)

         do k = 1, nbz

            do j = 1, nby
               do i = 1, nbx
                  n = i + (j-1)*nbx + (k-1)*nbx*nby

                  interv_z = (KE1-KS1+1) / nbz
                  KSBA(n) = KS1 + interv_z * (k-1)
                  KEBA(n) = KS1 + interv_z * k - 1

                  interv_x = (IE1-IS1+1) / nbx
                  ISBA(n) = IS1 + interv_x * (i-1)
                  IEBA(n) = IS1 + interv_x * i - 1

                  interv_y = (JE1-JS1+1) / nby
                  JSBA(n) = JS1 + interv_y * (j-1)
                  JEBA(n) = JS1 + interv_y * j - 1

               enddo
            enddo
         enddo

         do n = 1, nb

            KSB = KSBA(n)
            OFFSET_Z(n) = GRID_FZ(KSB-1) + (KE2-KS2+1)/2 * DZ

            ISB = ISBA(n)
            OFFSET_X(n) = GRID_FX(ISB-1) + (IE2-IS2+1)/2 * DX

            JSB = JSBA(n)
            OFFSET_Y(n) = GRID_FY(JSB-1) + (JE2-JS2+1)/2 * DY

         enddo

         do k = 1, nbz
            do j = 1, nby
               do i = 1, nbx
                  n = i + (j-1)*nbx + (k-1)*nbx*nby

                  KSB = KSBA(n)
                  KEB = KEBA(n)

                  interv = nint(sdininum_s2c * ( CDF(KEB) - CDF(KSB-1) ) / (nbx*nby)) &
                     + nint(bufsiz_s2c * ( CDF2(KEB) - CDF2(KSB-1) ) / (nbx*nby))

                  if(n==1) then
                     sst(n) = 1
                  else
                     sst(n) = sen(n-1) + 1
                  endif
                  sen(n) = sst(n) + interv-1
                  if(n==nb) then
                     sen(n) = sdnum_s2c
                  endif
                  sen2(n) = sen(n)

               enddo
            enddo
         enddo

         if( flag_restart_in ) then
            call ATMOS_PHY_MP_sdm_restart_read

            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, i, k, sst_t, sen_t, sdnum_t)
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen(n)

               if( SDM_movement_use_int ) then
                  do k = sen_t, sst(n), -1
                     if( sdqk_s2c(k) /= INVALID_POS ) then
                        sen2(n) = k
                        exit
                     endif
                  enddo
                  sen_t = sen2(n)
                  sdnum_t = sen_t - sst_t + 1

                  i=0
                  do k = sst(n), sen2(n)
                     if( sdqk_s2c(k) /= INVALID_POS ) then
                        i = i + 1
                     endif
                  enddo
                  sdvnum(n) = i

                  call get_particle_cell_index(KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
                     sdnum_t, sdqk_s2c(sst_t:sen_t), sdqi_s2c(sst_t:sen_t), sdqj_s2c(sst_t:sen_t), &
                     idx(sst_t:sen_t) )

               else
                  do k = sen_t, sst(n), -1
                     if( sdrk_s2c(k) /= INVALID ) then
                        sen2(n) = k
                        exit
                     endif
                  enddo
                  sen_t = sen2(n)
                  sdnum_t = sen_t - sst_t + 1

                  i=0
                  do k = sst(n), sen2(n)
                     if( sdrk_s2c(k) /= INVALID ) then
                        i = i + 1
                     endif
                  enddo
                  sdvnum(n) = i

                  call get_particle_cell_index(KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
                     sdnum_t, sdrk_s2c(sst_t:sen_t), sdri_s2c(sst_t:sen_t), sdrj_s2c(sst_t:sen_t), &
                     idx(sst_t:sen_t) )
               endif
             enddo

         else
#ifdef SCALE_CUDA
          if( SDM_use_cuda .and. .not. SDM_check_cuda ) then
            call MP_sdm_gpu_mkinit( KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, GRID_FZ )
          else
#endif

            if( SDM_movement_use_int ) then
               call MP_sdm_mkinit_position_int(KA1,KS1,KE1,IA1,IS1,IE1,JA1,JS1,JE1,DENS1,QTRC1(:,:,:,I_QV),GRID_FZ,GRID_FX,GRID_FY, &
                  sdininum_s2c, sdm_zupper, sdnum_s2c, sdqk_s2c, sdqi_s2c, sdqj_s2c)
            else
               call MP_sdm_mkinit_position_rp(KA1,KS1,KE1,IA1,IS1,IE1,JA1,JS1,JE1,DENS1,QTRC1(:,:,:,I_QV),GRID_FZ,GRID_FX,GRID_FY, &
                  sdininum_s2c, sdm_zupper, sdnum_s2c, sdrk_s2c, sdri_s2c, sdrj_s2c)
            endif

            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, i, k, sst_t, sen_t, sdnum_t)
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen(n)

               if( SDM_movement_use_int ) then
                  do k = sen_t, sst(n), -1
                     if( sdqk_s2c(k) /= INVALID_POS ) then
                        sen2(n) = k
                        exit
                     endif
                  enddo
                  if( k==sst(n)-1 ) then
                     sen2(n) = k
                  endif
                  sen_t = sen2(n)
                  sdnum_t = sen_t - sst_t + 1

                  i=0
                  do k = sst(n), sen2(n)
                     if( sdqk_s2c(k) /= INVALID_POS ) then
                        i = i + 1
                     endif
                  enddo
                  sdvnum(n) = i

                  call get_particle_cell_index(KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
                     sdnum_t, sdqk_s2c(sst_t:sen_t), sdqi_s2c(sst_t:sen_t), sdqj_s2c(sst_t:sen_t), &
                     idx(sst_t:sen_t) )

               else
                  do k = sen_t, sst(n), -1
                     if( sdrk_s2c(k) /= INVALID ) then
                        sen2(n) = k
                        exit
                     endif
                  enddo
                  if( k==sst(n)-1 ) then
                     sen2(n) = k
                  endif
                  sen_t = sen2(n)
                  sdnum_t = sen_t - sst_t + 1

                  i=0
                  do k = sst(n), sen2(n)
                     if( sdrk_s2c(k) /= INVALID ) then
                        i = i + 1
                     endif
                  enddo
                  sdvnum(n) = i

                  call get_particle_cell_index(KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
                     sdnum_t, sdrk_s2c(sst_t:sen_t), sdri_s2c(sst_t:sen_t), sdrj_s2c(sst_t:sen_t), &
                     idx(sst_t:sen_t) )
               endif
             enddo

            if( SDM_FLAG_tracking ) then
               call MP_sdm_mkinit_id(sdnum_s2c, sdtrackid_s2c)
            endif

            call MP_sdm_mkinit_attribute( &
               KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1,   &
               DENS1(:,:,:), RHOT1(:,:,:), QTRC1(:,:,:,I_QV), &
               TEMP1(:,:,:), PRES1(:,:,:), Qdry1(:,:,:),      &
               GRID_FZ(:),                                    &
               sdm_sdnmlvol, sdm_inisdnc,                     &
               sdnum_s2c, sdnumasl_s2c,                       &
               idx(:),                                        &
               sdn_s2c(:),sdr_s2c(:), sdasl_s2c(:)            )

            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, i, j, sst_t, sen_t, sdnum_t)
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               i=0
               if( SDM_movement_use_int ) then
                  !OCL SIMD
                  do j = sst_t, sen_t
                     if(sdn_s2c(j)==0) then
                        sdqk_s2c(j) = INVALID_POS
                        sdqi_s2c(j) = INVALID_POS
                        sdqj_s2c(j) = INVALID_POS
                        i = i + 1
                     endif
                  end do
               else
                  !OCL SIMD
                  do j = sst_t, sen_t
                     if(sdn_s2c(j)==0) then
                        sdrk_s2c(j) = INVALID
                        sdri_s2c(j) = INVALID
                        sdrj_s2c(j) = INVALID
                        i = i + 1
                     endif
                  end do
               endif
               sdvnum(n) = sdvnum(n) - i

            enddo
#ifdef SCALE_CUDA
          endif
#endif

         end if

         n = maxval( sen - sst + 1 )

         allocate( is_activated(sdnum_s2c) )
         allocate( is_activated_t(n,nt) )
         allocate( pwork_t_rp(n,nt) )
         ! the fall velocity is not set for invalid super-droplets, but the advection reads it for them
         pwork_t_rp(:,:) = 0.0_RP_MP
         if( SDM_movement_use_int ) then
            allocate( pwork_t_ip(n,nt) )
         endif
         allocate( coales_pair_t(n,nt) )

         I_COMM_DENS_SDM = 1
         I_COMM_VEL_SDM(ZDIR)    = 2
         I_COMM_VEL_SDM(XDIR)    = 3
         I_COMM_VEL_SDM(YDIR)    = 4
         I_COMM_DVEL_SDM(1,ZDIR) = 1
         I_COMM_DVEL_SDM(2,ZDIR) = 2
         I_COMM_DVEL_SDM(1,XDIR) = 3
         I_COMM_DVEL_SDM(2,XDIR) = 4
         I_COMM_DVEL_SDM(1,YDIR) = 5
         I_COMM_DVEL_SDM(2,YDIR) = 6

         call COMM_vars_init( "DENS_SDM", DENS1(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir=recv_dir )
         !call COMM_vars8_init((/"VELZ_SDM", "VELX_SDM", "VELY_SDM"/), RWORK(:,:,:,:), I_COMM_VEL_SDM(:), gid=gid)
         call COMM_vars8_init( "VELZ_SDM", RWORK(:,:,:,ZDIR), I_COMM_VEL_SDM(ZDIR), gid=gid )
         call COMM_vars8_init( "VELX_SDM", RWORK(:,:,:,XDIR), I_COMM_VEL_SDM(XDIR), gid=gid )
         call COMM_vars8_init( "VELY_SDM", RWORK(:,:,:,YDIR), I_COMM_VEL_SDM(YDIR), gid=gid )

         call PROF_rapend('MP_SDM_init', 2)

      endif

      ! in the resident GPU mode QH, QC, QR, QHYD, NH, NC, NR and SND are computed on the GPU and the
      ! SDs of the SD history are selected there (MP_sdm_gpu_history_write); otherwise the outputs
      ! use the SDs in the CPU block layout and their activation
      gpu_hydro = .false.
#ifdef SCALE_CUDA
      gpu_hydro = SDM_use_cuda .and. gpu_loaded
#endif
      need_blocks = .not. gpu_hydro .and. ( do_puthist &
                   .or. do_puthist_qh .or. do_puthist_qc .or. do_puthist_qr .or. do_puthist_qhyd &
                   .or. do_puthist_snd .or. do_puthist_nh .or. do_puthist_nc .or. do_puthist_nr )
      if( do_puthist .or. do_puthist_snd .or. do_puthist_qh .or. &
         do_puthist_qc .or. do_puthist_qr .or. do_puthist_qhyd .or. &
         do_puthist_nh .or. do_puthist_nc .or. do_puthist_nr ) then

         call PROF_rapstart('MP_SDM_history', 2)

         if( need_blocks ) then
         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(TEMPB, num_cloud_droplets)
         do n = 1, nb

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            TEMPB(:,:,:) = TEMP1(KSB:KEB,ISB:IEB,JSB:JEB)

            call sdm_is_activated( &
               dim, TEMPB(:,:,:),                                              & ! [IN]
               sdnum_t, sdnumasl_s2c,                                          & ! [IN]
               idx(sst_t:sen_t), sdr_s2c(sst_t:sen_t),sdasl_s2c(sst_t:sen_t),  & ! [IN]
               aslmw(:), aslion(:),                                            & ! [IN]
               is_activated(sst_t:sen_t), num_cloud_droplets )                   ! [OUT]

         enddo
         endif

         if( do_puthist ) then

            call FILE_HISTORY_put( itemid, 1.0_RP )
            ! the SD file uses NetCDF directly: here only after the output worker (the SD history of
            ! the resident GPU mode is written by the worker itself)
            if( flag_first_history_output .or. .not. gpu_hydro ) call FILE_aio_wait

            if( flag_first_history_output ) then

               call sdm_history_create(fid, SDM_HISTORY_BASENAME, SDM_HISTORY_REAL_DATATYPE, &
                  SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, SDM_movement_use_int, SDM_FLAG_tracking, sdnum_s2c, sdnumasl_s2c, aslmw, aslion, aslrho, &
                  nb, dz, dx, dy, offset_z, offset_x, offset_y,(KE1-KS1+1)*(IE1-IS1+1)*(JE1-JS1+1))

            endif

#ifdef SCALE_CUDA
            if( gpu_hydro ) then
               call MP_sdm_gpu_history_write
            else
#endif
            if( SDM_movement_use_int ) then
               call sdm_history_write(fid,sdnum_s2c,sdnumasl_s2c,sdqk_s2c,sdqi_s2c,sdqj_s2c,sdn_s2c,sdr_s2c,sdasl_s2c, &
                  SDM_FLAG_tracking, sdtrackid_s2c, &
                  is_activated, SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, &
                  nb, sst, sen)
            else
               call sdm_history_write(fid,sdnum_s2c,sdnumasl_s2c,sdrk_s2c,sdri_s2c,sdrj_s2c,sdn_s2c,sdr_s2c,sdasl_s2c, &
                  SDM_FLAG_tracking, sdtrackid_s2c, &
                  is_activated, SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, &
                  nb, sst, sen)
            endif
#ifdef SCALE_CUDA
            endif
#endif

            if( TIME_DOend ) then
               call FILE_aio_wait
               call sdm_history_close(fid)
            endif

            if( flag_first_history_output ) then
               flag_first_history_output = .false.
            endif

         endif

         if( do_puthist_qh .or. do_puthist_qc .or. do_puthist_qr .or. do_puthist_qhyd ) then
#ifdef SCALE_CUDA
          if( gpu_hydro ) then
            !$acc host_data use_device(DENS1, TEMP1, RWORK)
            call sdm_gpu_hydrometeors( DENS1, TEMP1, sdm_rqc2qr, aslion(1), aslmw(1), CONST_PI, CONST_DWATR, RWORK )
            !$acc end host_data
            call FILE_HISTORY_put_wrap( itemid_qh, RWORK(:,:,:,1), on_device=.true. )
            call FILE_HISTORY_put_wrap( itemid_qc, RWORK(:,:,:,2), on_device=.true. )
            call FILE_HISTORY_put_wrap( itemid_qr, RWORK(:,:,:,3), on_device=.true. )
            !$acc parallel loop async collapse(3) default(present)
            do j = JS1, JE1
               do i = IS1, IE1
                  do k = KS1, KE1
                     RWORK(k,i,j,1) = RWORK(k,i,j,1) + RWORK(k,i,j,2) + RWORK(k,i,j,3)
                  enddo
               enddo
            enddo
            call FILE_HISTORY_put_wrap( itemid_qhyd, RWORK(:,:,:,1), on_device=.true. )
          else
#endif
            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
            !$omp private(ivolumeB, DENSB, QHB, QCB, QRB )
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               KSB = KSBA(n)
               KEB = KEBA(n)
               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)
               dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

               DENSB(:,:,:) = DENS1(KSB:KEB,ISB:IEB,JSB:JEB)
               ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_sd2qhqcqr( &
                  dim, DENSB(:,:,:), ivolumeB(:,:,:),                                                      & ! [IN]
                  sdnum_t,                                                                                 & ! [IN]
                  idx(sst_t:sen_t), sdn_s2c(sst_t:sen_t), sdr_s2c(sst_t:sen_t), is_activated(sst_t:sen_t), & ! [IN]
                  sdm_rqc2qr,                                                                              & ! [IN]
                  QHB(:,:,:), QCB(:,:,:), QRB(:,:,:) )                                                       ! [OUT]

               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = QHB(:,:,:)
               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = QCB(:,:,:)
               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,3) = QRB(:,:,:)

            enddo

            call FILE_HISTORY_put_wrap( itemid_qh, RWORK(:,:,:,1) )
            call FILE_HISTORY_put_wrap( itemid_qc, RWORK(:,:,:,2) )
            call FILE_HISTORY_put_wrap( itemid_qr, RWORK(:,:,:,3) )

            !$omp parallel do collapse(2) OMP_SCHEDULE_ &
            !$omp private(k,i,j)
            do j = JS1, JE1
               do i = IS1, IE1
                  do k = KS1, KE1
                     RWORK(k,i,j,1) = RWORK(k,i,j,1) + RWORK(k,i,j,2) + RWORK(k,i,j,3)
                  enddo
               enddo
            enddo

            call FILE_HISTORY_put_wrap( itemid_qhyd, RWORK(:,:,:,1) )
#ifdef SCALE_CUDA
          endif
#endif
         endif

#ifdef SCALE_CUDA
         if( gpu_hydro .and. ( do_puthist_nh .or. do_puthist_nc .or. do_puthist_nr .or. do_puthist_snd ) ) then
            !$acc host_data use_device(DENS1, TEMP1, HWORK)
            call sdm_gpu_numbers( DENS1, TEMP1, sdm_rqc2qr, aslion(1), aslmw(1), HWORK )
            !$acc end host_data
            if( do_puthist_nh .or. do_puthist_nc .or. do_puthist_nr ) then
               call FILE_HISTORY_put_wrap( itemid_nh, HWORK(:,:,:,1), on_device=.true. )
               call FILE_HISTORY_put_wrap( itemid_nc, HWORK(:,:,:,2), on_device=.true. )
               call FILE_HISTORY_put_wrap( itemid_nr, HWORK(:,:,:,3), on_device=.true. )
            endif
            if( do_puthist_snd ) call FILE_HISTORY_put_wrap( itemid_snd, HWORK(:,:,:,4), on_device=.true. )
         endif
#endif

         if( ( do_puthist_nh .or. do_puthist_nc .or. do_puthist_nr ) .and. .not. gpu_hydro ) then

            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
            !$omp private(ivolumeB, DENSB, NHB, NCB, NRB)
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               KSB = KSBA(n)
               KEB = KEBA(n)
               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)
               dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

               DENSB(:,:,:) = DENS1(KSB:KEB,ISB:IEB,JSB:JEB)
               ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_sd2nhncnr( &
                  dim, DENSB(:,:,:), ivolumeB(:,:,:),                                                      & ! [IN]
                  sdnum_t,                                                                                 & ! [IN]
                  idx(sst_t:sen_t), sdn_s2c(sst_t:sen_t), sdr_s2c(sst_t:sen_t), is_activated(sst_t:sen_t), & ! [IN]
                  sdm_rqc2qr,                                                                              & ! [IN]
                  NHB(:,:,:), NCB(:,:,:), NRB(:,:,:) )                                                       ! [OUT]

               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = NHB(:,:,:)
               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = NCB(:,:,:)
               RWORK(KSB:KEB,ISB:IEB,JSB:JEB,3) = NRB(:,:,:)

            enddo

            call FILE_HISTORY_put_wrap( itemid_nh, RWORK(:,:,:,1) )
            call FILE_HISTORY_put_wrap( itemid_nc, RWORK(:,:,:,2) )
            call FILE_HISTORY_put_wrap( itemid_nr, RWORK(:,:,:,3) )

         endif

         if( do_puthist_snd .and. .not. gpu_hydro ) then

            !$omp parallel do OMP_SCHEDULE_SDM_ &
            !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
            !$omp private(ivolumeB, DENSB, SNDB )
            do n = 1, nb

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               KSB = KSBA(n)
               KEB = KEBA(n)
               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)
               dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

               DENSB(:,:,:) = DENS1(KSB:KEB,ISB:IEB,JSB:JEB)
               ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_sd2nsd( &
                  dim, DENSB(:,:,:), ivolumeB(:,:,:), & ! [IN]
                  sdnum_t, idx(sst_t:sen_t),          & ! [IN]
                  SNDB(:,:,:) )                         ! [OUT]

               RWORK(KSB:KEB,ISB:IEB,JSB:JEB, 1) = SNDB(:,:,:)

            enddo

            call FILE_HISTORY_put_wrap( itemid_snd, RWORK(:,:,:,1) )

         endif

         call PROF_rapend('MP_SDM_history', 2)

      endif

      !== run SDM at future ==!

      if( SDM_movement_use_int ) then
         call MP_sdm_adjustment_ipos( &
            KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, &
            DENS1(:,:,:), MOMZ1(:,:,:), MOMX1(:,:,:), MOMY1(:,:,:), RHOT1(:,:,:), QTRC1(:,:,:,:), &
            TEMP1(:,:,:), PRES1(:,:,:), Qdry1(:,:,:), CPtot1(:,:,:), CVtot1(:,:,:), dt, &
            GRID_FZ(:), GRID_FX(:), GRID_FY(:), ivolume(:,:,:),   &
            SFLX_rain1(:,:), &
            sdnum_s2c, sdnumasl_s2c, &
            sdqk_s2c(:), sdqi_s2c(:), sdqj_s2c(:), idx, &
            sdn_s2c(:), sdr_s2c(:), sdasl_s2c(:), sdtrackid_s2c )
      else
         call MP_sdm_adjustment( &
            KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, &
            DENS1(:,:,:), MOMZ1(:,:,:), MOMX1(:,:,:), MOMY1(:,:,:), RHOT1(:,:,:), QTRC1(:,:,:,:), &
            TEMP1(:,:,:), PRES1(:,:,:), Qdry1(:,:,:), CPtot1(:,:,:), CVtot1(:,:,:), dt, &
            GRID_FZ(:), GRID_FX(:), GRID_FY(:), ivolume(:,:,:),   &
            SFLX_rain1(:,:), &
            sdnum_s2c, sdnumasl_s2c, &
            sdrk_s2c(:), sdri_s2c(:), sdrj_s2c(:), idx, &
            sdn_s2c(:), sdr_s2c(:), sdasl_s2c(:), sdtrackid_s2c )
      endif

      call calculate_tendency( &
         DENS, MOMZ, MOMX, MOMY, RHOT, QTRC(:,:,:,I_QV), Qdry, TEMP, PRES, CPtot, CVtot, &
         DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1(:,:,:,I_QV), Qdry1, TEMP1, PRES1, CPtot1, CVtot1, SFLX_rain1, &
         dt, &
         DENS_t, MOMZ_t, RHOU_t, RHOV_t, RHOQ_t(:,:,:,I_QV), RHOT_t, SFLX_rain, SFLX_snow )

      !$acc update device(DENS_t, MOMZ_t, RHOU_t, RHOV_t, RHOT_t, RHOQ_t, EVAPORATE, SFLX_rain, SFLX_snow) &
      !$acc        if_present if(.not. gpu_resident)

      if( flag_first_call ) flag_first_call = .false.

      return
   end subroutine ATMOS_PHY_MP_sdm_tendency

   subroutine copy_variables( &
      DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, Qdry, TEMP, PRES, CPtot, CVtot, &
      DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QTRC1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1 )
      use scale_tracer
      use scale_atmos_grid_cartesC_index, only: &
         KA,IA,JA, &
         KAG,IAL,JAL, &
         KSG, KEG, ISL, IEL, JSL, JEL
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_3Dto2Dtopology
      use scale_atmos_thermodyn, only: &
         ATMOS_THERMODYN_specific_heat
      use scale_atmos_diagnostic, only: &
         ATMOS_DIAGNOSTIC_get_therm_rhot
      use scale_prc, only: &
         PRC_abort
      implicit none
      real(RP) :: DENS(:,:,:)
      real(RP) :: MOMZ(:,:,:)
      real(RP) :: MOMX(:,:,:)
      real(RP) :: MOMY(:,:,:)
      real(RP) :: RHOT(:,:,:)
      real(RP) :: QTRC(:,:,:,:)
      real(RP) :: Qdry(:,:,:)
      real(RP) :: TEMP(:,:,:)
      real(RP) :: PRES(:,:,:)
      real(RP) :: CPtot(:,:,:)
      real(RP) :: CVtot(:,:,:)
      real(RP) :: DENS1(:,:,:)
      real(RP) :: MOMZ1(:,:,:)
      real(RP) :: MOMX1(:,:,:)
      real(RP) :: MOMY1(:,:,:)
      real(RP) :: RHOT1(:,:,:)
      real(RP) :: QTRC1(:,:,:,:)
      real(RP) :: Qdry1(:,:,:)
      real(RP) :: TEMP1(:,:,:)
      real(RP) :: PRES1(:,:,:)
      real(RP) :: CPtot1(:,:,:)
      real(RP) :: CVtot1(:,:,:)

      integer :: k,i,j

      call PROF_rapstart('MP_SDM_copy_vars', 2)

      if( KA == size(DENS1,1) .and. IA == size(DENS1,2) .and. JA == size(DENS1,3) ) then

         !OCL ZFILL
         !$omp parallel do private(k,i,j) collapse(2) OMP_SCHEDULE_
         !$acc parallel loop async collapse(3) default(present) if(gpu_resident)
         do j = 1, JA
            do i = 1, IA
               do k = 1, KA
                  DENS1(k,i,j)   = DENS(k,i,j)
                  MOMZ1(k,i,j)   = MOMZ(k,i,j)
                  MOMX1(k,i,j)   = MOMX(k,i,j)
                  MOMY1(k,i,j)   = MOMY(k,i,j)
                  RHOT1(k,i,j)   = RHOT(k,i,j)
                  QTRC1(k,i,j,I_QV) = QTRC(k,i,j,I_QV)
                  Qdry1(k,i,j)   = Qdry(k,i,j)
                  CPtot1(k,i,j)  = CPtot(k,i,j)
                  CVtot1(k,i,j)  = CVtot(k,i,j)
                  TEMP1(k,i,j)   = TEMP(k,i,j)
                  PRES1(k,i,j)   = PRES(k,i,j)
               enddo
            enddo
         enddo

      else

         if( gpu_resident ) then
            LOG_ERROR("copy_variables",*) 'SDM_use_cuda does not support the vertical decomposition'
            call PRC_abort
         endif
         call gconv_3Dto2Dtopology( DENS,  I_COMM_DENS_GCONV, DENS1 )
         call gconv_3Dto2Dtopology( MOMZ,  I_COMM_MOMZ_GCONV, MOMZ1 )
         call gconv_3Dto2Dtopology( MOMX,  I_COMM_MOMX_GCONV, MOMX1 )
         call gconv_3Dto2Dtopology( MOMY,  I_COMM_MOMY_GCONV, MOMY1 )
         call gconv_3Dto2Dtopology( RHOT,  I_COMM_RHOT_GCONV, RHOT1 )
         call gconv_3Dto2Dtopology( QTRC(:,:,:,I_QV),    I_COMM_QV_GCONV, QTRC1(:,:,:,I_QV) )

         ! QA=1
         call ATMOS_THERMODYN_specific_heat( &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, 1, &
            QTRC1(:,:,:,I_QV:I_QV),                                        & ! (in)
            TRACER_MASS(I_QV:I_QV), TRACER_R(I_QV:I_QV), TRACER_CV(I_QV:I_QV), TRACER_CP(I_QV:I_QV), & ! (in)
            Qdry1(:,:,:), RWORK(:,:,:,1), CVtot1(:,:,:), CPtot1(:,:,:)     ) ! (out) ! RWORK1 => Rtot1

         call ATMOS_DIAGNOSTIC_get_therm_rhot( &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
            DENS1(:,:,:), RHOT1(:,:,:),                     & ! (in)
            RWORK(:,:,:,1), CVtot1(:,:,:), CPtot1(:,:,:),            & ! (in)
            RWORK(:,:,:,2), TEMP1(:,:,:), PRES1(:,:,:), RWORK(:,:,:,3) ) ! (out) ! RWORK2 => POTT1, RWORK3 =>EXNER1

      endif

      call PROF_rapend('MP_SDM_copy_vars', 2)

   end subroutine copy_variables

   subroutine calculate_tendency( &
      DENS, MOMZ, MOMX, MOMY, RHOT, QV, Qdry, TEMP, PRES, CPtot, CVtot, &
      DENS1, MOMZ1, MOMX1, MOMY1, RHOT1, QV1, Qdry1, TEMP1, PRES1, CPtot1, CVtot1, &
      SFLX_rain1, &
      dt, &
      DENS_t, MOMZ_t, RHOU_t, RHOV_t, RHOQV_t, RHOT_t, &
      SFLX_rain, SFLX_snow )
      use scale_atmos_grid_cartesC_index, only: &
         KA,KS,KE,IA,IS,IE,JA,JS,JE, &
         KAG,KSG,KEG,IAL,ISL,IEL,JAL,JSL,JEL, &
         Offset_i, Offset_j
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_2Dto3Dtopology
      use scale_prc, only: &
         PRC_abort
      implicit none
      real(RP) :: DENS(:,:,:)
      real(RP) :: MOMZ(:,:,:)
      real(RP) :: MOMX(:,:,:)
      real(RP) :: MOMY(:,:,:)
      real(RP) :: RHOT(:,:,:)
      real(RP) :: QV(:,:,:)
      real(RP) :: Qdry(:,:,:)
      real(RP) :: TEMP(:,:,:)
      real(RP) :: PRES(:,:,:)
      real(RP) :: CPtot(:,:,:)
      real(RP) :: CVtot(:,:,:)
      real(RP) :: DENS1(:,:,:)
      real(RP) :: MOMZ1(:,:,:)
      real(RP) :: MOMX1(:,:,:)
      real(RP) :: MOMY1(:,:,:)
      real(RP) :: RHOT1(:,:,:)
      real(RP) :: QV1(:,:,:)
      real(RP) :: Qdry1(:,:,:)
      real(RP) :: TEMP1(:,:,:)
      real(RP) :: PRES1(:,:,:)
      real(RP) :: CPtot1(:,:,:)
      real(RP) :: CVtot1(:,:,:)
      real(RP) :: SFLX_rain1(:,:)
      real(DP) :: dt
      real(RP) :: DENS_t(:,:,:)
      real(RP) :: MOMZ_t(:,:,:)
      real(RP) :: RHOU_t(:,:,:)
      real(RP) :: RHOV_t(:,:,:)
      real(RP) :: RHOQV_t(:,:,:)
      real(RP) :: RHOT_t(:,:,:)
      real(RP) :: SFLX_rain(:,:)
      real(RP) :: SFLX_snow(:,:)

      integer :: k,i,j

      call PROF_rapstart('MP_SDM_copy_vars', 2)

      if( KA == size(DENS1,1) .and. IA == size(DENS1,2) .and. JA == size(DENS1,3) ) then

         !OCL ZFILL
         !$omp parallel do private(k,i,j) collapse(2) OMP_SCHEDULE_
         !$acc parallel loop async collapse(3) default(present) if(gpu_resident)
         do j = 1, JA
            do i = 1, IA
               do k = 1, KA
                  DENS_t(k,i,j)  = ( DENS1(k,i,j) - DENS(k,i,j) ) / dt
                  MOMZ_t(k,i,j)  = ( MOMZ1(k,i,j) - MOMZ(k,i,j) ) / dt
                  RHOU_t(k,i,j)  = 0.0_RP
                  RHOV_t(k,i,j)  = 0.0_RP
                  RHOQV_t(k,i,j) = ( DENS1(k,i,j)*QV1(k,i,j) - DENS(k,i,j)*QV(k,i,j) ) / dt
                  RHOT_t(k,i,j)  = ( RHOT1(k,i,j) - RHOT(k,i,j) ) / dt
               enddo
            enddo
         enddo
         !$acc parallel loop async collapse(2) default(present) if(gpu_resident)
         do j = 1, JA
            do i = 1, IA
               SFLX_rain(i,j)    = SFLX_rain1(i,j)
               SFLX_snow(i,j)    = 0.0_RP
            enddo
         enddo

      else

         if( gpu_resident ) then
            LOG_ERROR("calculate_tendency",*) 'SDM_use_cuda does not support the vertical decomposition'
            call PRC_abort
         endif
         call gconv_2Dto3Dtopology( DENS1, I_COMM_DENS_t_GCONV,  DENS_t )
         call gconv_2Dto3Dtopology( MOMZ1, I_COMM_MOMZ_t_GCONV,  MOMZ_t )
         call gconv_2Dto3Dtopology( RHOT1, I_COMM_RHOT_t_GCONV,  RHOT_t )
         call gconv_2Dto3Dtopology( QV1,   I_COMM_RHOQV_t_GCONV, RHOQV_t )

         ! For temporal use
         ! SFLX_rain data is distributed among vertical processes
         SFLX_rain( Offset_i+ISL:OFFset_i+IEL, Offset_j+JSL:OFFset_j+JEL ) = SFLX_rain1(ISL:IEL,JSL:JEL)

         !OCL ZFILL
         !$omp parallel do private(k,i,j) collapse(2) OMP_SCHEDULE_
         do j = JS, JE
            do i = IS, IE
               do k = KS, KE
                  RHOQV_t(k,i,j) = ( DENS_t(k,i,j)*RHOQV_t(k,i,j) - DENS(k,i,j)*QV(k,i,j) ) / dt

                  DENS_t(k,i,j)  = ( DENS_t(k,i,j) - DENS(k,i,j) ) / dt
                  MOMZ_t(k,i,j)  = ( MOMZ_t(k,i,j) - MOMZ(k,i,j) ) / dt
                  RHOU_t(k,i,j)  = 0.0_RP
                  RHOV_t(k,i,j)  = 0.0_RP

                  RHOT_t(k,i,j)  = ( RHOT_t(k,i,j) - RHOT(k,i,j) ) / dt
               enddo
               SFLX_snow(i,j)     = 0.0_RP
            enddo
         enddo

      endif

      call PROF_rapend('MP_SDM_copy_vars', 2)

   end subroutine calculate_tendency

   subroutine FILE_HISTORY_put_wrap( itemid, var, on_device )
      use scale_atmos_grid_cartesC_index, only: &
         KA,IA,JA, &
         KAG,IAL,JAL
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_2dto3Dtopology
      use scale_file_history, only: &
         FILE_HISTORY_put
      implicit none
      integer, intent(in) :: itemid
      real(RP), intent(in) :: var(:,:,:)
      logical,  intent(in), optional :: on_device !< var was computed on the GPU (default: on the host)
      real(RP) :: var2(KA,IA,JA)
      logical  :: dev

      dev = .false.
      if ( present(on_device) ) dev = on_device
      ! FILE_HISTORY_put takes the device copy of a resident array: a var computed on the host is
      ! copied there first
      if ( .not. dev ) then
         !$acc update device(var) if_present
      endif

      if( KA == size(var,1) .and. IA == size(var,2) .and. JA == size(var,3) ) then
         call FILE_HISTORY_put( itemid, var(:,:,:) )
      elseif( KAG == size(var,1) .and. IAL == size(var,2) .and. JAL == size(var,3) ) then
         if ( dev ) then
            !$acc update host(var)
         endif
         call gconv_2Dto3Dtopology( var(:,:,:), 1, var2(:,:,:), .false. )
         call FILE_HISTORY_put( itemid, var2(:,:,:) )
      endif

   end subroutine FILE_HISTORY_put_wrap

   !-----------------------------------------------------------------------------

   subroutine MP_sdm_mkinit_position(KA,KS,KE,IA,IS,IE,JA,JS,JE,DENS,QV,GRID_FZ,GRID_FX,GRID_FY, &
      sdininum, sdm_zupper, sdnum, sdrk, sdri, sdrj)
      use scale_prc, only: &
         PRC_abort, &
         mype => PRC_myrank
      use m_sdm_random_mt, only: &
         RANDOM_uniform, &
         msize => MINSIZE_RANDOM_DP
      use m_sdm_common, only: &
         nt => num_threads, &
         tracking_id, &
         INVALID
      use m_sdm_qrandom, only: &
         QRANDOM_set_seed, &
         QRANDOM_uniform
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      use, intrinsic :: ieee_arithmetic

      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: QV(KA,IA,JA)
      real(RP), intent(in) :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)

      real(RP_MP), intent(in) :: sdininum
      real(RP_MP), intent(in) :: sdm_zupper   ! Upper limitaion of initial SDs position
      integer, intent(in)     :: sdnum
      real(RP_MP),intent(out)    :: sdrk(1:sdnum)
      real(RP_MP),intent(out)    :: sdri(1:sdnum)
      real(RP_MP),intent(out)    :: sdrj(1:sdnum)
      ! Work variables
      integer :: i, j, k, n, jj

      real(DP) :: RDZ
      real(DP), volatile :: fac, offset

      integer :: sdnum_t
      integer :: sdnumvalid_t
      real(RP_MP) :: sdininum_t
      integer :: sst_t, sen_t

      real(DP) :: sd_dtmp1(max(msize,ceiling(maxval(sen-sst+1)/2.0)*2),nt)
      integer(DP), allocatable :: seeds(:), seeds_save(:)

      integer :: KSB, KEB
      real(RP) :: CDF(KA)
      real(RP) :: CDFB(KS2-1:KE2)
      real(DP) :: alpha

      if( SDM_INIT_Use_dens ) then

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      else

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      endif

      RDZ = 1.0_DP / (GRID_FZ(1)-GRID_FZ(0))

      if( SDM_Use_qmc ) then
         allocate( seeds(nt), seeds_save(nt) )
         call QRANDOM_set_seed(4_8,2_8**32,seeds)
      endif

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, i, j, k, sst_t, sen_t, sdnum_t, sdininum_t, sdnumvalid_t, fac, offset, CDFB, KSB, KEB, alpha)
      do n = 1, nb

         i = 1
         !$ i=omp_get_thread_num() + 1

         sst_t = sst(n)
         sen_t = sen(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)

         CDFB(:) = CDF(KSB-1:KEB)
         if( ( CDFB(KE2) - CDFB(KS2-1) ) /= 0 ) then
            CDFB = ( CDFB - CDFB(KS2-1) ) / ( CDFB(KE2) - CDFB(KS2-1) )
         endif

         sdininum_t = sdininum*( CDF(KEB) - CDF(KSB-1) ) / (nbx*nby)
         sdnumvalid_t = nint(sdininum_t)

         if( SDM_Use_qmc ) then
            seeds_save(i) = seeds(i)
            call QRANDOM_uniform ( 4_8, 1_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         if( SDM_INIT_Use_dens ) then

            do j=sst_t,sst_t-1+sdnumvalid_t
               do k = KS2-1, KE2-1
                  if( CDFB(k) <= sd_dtmp1(j-sst_t+1,i) .and. CDFB(k+1) > sd_dtmp1(j-sst_t+1,i) ) then
                     exit
                  endif
               enddo
               alpha = ( sd_dtmp1(j-sst_t+1,i) - CDFB(k) ) / (CDFB(k+1)-CDFB(k))
               sd_dtmp1(j-sst_t+1,i) = ( (1.0_DP-alpha)*(k-KS2+1) + alpha*(k-KS2+2) ) / real(KE2-KS2+1,DP)
            enddo

         endif

         call ieee_set_rounding_mode(ieee_down)

         !fac = sdm_zupper * RDZ / nb
         fac = KE2-KS2+1
         offset = KS2-1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdrk(j) = fac * sd_dtmp1(j-sst_t+1,i) + offset
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdrk(j) = INVALID
         end do

         call ieee_set_rounding_mode(ieee_nearest)

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 2_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         call ieee_set_rounding_mode(ieee_down)

         fac = IE2-IS2+1
         offset = IS2-1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdri(j) = fac * sd_dtmp1(j-sst_t+1,i) + offset
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdri(j) = INVALID
         end do

         call ieee_set_rounding_mode(ieee_nearest)

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 3_8, seeds(i), sd_dtmp1(:,i), i )
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         call ieee_set_rounding_mode(ieee_down)

         fac = JE2-JS2+1
         offset = JS2-1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdrj(j) = fac * sd_dtmp1(j-sst_t+1,i) + offset
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdrj(j) = INVALID
         end do

         call ieee_set_rounding_mode(ieee_nearest)

      end do

      if( SDM_Use_qmc ) then
         deallocate( seeds, seeds_save )
      endif

   end subroutine MP_sdm_mkinit_position

   subroutine MP_sdm_mkinit_position_int(KA,KS,KE,IA,IS,IE,JA,JS,JE,DENS,QV,GRID_FZ,GRID_FX,GRID_FY, &
      sdininum, sdm_zupper, sdnum, sdqk, sdqi, sdqj)
      use scale_prc, only: &
         PRC_abort, &
         mype => PRC_myrank
      use m_sdm_random_mt, only: &
         RANDOM_uniform, &
         msize => MINSIZE_RANDOM_DP
      use m_sdm_common, only: &
         nt => num_threads, &
         tracking_id, &
         QG => QGRID, &
         INVALID => INVALID_POS
      use m_sdm_qrandom, only: &
         QRANDOM_set_seed, &
         QRANDOM_uniform
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: QV(KA,IA,JA)
      real(RP), intent(in) :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)

      real(RP_MP), intent(in) :: sdininum
      real(RP_MP), intent(in) :: sdm_zupper   ! Upper limitaion of initial SDs position
      integer, intent(in)     :: sdnum
      integer(IP_POS),intent(out)    :: sdqk(1:sdnum)
      integer(IP_POS),intent(out)    :: sdqi(1:sdnum)
      integer(IP_POS),intent(out)    :: sdqj(1:sdnum)
      ! Work variables
      integer :: i, j,k,  n

      real(DP) :: RDZ
      real(DP), volatile :: fac

      integer :: sdnum_t
      integer :: sdnumvalid_t
      real(RP_MP) :: sdininum_t
      integer :: sst_t, sen_t

      real(DP) :: sd_dtmp1(max(msize,ceiling(maxval(sen-sst+1)/2.0)*2),nt)
      integer(DP), allocatable :: seeds(:), seeds_save(:)

      integer :: KSB, KEB
      real(RP) :: CDF(KA)
      real(RP) :: CDFB(KS2-1:KE2)
      real(DP) :: alpha

      if( SDM_INIT_Use_dens ) then

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      else

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      endif

      RDZ = 1.0_DP / (GRID_FZ(1)-GRID_FZ(0))

      if( SDM_Use_qmc ) then
         allocate( seeds(nt), seeds_save(nt) )
         call QRANDOM_set_seed(4_8,2_8**32,seeds)
      endif

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, i, j, k, sst_t, sen_t, sdnum_t, sdininum_t, sdnumvalid_t, fac,  CDFB, KSB, KEB, alpha)
      do n = 1, nb

         i = 1
         !$ i=omp_get_thread_num() + 1

         sst_t = sst(n)
         sen_t = sen(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)

         CDFB(:) = CDF(KSB-1:KEB)
         if( ( CDFB(KE2) - CDFB(KS2-1) ) /= 0 ) then
            CDFB = ( CDFB - CDFB(KS2-1) ) / ( CDFB(KE2) - CDFB(KS2-1) )
         endif

         sdininum_t = sdininum*( CDF(KEB) - CDF(KSB-1) ) / (nbx*nby)
         sdnumvalid_t = nint(sdininum_t)

         if( SDM_Use_qmc ) then
            seeds_save(i) = seeds(i)
            call QRANDOM_uniform ( 4_8, 1_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         if( SDM_INIT_Use_dens ) then

            do j=sst_t,sst_t-1+nint(sdininum_t)
               do k = KS2-1, KE2-1
                  if( CDFB(k) <= sd_dtmp1(j-sst_t+1,i) .and. CDFB(k+1) > sd_dtmp1(j-sst_t+1,i) ) then
                     exit
                  endif
               enddo
               alpha = ( sd_dtmp1(j-sst_t+1,i) - CDFB(k) ) / (CDFB(k+1)-CDFB(k))
               sd_dtmp1(j-sst_t+1,i) = ( (1.0_DP-alpha)*(k-KS2+1) + alpha*(k-KS2+2) ) / real(KE2-KS2+1,DP)
            enddo

         endif

         !fac = sdm_zupper * RDZ / nb
         fac = KE2-KS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqk(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (KE2-KS2+1)/2 ) * QG )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqk(j) = INVALID
         end do

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 2_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         fac = IE2-IS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqi(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (IE2-IS2+1)/2 ) * QG )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqi(j) = INVALID
         end do

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 3_8, seeds(i), sd_dtmp1(:,i), i )
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         fac = JE2-JS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqj(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (JE2-JS2+1)/2 ) * QG )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqj(j) = INVALID
         end do

      end do

      if( SDM_Use_qmc ) then
         deallocate( seeds, seeds_save )
      endif

   end subroutine MP_sdm_mkinit_position_int

   subroutine MP_sdm_mkinit_position_rp(KA,KS,KE,IA,IS,IE,JA,JS,JE,DENS,QV,GRID_FZ,GRID_FX,GRID_FY, &
      sdininum, sdm_zupper, sdnum, sdqk, sdqi, sdqj)
      use scale_prc, only: &
         PRC_abort, &
         mype => PRC_myrank
      use m_sdm_random_mt, only: &
         RANDOM_uniform, &
         msize => MINSIZE_RANDOM_DP
      use m_sdm_common, only: &
         nt => num_threads, &
         tracking_id, &
         QG => QGRID, &
         INVALID
      use m_sdm_qrandom, only: &
         QRANDOM_set_seed, &
         QRANDOM_uniform
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: QV(KA,IA,JA)
      real(RP), intent(in) :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)

      real(RP_MP), intent(in) :: sdininum
      real(RP_MP), intent(in) :: sdm_zupper   ! Upper limitaion of initial SDs position
      integer, intent(in)     :: sdnum
      real(RP_MP),intent(out)    :: sdqk(1:sdnum)
      real(RP_MP),intent(out)    :: sdqi(1:sdnum)
      real(RP_MP),intent(out)    :: sdqj(1:sdnum)
      ! Work variables
      integer :: i, j,k,  n

      real(DP) :: RDZ
      real(DP), volatile :: fac

      integer :: sdnum_t
      integer :: sdnumvalid_t
      real(RP_MP) :: sdininum_t
      integer :: sst_t, sen_t

      real(DP) :: sd_dtmp1(max(msize,ceiling(maxval(sen-sst+1)/2.0)*2),nt)
      integer(DP), allocatable :: seeds(:), seeds_save(:)

      integer :: KSB, KEB
      real(RP) :: CDF(KA)
      real(RP) :: CDFB(KS2-1:KE2)
      real(DP) :: alpha

      if( SDM_INIT_Use_dens ) then

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      else

         CDF(1:KS-1) = 0
         do k = KS, KE
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE) /= 0 ) then
            CDF(1:KE) = CDF(1:KE) / CDF(KE)
         endif
         CDF(KE+1:KA) = 1

      endif

      RDZ = 1.0_DP / (GRID_FZ(1)-GRID_FZ(0))

      if( SDM_Use_qmc ) then
         allocate( seeds(nt), seeds_save(nt) )
         call QRANDOM_set_seed(4_8,2_8**32,seeds)
      endif

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, i, j, k, sst_t, sen_t, sdnum_t, sdininum_t, sdnumvalid_t, fac,  CDFB, KSB, KEB, alpha)
      do n = 1, nb

         i = 1
         !$ i=omp_get_thread_num() + 1

         sst_t = sst(n)
         sen_t = sen(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)

         CDFB(:) = CDF(KSB-1:KEB)
         if( ( CDFB(KE2) - CDFB(KS2-1) ) /= 0 ) then
            CDFB = ( CDFB - CDFB(KS2-1) ) / ( CDFB(KE2) - CDFB(KS2-1) )
         endif

         sdininum_t = sdininum*( CDF(KEB) - CDF(KSB-1) ) / (nbx*nby)
         sdnumvalid_t = nint(sdininum_t)

         if( SDM_Use_qmc ) then
            seeds_save(i) = seeds(i)
            call QRANDOM_uniform ( 4_8, 1_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         if( SDM_INIT_Use_dens ) then

            do j=sst_t,sst_t-1+nint(sdininum_t)
               do k = KS2-1, KE2-1
                  if( CDFB(k) <= sd_dtmp1(j-sst_t+1,i) .and. CDFB(k+1) > sd_dtmp1(j-sst_t+1,i) ) then
                     exit
                  endif
               enddo
               alpha = ( sd_dtmp1(j-sst_t+1,i) - CDFB(k) ) / (CDFB(k+1)-CDFB(k))
               sd_dtmp1(j-sst_t+1,i) = ( (1.0_DP-alpha)*(k-KS2+1) + alpha*(k-KS2+2) ) / real(KE2-KS2+1,DP)
            enddo

         endif

         !fac = sdm_zupper * RDZ / nb
         fac = KE2-KS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqk(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (KE2-KS2+1)/2 ) * QG, RP_MP )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqk(j) = INVALID
         end do

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 2_8, seeds(i), sd_dtmp1(:,i), i )
            seeds(i) = seeds_save(i)
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         fac = IE2-IS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqi(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (IE2-IS2+1)/2 ) * QG, RP_MP )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqi(j) = INVALID
         end do

         if( SDM_Use_qmc ) then
            call QRANDOM_uniform ( 4_8, 3_8, seeds(i), sd_dtmp1(:,i), i )
         else
            call RANDOM_uniform(sd_dtmp1(:,i),i)
         endif

         fac = JE2-JS2+1
         !! valid super-droplets
         do j=sst_t,sst_t-1+sdnumvalid_t
            sdqj(j) = floor( ( fac * sd_dtmp1(j-sst_t+1,i) - (JE2-JS2+1)/2 ) * QG, RP_MP )
         end do
         !! invalid super-droplets
         do j=sst_t+sdnumvalid_t,sen_t
            sdqj(j) = INVALID
         end do

      end do

      if( SDM_Use_qmc ) then
         deallocate( seeds, seeds_save )
      endif

   end subroutine MP_sdm_mkinit_position_rp

   subroutine MP_sdm_mkinit_id(sdnum, sdtrackid)
      use scale_prc, only: &
         PRC_abort, &
         mype => PRC_myrank
      use m_sdm_common, only: &
         tracking_id
      integer, intent(in)     :: sdnum
      type(tracking_id), intent(inout) :: sdtrackid
      ! Work variables
      integer :: j, n
      integer :: sdnum_t
      integer :: sst_t, sen_t

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, j, sst_t, sen_t)
      do n = 1, nb

         sst_t = sst(n)
         sen_t = sen2(n)

         do j=sst_t,sen_t
            sdtrackid%id(j)=j
            sdtrackid%irank(j)=mype
            sdtrackid%prank(j)=mype
         end do

         do j=sen_t+1, sen(n)
            sdtrackid%id(j)=-1
            sdtrackid%irank(j)=mype
            sdtrackid%prank(j)=mype
         end do

      end do

   end subroutine MP_sdm_mkinit_id

   !> The aerosol of the initial SDs (namelist PARAM_ATMOS_PHY_MP_SDM_aerosol): sets aslmw, aslion and aslrho,
   !> returns the parameters of the 2-mode log-normal distribution of ammonium sulfate, the parameter alpha of the
   !> proposal distribution of the aerosol radius (MP_sdm_aerosol_tables; 1: uniform in log r), the points of its
   !> tables and the rounding of the multiplicities
   subroutine MP_sdm_aerosol_setup( alpha, nmesh, rounding_mode, &
                                    n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, sgm2_amsul, &
                                    rmax_amsul, rmin_amsul )
      use scale_prc, only: &
         PRC_abort
      use m_sdm_common, only: &
         mass_amsul, &
         ion_amsul, &
         rho_amsul, &
         n1_amsul_zanten, &
         n2_amsul_zanten, &
         rb1_amsul_zanten, &
         rb2_amsul_zanten, &
         sgm1_amsul_zanten, &
         sgm2_amsul_zanten, &
         rmax_amsul_zanten, &
         rmin_amsul_zanten
      real(DP),               intent(out) :: alpha  ! proposal distribution: 0 that of the aerosol, 1 uniform in log r
      integer,                intent(out) :: nmesh  ! points of the tables of the proposal distribution
      character(len=H_SHORT), intent(out) :: rounding_mode ! nearest or stochastic
      real(DP),               intent(out) :: n1_amsul, n2_amsul      !! [1/m3]
      real(DP),               intent(out) :: rb1_amsul, rb2_amsul    !! [m]
      real(DP),               intent(out) :: sgm1_amsul, sgm2_amsul  !! [-]
      real(DP),               intent(out) :: rmax_amsul, rmin_amsul  !! [m]

      integer :: ierr

      NAMELIST / PARAM_ATMOS_PHY_MP_SDM_aerosol / &
         aerosol_type, &
         alpha, &
         nmesh, &
         rounding_mode, &
         n1, &
         n2, &
         rb1, &
         rb2, &
         sgm1, &
         sgm2, &
         rmax, &
         rmin, &
         mass, &
         ion, &
         rho

      alpha = 1.0_DP
      nmesh = 1001
      rounding_mode = "nearest"

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_PHY_MP_SDM_aerosol,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("MP_sdm_mkinit",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("MP_sdm_mkinit",*) 'Not appropriate names in namelist PARAM_ATMOS_PHY_MP_SDM_aerosol. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_PHY_MP_SDM_aerosol)

      if( alpha < 0.0_DP .or. alpha > 1.0_DP .or. nmesh < 2 ) then
         LOG_ERROR("MP_sdm_mkinit",*) 'alpha must be in [0, 1] and nmesh at least 2 (PARAM_ATMOS_PHY_MP_SDM_aerosol)'
         call PRC_abort
      endif

      if( aerosol_type == "VZ2011" ) then

         aslmw(1) = mass_amsul
         aslion(1) = ion_amsul
         aslrho(1) = rho_amsul

         n1_amsul   = n1_amsul_zanten
         n2_amsul   = n2_amsul_zanten
         rb1_amsul  = rb1_amsul_zanten
         rb2_amsul  = rb2_amsul_zanten
         sgm1_amsul = sgm1_amsul_zanten
         sgm2_amsul = sgm2_amsul_zanten
         rmax_amsul = rmax_amsul_zanten
         rmin_amsul = rmin_amsul_zanten

      elseif( aerosol_type == "USER" ) then

         aslmw(1) = mass
         aslion(1) = ion
         aslrho(1) = rho

         n1_amsul   = n1
         n2_amsul   = n2
         rb1_amsul  = rb1
         rb2_amsul  = rb2
         sgm1_amsul = sgm1
         sgm2_amsul = sgm2
         rmax_amsul = rmax
         rmin_amsul = rmin

      endif

      return
   end subroutine MP_sdm_aerosol_setup

   !> The proposal distribution of the aerosol radius for alpha < 1 (Matsushima et al., 2023, Sect. 3.2): the
   !> Wasserstein barycenter of the 2-mode log-normal distribution in log r (truncated to [rmin, rmax]) and the
   !> uniform distribution with the weights 1 - alpha and alpha, whose quantile function is the same combination
   !> of their quantile functions. On nmesh points x of log r: cdf, its
   !> cumulative distribution, and dist, its density (alpha = 0: the log-normal density divided by n1 + n2).
   !> The CDF of the log-normal distribution comes from erf; the density is its derivative with respect to the
   !> quantile of the proposal distribution (second order, first order at the ends), both interpolated linearly
   !> to x as in the supplement of the paper (Note_on_new_initialization.ipynb).
   subroutine MP_sdm_aerosol_tables( alpha, nmesh, n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, &
                                     sgm2_amsul, rmax_amsul, rmin_amsul, x, cdf, dist )
      use m_sdm_common, only: &
         one_pi
      real(DP), intent(in)  :: alpha
      integer,  intent(in)  :: nmesh
      real(DP), intent(in)  :: n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, sgm2_amsul
      real(DP), intent(in)  :: rmax_amsul, rmin_amsul
      real(DP), intent(out) :: x(nmesh), cdf(nmesh), dist(nmesh)

      real(DP) :: xmin, xmax, m1, m2, ls1, ls2, fmin, fmax, s, t, slope, pi
      real(DP) :: f(nmesh), q(nmesh), fq(nmesh)
      integer  :: k, l

      xmin = log(rmin_amsul)
      xmax = log(rmax_amsul)
      m1  = log(rb1_amsul)
      m2  = log(rb2_amsul)
      ls1 = log(sgm1_amsul)
      ls2 = log(sgm2_amsul)
      pi  = ONE_PI
      do k = 1, nmesh
         x(k) = (k-1) / real(nmesh-1, DP) * (log(rmax_amsul)-log(rmin_amsul)) + log(rmin_amsul)
      enddo

      ! CDF of the log-normal distribution on [xmin, xmax]
      fmin = lognormal_cdf( xmin )
      fmax = lognormal_cdf( xmax )
      do k = 1, nmesh
         f(k) = ( lognormal_cdf( x(k) ) - fmin ) / ( fmax - fmin )
      enddo

      if( alpha == 0.0_DP ) then
         cdf(:) = f(:)
         do k = 1, nmesh
            dist(k) = ( n1_amsul * exp( - ( x(k) - m1 )**2 / (2.0_DP * ls1**2) ) / (sqrt(2.0_DP*pi)*ls1) &
                      + n2_amsul * exp( - ( x(k) - m2 )**2 / (2.0_DP * ls2**2) ) / (sqrt(2.0_DP*pi)*ls2) ) &
                    / (n1_amsul+n2_amsul)
         enddo
         return
      endif

      ! the quantile of the proposal distribution at the levels f
      do k = 1, nmesh
         q(k) = (1.0_DP-alpha)*x(k) + alpha * ( xmin + f(k)*(xmax-xmin) )
      enddo
      ! df/dq
      do k = 2, nmesh-1
         t = q(k+1) - q(k)
         s = q(k) - q(k-1)
         fq(k) = ( s*s*f(k+1) + (t*t-s*s)*f(k) - t*t*f(k-1) ) / (s*t*(s+t))
      enddo
      fq(1)     = ( f(2) - f(1) ) / ( q(2) - q(1) )
      fq(nmesh) = ( f(nmesh) - f(nmesh-1) ) / ( q(nmesh) - q(nmesh-1) )
      ! at the points x (q increases; the end values beyond its range)
      l = 1
      do k = 1, nmesh
         if( x(k) <= q(1) ) then
            cdf(k)  = f(1)
            dist(k) = fq(1)
         elseif( x(k) >= q(nmesh) ) then
            cdf(k)  = f(nmesh)
            dist(k) = fq(nmesh)
         else
            do while( q(l+1) <= x(k) )
               l = l + 1
            enddo
            slope   = ( f(l+1) - f(l) ) / ( q(l+1) - q(l) )
            cdf(k)  = slope * ( x(k) - q(l) ) + f(l)
            slope   = ( fq(l+1) - fq(l) ) / ( q(l+1) - q(l) )
            dist(k) = slope * ( x(k) - q(l) ) + fq(l)
         endif
      enddo

      return
   contains
      real(DP) function lognormal_cdf( y )
         real(DP), intent(in) :: y
         lognormal_cdf = ( 0.5_DP*(1.0_DP+erf((y-m1)/(sqrt(2.0_DP)*ls1)))*n1_amsul &
                         + 0.5_DP*(1.0_DP+erf((y-m2)/(sqrt(2.0_DP)*ls2)))*n2_amsul ) / (n1_amsul+n2_amsul)
      end function lognormal_cdf
   end subroutine MP_sdm_aerosol_tables

   subroutine MP_sdm_mkinit_attribute( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      DENS, RHOT, QV, &
      TEMP, PRES, Qdry, &
      GRID_FZ, &
      sdm_sdnmlvol,     &
      sdm_inisdnc,      &
      sdnum, sdnumasl,  &
      idx, &
      sdn,sdr, sdasl )
      use mpi
      use scale_prc, only: &
         PRC_abort, &
         mype => PRC_myrank, &
         PRC_IsMaster, &
         PRC_masterrank, &
         PRC_LOCAL_COMM_WORLD
      use m_sdm_random_mt, only: &
         random_uniform, &
         msize => MINSIZE_RANDOM_DP
      use m_sdm_condensation_water, only: &
         sdm_condevp_mkinit
      use m_sdm_common, only: &
         nt => num_threads, &
         mass_amsul, &
         ion_amsul, &
         rho_amsul, &
         n1_amsul_zanten, &
         n2_amsul_zanten, &
         rb1_amsul_zanten, &
         rb2_amsul_zanten, &
         sgm1_amsul_zanten, &
         sgm2_amsul_zanten, &
         rmax_amsul_zanten, &
         rmin_amsul_zanten, &
         one_pi, &
         INVALID
      use m_sdm_qrandom, only: &
         QRANDOM_set_seed, &
         QRANDOM_uniform
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      implicit none

      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: RHOT(KA,IA,JA)
      real(RP), intent(in) :: QV(KA,IA,JA)
      real(RP), intent(in) :: TEMP(KA,IA,JA), PRES(KA,IA,JA)
      real(RP), intent(in) :: Qdry(KA,IA,JA)
      real(RP), intent(in) :: GRID_FZ(0:KA)

      real(RP_MP), intent(in) :: sdm_sdnmlvol ! Normal volume for number concentration of super droplets
      real(RP_MP), intent(in) :: sdm_inisdnc  ! Initial number of super droplets per sdm_sdnmlvol
      integer, intent(in)     :: sdnum
      integer, intent(in)     :: sdnumasl
      integer(IP_IDX), intent(in) :: idx(sdnum)
      integer(IP_ND),intent(out) :: sdn(1:sdnum)
      real(RP_MP),intent(out)    :: sdr(1:sdnum)
      real(RP_MP),intent(out)    :: sdasl(1:sdnum*sdnumasl)

      ! Work variables
      integer :: iexced(nb)
      integer :: k, n, i, j

      real(DP) :: n0                            ! number of real droplets per unit volume and per aerosol radius
      real(DP) :: dry_r                         ! aerosol radius
      real(DP) :: delta1, delta2
      real(DP) :: sdn_max(nb), sdn_min(nb)       ! temporary
      real(DP) :: check
      ! parameter for 3mode log-normal distribution of aerosol
      real(DP)  :: n1_amsul                                  !! [1/m3]
      real(DP)  :: n2_amsul
      real(DP)  :: n3_nacl
      real(DP)  :: rb1_amsul                                 !! [m]
      real(DP)  :: rb2_amsul
      real(DP)  :: rb3_nacl
      real(DP)  :: sgm1_amsul                                !! [-]
      real(DP)  :: sgm2_amsul
      real(DP)  :: sgm3_nacl
      real(DP)  :: rmax_amsul                                !! [m]
      real(DP)  :: rmax_nacl
      real(DP)  :: rmin_amsul
      real(DP)  :: rmin_nacl
      character(len=H_SHORT) :: rounding_mode ! nearest or stochastic

      ! factorization
      integer(DP) :: fac_aero

      integer :: ierr

      integer :: sdnum_t
      integer :: sst_t, sen_t
      integer :: KSB, KEB, ISB, IEB, JSB, JEB
      integer :: dim

      real(RP) :: QVB(KS2:KE2,IS2:IE2,JS2:JE2), QdryB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2), PRESB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(DP) :: sd_dtmp1(max(msize,ceiling(maxval(sen-sst+1)/2.0)*2),nt)
      real(DP) :: sdn_tmp(maxval(sen-sst+1),nt)

      real(RP) :: CDF(KA)
      real(RP) :: CDFB(KS2-1:KE2)
      real(RP) :: DENSB(KS2:KE2)
      real(RP) :: DENS50

      ! proposal distribution of the aerosol radius (MP_sdm_aerosol_tables)
      real(DP) :: sd_alpha ! 1: uniform in log r
      integer :: nmesh  ! number of meshes in lookup tables
      real(DP), allocatable :: x(:), dist(:)
      real(DP), allocatable :: dcdf(:)
      integer :: l
      integer :: m, m1, m2
      real(DP) :: val, alpha, r
      integer(DP), allocatable :: seeds(:)

      !---------------------------------------------------------------------

      call MP_sdm_aerosol_setup( sd_alpha, nmesh, rounding_mode, &
                                 n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, sgm2_amsul, &
                                 rmax_amsul, rmin_amsul )

      fac_aero  = 10_8**12 ! [g to pg]

      CDF(1:KS-1) = 0
      do k = KS, KE
         if( GRID_FZ(k) <= sdm_zupper ) then
            CDF(k) = CDF(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
         else
            CDF(k) = CDF(k-1)
         endif
      enddo
      if( CDF(KE) /= 0 ) then
         CDF(1:KE) = CDF(1:KE) / CDF(KE)
      endif
      CDF(KE+1:KA) = 1

      do k = KS-1, KE-1
         if( CDF(k) <= 0.5_RP .and. CDF(k+1) > 0.5_RP ) then
            exit
         endif
      enddo
      if( k <= KE-1 ) then
         alpha = ( 0.5_RP - CDF(k) ) / (CDF(k+1)-CDF(k))
         DENS50 = (1.0_DP-alpha)*ATMOS_REFSTATE1D_DENS(k) + alpha*ATMOS_REFSTATE1D_DENS(k+1)
      endif

      !! check muliplicity
      if( IP_ND==SP ) then
         check=2.0_RP_MP**31.0_RP_MP
      elseif( IP_ND==DP ) then
         check=2.0_RP_MP**63.0_RP_MP
      endif

      if( SDM_Use_qmc ) then
         allocate( seeds(nt) )
         call QRANDOM_set_seed(4_8,2_8**32,seeds)
      endif

      if( sd_alpha < 1.0_DP ) then

         allocate( x(nmesh), dcdf(nmesh), dist(nmesh) )
         call MP_sdm_aerosol_tables( sd_alpha, nmesh, n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, &
                                     sgm2_amsul, rmax_amsul, rmin_amsul, x, dcdf, dist )

         !### Aerosol mass, muliplicity ###!
         sdn_max(:) = 0.0_DP
         sdn_min(:) = 0.0_DP
         iexced(:) = 0
         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, sst_t, sen_t, sdnum_t ) &
         !$omp private(i,j,k,delta1,delta2,dry_r,n0) &
         !$omp private(l, m, m1, m2, r, val, alpha) &
         !$omp private(KSB, KEB, DENSB)
         do n = 1, nb

            i = 1
            !$ i=omp_get_thread_num() + 1

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)

            if( SDM_Use_qmc ) then
               call QRANDOM_uniform ( 4_8, 4_8, seeds(i), sd_dtmp1(:,i), i )
            else
               call RANDOM_uniform(sd_dtmp1(:,i),i)
            endif

            if( SDM_INIT_Use_dens ) then
               DENSB(:) = ATMOS_REFSTATE1D_DENS(KSB:KEB)
            else
               DENSB(:) = DENS50
            endif

            !OCL SIMD
            do j = sst_t, sen_t
               k = mod( idx(j), (KE2-KS2+1) )
               if( k==0 ) then
                  k = KE2
               else
                  k = k - 1 + KS2
               endif

               !### (NH4)2SO4 [g] ###!

               ! binary search
               m1 = 1
               m2 = nmesh
               do m = 1, ceiling(log(real(nmesh))/log(2.0))
                  l = int(m1+(m2-m1)/2)
                  if( sd_dtmp1(j-sst_t+1,i) >= dcdf(l) ) then
                     m1 = l
                  else
                     m2 = l
                  endif
               enddo
               l = m1

               ! linear interpolation
               alpha = (sd_dtmp1(j-sst_t+1,i)-dcdf(l))/(dcdf(l+1)-dcdf(l))
               val =  (1.0_DP - alpha)*x(l) + alpha*x(l+1)

               ! transform to dry radius
               dry_r = exp(val)

               sdasl(j) = 4.0_RP / 3.0_RP * ONE_PI                 &
                  * (dry_r*dry_r*dry_r) * rho_amsul * fac_aero
               !! n0(log(dry_r)) [m-3]
               !! 2-mode log-noraml distribution for ammonium sulfate
               delta1 = log(dry_r) - log(rb1_amsul)
               delta1 = -(delta1*delta1)                             &
                  /(2.0_DP*log(sgm1_amsul)*log(sgm1_amsul))
               delta2 = log(dry_r) - log(rb2_amsul)
               delta2 = -(delta2*delta2)                             &
                  /(2.0_DP*log(sgm2_amsul)*log(sgm2_amsul))
               n0 = (n1_amsul*exp(delta1))                           &
                  /(sqrt(2.0_DP*ONE_PI)*log(sgm1_amsul))  &
                  + (n2_amsul*exp(delta2))                           &
                  /(sqrt(2.0_DP*ONE_PI)*log(sgm2_amsul))
               !! number per unit volume and per aerosol species
               delta1 = real(sdm_inisdnc,kind=DP) /real(sdm_sdnmlvol,kind=DP) * DENSB(k) / DENS50
               delta1 = delta1/real(sdnumasl,kind=DP)

               !! proposal distribution
               r = val
               ! search index: the interval of x that holds r
               l = min( int( ( r - log(rmin_amsul) ) * (nmesh-1) / (log(rmax_amsul)-log(rmin_amsul)) ) + 1, nmesh-1 )
               alpha = (r-x(l))/(x(l+1)-x(l))
               val =  (1.0_DP -alpha)*dist(l) + alpha*dist(l+1)
               delta2 = val

               if( sd_alpha == 0.0_DP ) then
                  delta2 = n0/(n1_amsul+n2_amsul)
               endif

               !! muliplicity ( weight )
               sdn_tmp(j-sst_t+1,i) = n0/(delta1*delta2)
            enddo

            sdn_max(n) = maxval(sdn_tmp(1:sdnum_t,i))
            sdn_min(n) = minval(sdn_tmp(1:sdnum_t,i))
            if( sdn_max(n) >= check-1 ) then
               iexced(n) = -1
            endif

            if( rounding_mode == "stochastic") then
               call RANDOM_uniform(sd_dtmp1(:,i),i)

               !OCL SIMD
               do j = sst_t, sen_t
                  if( sdn_tmp(j-sst_t+1,i) < check - 1 ) then
                     ! stochastic rounding: up with the probability of the fraction
                     sdn(j) = int( sdn_tmp(j-sst_t+1,i), kind=DP )
                     if( sdn_tmp(j-sst_t+1,i) - sdn(j) >=  1.0_DP - sd_dtmp1(j-sst_t+1,i) ) then
                        sdn(j) = sdn(j) + 1
                     endif
                  end if
               enddo

            elseif( rounding_mode == "nearest") then

               !OCL SIMD
               do j = sst_t, sen_t
                  if( sdn_tmp(j-sst_t+1,i) < check - 1 ) then
                     sdn(j) = nint( sdn_tmp(j-sst_t+1,i), kind=DP )
                  end if
               enddo

            endif

            do j = sen_t+1, sen2(n)
               sdn(j) = 0
            enddo

         end do

         deallocate( x, dcdf, dist )

      else

         !### Aerosol mass, muliplicity ###!
         sdn_max(:) = 0.0_DP
         iexced(:) = 0
         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, sst_t, sen_t, sdnum_t ) &
         !$omp private(i,j,k,delta1,delta2,dry_r,n0) &
         !$omp private(KSB, KEB, DENSB)
         do n = 1, nb

            i = 1
            !$ i=omp_get_thread_num() + 1

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)

            if( SDM_Use_qmc ) then
               call QRANDOM_uniform ( 4_8, 4_8, seeds(i), sd_dtmp1(:,i), i )
            else
               call RANDOM_uniform(sd_dtmp1(:,i),i)
            endif

            if( SDM_INIT_Use_dens ) then
               DENSB(:) = ATMOS_REFSTATE1D_DENS(KSB:KEB)
            else
               DENSB(:) = DENS50
            endif

            !OCL SIMD
            do j = sst_t, sen_t
               k = mod( idx(j), (KE2-KS2+1) )
               if( k==0 ) then
                  k = KE2
               else
                  k = k - 1 + KS2
               endif

               !### (NH4)2SO4 [g] ###!
               delta1 = log(rmax_amsul) - log(rmin_amsul)
               dry_r  = exp( log(rmin_amsul)+delta1*sd_dtmp1(j-sst_t+1,i) )
               sdasl(j) = 4.0_RP / 3.0_RP * ONE_PI                 &
                  * (dry_r*dry_r*dry_r) * rho_amsul * fac_aero
               !! n0(log(dry_r)) [m-3]
               !! 2-mode log-noraml distribution for ammonium sulfate
               delta1 = log(dry_r) - log(rb1_amsul)
               delta1 = -(delta1*delta1)                             &
                  /(2.0_DP*log(sgm1_amsul)*log(sgm1_amsul))
               delta2 = log(dry_r) - log(rb2_amsul)
               delta2 = -(delta2*delta2)                             &
                  /(2.0_DP*log(sgm2_amsul)*log(sgm2_amsul))
               n0 = (n1_amsul*exp(delta1))                           &
                  /(sqrt(2.0_DP*ONE_PI)*log(sgm1_amsul))  &
                  + (n2_amsul*exp(delta2))                           &
                  /(sqrt(2.0_DP*ONE_PI)*log(sgm2_amsul))
               !! number per unit volume and per aerosol species
               delta1 = real(sdm_inisdnc,kind=DP) / real(sdm_sdnmlvol,kind=DP) * DENSB(k) / DENS50
               delta1 = delta1/real(sdnumasl,kind=DP)
               !! continuous uniform distribution
               delta2 = 1.0_DP/(log(rmax_amsul)-log(rmin_amsul))
               !! muliplicity
               sdn_tmp(j-sst_t+1,i) = n0/(delta1*delta2)
            enddo

            sdn_max(n) = maxval(sdn_tmp(1:sdnum_t,i))
            sdn_min(n) = minval(sdn_tmp(1:sdnum_t,i))
            if( sdn_max(n) >= check-1 ) then
               iexced(n) = -1
            endif

            if( rounding_mode == "stochastic") then
               call RANDOM_uniform(sd_dtmp1(:,i),i)

               !OCL SIMD
               do j = sst_t, sen_t
                  if( sdn_tmp(j-sst_t+1,i) < check - 1 ) then
                     ! stochastic rounding: up with the probability of the fraction
                     sdn(j) = int( sdn_tmp(j-sst_t+1,i), kind=DP )
                     if( sdn_tmp(j-sst_t+1,i) - sdn(j) >=  1.0_DP - sd_dtmp1(j-sst_t+1,i) ) then
                        sdn(j) = sdn(j) + 1
                     endif
                  end if
               enddo

            elseif( rounding_mode == "nearest") then

               !OCL SIMD
               do j = sst_t, sen_t
                  if( sdn_tmp(j-sst_t+1,i) < check - 1 ) then
                     sdn(j) = nint( sdn_tmp(j-sst_t+1,i), kind=DP )
                  end if
               enddo

            endif

            do j = sen_t+1, sen2(n)
               sdn(j) = 0
            enddo

         end do

      endif

      LOG_INFO("MP_sdm_mkinit",*) "maximum / minimum number of droplets (multiplicity) :", maxval(sdn_max), minval(sdn_min)
      if( minval(iexced)<0 ) then
         LOG_ERROR("MP_sdm_mkinit",*) "number of droplets exceeds upper range of",IP_ND,"byte integer"
         call PRC_abort
      end if

      !### ( at only condensation/evaporation process ) ###!
      if( MP_do_condensation ) then

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(QVB, TEMPB, PRESB, QdryB)
         do n = 1, nb

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            QVB  (:,:,:) = QV(KSB:KEB,ISB:IEB,JSB:JEB)
            TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
            PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)
            QdryB(:,:,:) = Qdry(KSB:KEB,ISB:IEB,JSB:JEB)

            call sdm_condevp_mkinit( &
               dim, QVB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:),QdryB(:,:,:), & ! [IN]
               sdnum_t, sdnumasl, idx(sst_t:sen_t), sdasl(sst_t:sen_t),  & ! [IN]
               aslmw(:), aslion(:),                                      & ! [IN]
               sdr(sst_t:sen_t) )                                          ! [OUT]

            do j = sen_t+1, sen2(n)
               sdr(j) = 0
            enddo

         enddo

      else

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, sst_t, sen_t, sdnum_t, i, j )
         do n = 1, nb

            i = 1

            sst_t = sst(n)
            sen_t = sen(n)
            sdnum_t = sen_t - sst_t + 1

            do j = sst_t, sen_t
               sdr(j) = 0.0_RP
            enddo

         enddo

      endif

      if( SDM_Use_qmc ) then
         deallocate( seeds )
      endif

      return

   end subroutine MP_sdm_mkinit_attribute

   !-----------------------------------------------------------------------------
   subroutine MP_sdm_adjustment( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, &
      TEMP, PRES, Qdry, CPtot, CVtot, dt, &
      GRID_FZ, GRID_FX, GRID_FY, ivolume,   &
      SFLX_rain,  &
      sdnum, sdnumasl,  &
      sdrk, sdri, sdrj, idx, &
      sdn, sdr, sdasl,  &
      sdtrackid )
      use scale_comm_cartesC, only: &
         COMM_vars8, COMM_vars, &
         COMM_wait
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_3Dto2Dtopology
      use scale_tracer
      use scale_atmos_thermodyn, only: &
         ATMOS_THERMODYN_specific_heat
      use scale_atmos_diagnostic, only: &
         ATMOS_DIAGNOSTIC_get_therm_rhot
      use m_sdm_common, only: &
         !INVALID, &
         nt => num_threads, &
         INVALID => INVALID_POS, &
         QG => QGRID
      use m_sdm_idutil, only: &
         get_particle_cell_index
      use m_sdm_sd2fluid, only: &
         sdm_sd2rhow, sdm_sd2rhow_reduction, sdm_sd2rhow_scaling, &
         sdm_flag_cloudy_grids
      use m_sdm_condensation_water, only: &
         sdm_condevp, sdm_condevp_calc_coef, sdm_condevp_calc_evolution, &
         sdm_condevp_update, sdm_is_activated
      use m_sdm_coalescence, only: &
         sdm_coales_preparation, sdm_coales_rp
      use m_sdm_motion, only: &
         sdm_getvz, sdm_getvz_fac, sdm_momtrans, &
         particle_advection_cgrid_dci1_rk2_rp_b1, &
         particle_advection_cgrid_dci2_rk2_rp, &
         particle_advection_cgrid_dci2_rk2_rp_b1, &
         get_velocity, get_derivative_of_velocity
      use m_sdm_boundary, only: &
         sdm_boundary
#ifdef SCALE_CUDA
      use scale_const, only: &
         CONST_PI, CONST_DWATR
      use m_sdm_common, only: &
         INVALID_RP => INVALID
#endif
      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE

      real(RP), intent(inout) :: DENS(KA,IA,JA)
      real(RP), intent(inout) :: MOMZ(KA,IA,JA)
      real(RP), intent(inout) :: MOMX(KA,IA,JA)
      real(RP), intent(inout) :: MOMY(KA,IA,JA)
      real(RP), intent(inout) :: RHOT(KA,IA,JA)
      real(RP), intent(inout) :: QTRC(KA,IA,JA,QA_MP)
      real(RP), intent(inout) :: TEMP(KA,IA,JA), PRES(KA,IA,JA)
      real(RP), intent(inout) :: Qdry(KA,IA,JA)
      real(RP), intent(inout) :: CPtot(KA,IA,JA)
      real(RP), intent(inout) :: CVtot(KA,IA,JA)

      real(DP), intent(in)  :: dt
      real(RP), intent(in)  :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)
      real(RP), intent(in)  :: ivolume(KA,IA,JA)

      real(RP), intent(out) :: SFLX_rain(IA,JA)! precipitation rate and accumlation [m]

      integer, intent(in)   :: sdnum, sdnumasl

      real(RP_MP), intent(inout)     :: sdrk(1:sdnum)
      real(RP_MP), intent(inout)     :: sdri(1:sdnum)
      real(RP_MP), intent(inout)     :: sdrj(1:sdnum)
      integer(IP_IDX), intent(inout) :: idx(sdnum)

      integer(IP_ND), intent(inout) :: sdn(1:sdnum)
      real(RP_MP), intent(inout)    :: sdr(1:sdnum)
      real(RP_MP), intent(inout)    :: sdasl(1:sdnum*sdnumasl)
      type(tracking_id), intent(inout) :: sdtrackid

      ! thread local variables
      integer :: sdnum_t ! number of super droplets (truncated unnecessary buffer)
      real(RP)    :: DENSB(KS2:KE2,IS2:IE2,JS2:JE2), QdryB(KS2:KE2,IS2:IE2,JS2:JE2), QVB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2), PRESB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: rhowB(KS2:KE2,IS2:IE2,JS2:JE2,2)
      real(RP)    :: ivolumeB(KS2:KE2,IS2:IE2,JS2:JE2), iareaB(IS2:IE2,JS2:JE2)
      real(RP)    :: SFLX_rainB(IS2:IE2,JS2:JE2)

      integer,  parameter :: BHALO=1
      real(RP_MP) :: VELZB(KS2-BHALO-1:KE2+BHALO,IS2-BHALO:IE2+BHALO,JS2-BHALO:JE2+BHALO)
      real(RP_MP) :: DVELZB(KS2-BHALO-1:KE2+BHALO,IS2-BHALO:IE2+BHALO,JS2-BHALO:JE2+BHALO,2)
      real(RP_MP) :: VELXB(IS2-BHALO-1:IE2+BHALO,KS2-BHALO:KE2+BHALO,JS2-BHALO:JE2+BHALO)
      real(RP_MP) :: DVELXB(IS2-BHALO-1:IE2+BHALO,KS2-BHALO:KE2+BHALO,JS2-BHALO:JE2+BHALO,2)
      real(RP_MP) :: VELYB(JS2-BHALO-1:JE2+BHALO,KS2-BHALO:KE2+BHALO,IS2-BHALO:IE2+BHALO)
      real(RP_MP) :: DVELYB(JS2-BHALO-1:JE2+BHALO,KS2-BHALO:KE2+BHALO,IS2-BHALO:IE2+BHALO,2)

      logical     :: flag_cloudy((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1))
      integer     :: num_cloud_droplets
      integer     :: sort_freq((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1) ! number of super-droplets in each grid
      integer     :: sort_tag((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1)  ! accumulated number of super-droplets in each grid
      integer     :: num_merged

      real(RP_MP) :: SS_grid(KS2:KE2,IS2:IE2,JS2:JE2), eq_a_grid(KS2:KE2,IS2:IE2,JS2:JE2), dtivfdk_grid(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: rhow_t((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1, 2)

      integer :: pb, sdnum_t2, sst_tb, sen_tb
      integer,parameter :: blocksize = 1024

      real(RP) :: DZ, DX, DY
      integer :: sst_t, sen_t
      integer :: KSB, KEB
      integer :: ISB, IEB
      integer :: JSB, JEB
      integer :: dim
      integer :: t, n, k, i, j
#ifdef SCALE_CUDA
      integer         :: gpu_ncompared, gpu_ndiffer
      integer(8)      :: gpu_maxdiff
      real(RP_MP)     :: gpu_max_rel_r
      real(RP)        :: gpu_max_rel_rhow
      real(DP)        :: gpu_n0, gpu_n1, gpu_m0, gpu_m1, cpu_n0, cpu_n1, cpu_m0, cpu_m1
      integer(8)      :: gpu_events
#endif

      ! Calculate super-droplets process. (order: adjustment->tendency )
      !   1 : motion of super-droplets (advection, terminal velocity) + momentum transfer between fluid and particle
      !   2 : condensation / evaporation
      !   3 : stochastic coalescence

#ifdef SCALE_CUDA
      if( SDM_use_cuda ) then
         call MP_sdm_adjustment_gpu( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, TEMP, PRES, Qdry, CPtot, CVtot, dt, &
            GRID_FZ, GRID_FX, GRID_FY, SFLX_rain, sdrk, sdri, sdrj, sdn, sdr, sdasl )
         return
      endif
#endif

      !=== 1 : motion of super-droplets ===!
     if( MP_do_movement ) then

        call PROF_rapstart('MP_SDM_comm_vars', 2)
        call COMM_vars( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
        call PROF_rapend('MP_SDM_comm_vars', 2)
        call PROF_rapstart('MP_SDM_comm_wait', 2)
        call COMM_wait( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
        call PROF_rapend('MP_SDM_comm_wait', 2)

         call get_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE,   & ! [IN]
            & DENS(:,:,:), MOMZ(:,:,:), MOMX(:,:,:), MOMY(:,:,:), & ! [IN]
            & RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR) )   ! [OUT]

         call PROF_rapstart('MP_SDM_comm_vars', 2)
         !call COMM_vars8( RWORK(:,:,:,:), I_COMM_VEL_SDM, gid=gid )
         call COMM_vars8( RWORK(:,:,:,ZDIR), I_COMM_VEL_SDM(ZDIR), gid=gid )
         call COMM_vars8( RWORK(:,:,:,XDIR), I_COMM_VEL_SDM(XDIR), gid=gid )
         call COMM_vars8( RWORK(:,:,:,YDIR), I_COMM_VEL_SDM(YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_vars', 2)

         call PROF_rapstart('MP_SDM_comm_wait', 2)
         !call COMM_wait ( RWORK(:,:,:,:), I_COMM_VEL_SDM(:), gid=gid )
         call COMM_wait ( RWORK(:,:,:,ZDIR), I_COMM_VEL_SDM(ZDIR), gid=gid )
         call COMM_wait ( RWORK(:,:,:,XDIR), I_COMM_VEL_SDM(XDIR), gid=gid )
         call COMM_wait ( RWORK(:,:,:,YDIR), I_COMM_VEL_SDM(YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_wait', 2)

         DZ = GRID_FZ(1) - GRID_FZ(0)
         DX = GRID_FX(1) - GRID_FX(0)
         DY = GRID_FY(1) - GRID_FY(0)

         if( SDM_DCI_Order == 2 ) then

            if( IS >= 4 .and. JS >= 4 ) then ! IHALO, JHALO >= 3
               ISB = IS-2
               IEB = IE+2
               JSB = JS-2
               JEB = JE+2
            else
               ISB = IS
               IEB = IE
               JSB = JS
               JEB = JE
            endif

            call get_derivative_of_velocity( KA, KS, KE, IA, ISB, IEB, JA, JSB, JEB, & ! [IN]
               RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR), DZ, DX, DY,  & ! [IN]
               RWORK2(:,:,:,1,ZDIR), RWORK2(:,:,:,2,ZDIR),                               & ! [OUT]
               RWORK2(:,:,:,1,XDIR), RWORK2(:,:,:,2,XDIR),                               & ! [OUT]
               RWORK2(:,:,:,1,YDIR), RWORK2(:,:,:,2,YDIR)                                ) ! [OUT]

            if( BHALO > 1 .AND. ( .NOT. ( IS >= 4 .and. JS >= 4 ) ) ) then ! IHALO, JHALO <= 2

               call PROF_rapstart('MP_SDM_comm_vars', 2)
               call COMM_vars8( RWORK2(:,:,:,1,ZDIR), I_COMM_DVEL_SDM(1,ZDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,ZDIR), I_COMM_DVEL_SDM(2,ZDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,1,XDIR), I_COMM_DVEL_SDM(1,XDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,XDIR), I_COMM_DVEL_SDM(2,XDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,1,YDIR), I_COMM_DVEL_SDM(1,YDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,YDIR), I_COMM_DVEL_SDM(2,YDIR), gid=gid )
               call PROF_rapend('MP_SDM_comm_vars', 2)

               call PROF_rapstart('MP_SDM_comm_wait', 2)
               call COMM_wait ( RWORK2(:,:,:,1,ZDIR), I_COMM_DVEL_SDM(1,ZDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,ZDIR), I_COMM_DVEL_SDM(2,ZDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,1,XDIR), I_COMM_DVEL_SDM(1,XDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,XDIR), I_COMM_DVEL_SDM(2,XDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,1,YDIR), I_COMM_DVEL_SDM(1,YDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,YDIR), I_COMM_DVEL_SDM(2,YDIR), gid=gid )
               call PROF_rapend('MP_SDM_comm_wait', 2)

            endif

         endif

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            call sdm_gpu_load_blocks( nb, sst, sen2, KSBA, ISBA, JSBA, KE2-KS2+1, IE2-IS2+1, JE2-JS2+1, &
                                      sdrk, sdri, sdrj, sdn, sdr, sdasl )
            !$acc data copyin(RWORK, RWORK2, DENS, TEMP, PRES)
            !$acc host_data use_device(RWORK, RWORK2, DENS, TEMP, PRES)
            call sdm_gpu_motion( RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR),        &
                                 RWORK2(:,:,:,1,ZDIR), RWORK2(:,:,:,2,ZDIR),                     &
                                 RWORK2(:,:,:,1,XDIR), RWORK2(:,:,:,2,XDIR),                     &
                                 RWORK2(:,:,:,1,YDIR), RWORK2(:,:,:,2,YDIR),                     &
                                 DENS, TEMP, PRES, dt, DZ, DX, DY, merge(1, 0, MP_do_precipitation), &
                                 sdm_gpu_wrap(1), sdm_gpu_wrap(2) )
            !$acc end host_data
            !$acc end data
         endif
#endif

         call PROF_rapstart('MP_SDM_tracking', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, t, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim, k, i, j) &
         !$omp private(DENSB, TEMPB, PRESB ) &
         !$omp private(VELZB, DVELZB, VELXB, DVELXB, VELYB, DVELYB )
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            if( sdnum_t == 0 ) cycle

            !! evaluate the terminal velocity
            if( MP_do_precipitation ) then

               KSB = KSBA(n)
               KEB = KEBA(n)
               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)
               dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

               DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
               PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

               !call sdm_getvz_fac( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:),             & ! [IN]
               !   sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t), real(1.0_RP / DZ * dt, RP_MP), & ! [IN]
               !   pwork_t_rp(1:sdnum_t,t) )                                                     ! [OUT]

               call sdm_getvz_fac( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:),                   & ! [IN]
                  sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t), real( 1.0_RP / DZ * dt * QG, RP_MP), & ! [IN]
                  pwork_t_rp(1:sdnum_t,t) )                                                           ! [OUT]

            else

               pwork_t_rp(1:sdnum_t,t) = 0.0_RP_MP

            endif

            ! 2nd order Runge-Kutta

            KSB = KSBA(n) - BHALO - 1
            KEB = KEBA(n) + BHALO
            ISB = ISBA(n) - BHALO
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO
            JEB = JEBA(n) + BHALO

            !VELZB (:,:,:)   = RWORK (KSB:KEB,ISB:IEB,JSB:JEB,  ZDIR) / DZ * dt
            !DVELZB(:,:,:,1) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,1,ZDIR) * DX / DZ * dt
            !DVELZB(:,:,:,2) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,2,ZDIR) * DY / DZ * dt
            VELZB (:,:,:)   = RWORK (KSB:KEB,ISB:IEB,JSB:JEB,  ZDIR) / DZ * dt * QG
            DVELZB(:,:,:,1) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,1,ZDIR) * DX / DZ * dt * QG
            DVELZB(:,:,:,2) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,2,ZDIR) * DY / DZ * dt * QG

            KSB = KSBA(n) - BHALO
            KEB = KEBA(n) + BHALO

            ISB = ISBA(n) - BHALO-1
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO
            JEB = JEBA(n) + BHALO

            do j = JSB, JEB
               do k = KSB, KEB
                  do i = ISB, IEB
                     !VELXB (i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1)   = RWORK (k,i,j,  XDIR) / DX * dt
                     !DVELXB(i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1,1) = RWORK2(k,i,j,1,XDIR) * DY / DX * dt
                     !DVELXB(i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1,2) = RWORK2(k,i,j,2,XDIR) * DZ / DX * dt
                     VELXB (i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO)   = RWORK (k,i,j,  XDIR) / DX * dt * QG
                     DVELXB(i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO,1) = RWORK2(k,i,j,1,XDIR) * DY / DX * dt * QG
                     DVELXB(i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO,2) = RWORK2(k,i,j,2,XDIR) * DZ / DX * dt * QG
                  enddo
               enddo
            enddo

            ISB = ISBA(n) - BHALO
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO-1
            JEB = JEBA(n) + BHALO

            do i = ISB, IEB
               do k = KSB, KEB
                  do j = JSB, JEB
                     !VELYB (j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1)   = RWORK (k,i,j,  YDIR) / DY * dt
                     !DVELYB(j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1,1) = RWORK2(k,i,j,1,YDIR) * DX / DY * dt
                     !DVELYB(j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1,2) = RWORK2(k,i,j,2,YDIR) * DZ / DY * dt
                     VELYB (j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO)   = RWORK (k,i,j,  YDIR) / DY * dt * QG
                     DVELYB(j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO,1) = RWORK2(k,i,j,1,YDIR) * DX / DY * dt * QG
                     DVELYB(j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO,2) = RWORK2(k,i,j,2,YDIR) * DZ / DY * dt * QG
                  enddo
               enddo
            enddo

            if( SDM_DCI_Order == 2 ) then

               if( BHALO==1 ) then

                  call particle_advection_cgrid_dci2_rk2_rp_b1( KS2, KE2, IS2, IE2, JS2, JE2,                              & ! [IN]
                     VELZB(:,:,:), VELXB(:,:,:), VELYB(:,:,:),                                                             & ! [IN]
                     DVELZB(:,:,:,1), DVELZB(:,:,:,2), DVELXB(:,:,:,1), DVELXB(:,:,:,2), DVELYB(:,:,:,1), DVELYB(:,:,:,2), & ! [IN]
                     sdnum_t, pwork_t_rp(1:sdnum_t,t),                                                                     & ! [IN]
                     sdrk(sst_t:sen_t), sdri(sst_t:sen_t), sdrj(sst_t:sen_t) )                                               ! [OUT]

               else

                  call particle_advection_cgrid_dci2_rk2_rp( KS2, KE2, IS2, IE2, JS2, JE2, BHALO,                          & ! [IN]
                     VELZB(:,:,:), VELXB(:,:,:), VELYB(:,:,:),                                                             & ! [IN]
                     DVELZB(:,:,:,1), DVELZB(:,:,:,2), DVELXB(:,:,:,1), DVELXB(:,:,:,2), DVELYB(:,:,:,1), DVELYB(:,:,:,2), & ! [IN]
                     sdnum_t, pwork_t_rp(1:sdnum_t,t),                                                                     & ! [IN]
                     sdrk(sst_t:sen_t), sdri(sst_t:sen_t), sdrj(sst_t:sen_t) )                                               ! [OUT]

               endif

            elseif( SDM_DCI_Order == 1 ) then

               if( BHALO==1 ) then

                  call particle_advection_cgrid_dci1_rk2_rp_b1( KS2, KE2, IS2, IE2, JS2, JE2,                              & ! [IN]
                     VELZB(:,:,:), VELXB(:,:,:), VELYB(:,:,:),                                                             & ! [IN]
                     sdnum_t, pwork_t_rp(1:sdnum_t,t),                                                                     & ! [IN]
                     sdrk(sst_t:sen_t), sdri(sst_t:sen_t), sdrj(sst_t:sen_t) )                                               ! [OUT]

               endif

            endif

         enddo

         call PROF_rapend('MP_SDM_tracking', 2)

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            call sdm_gpu_compare_positions( sdrk, sdri, sdrj, gpu_ncompared, gpu_ndiffer, gpu_maxdiff )
            LOG_INFO("MP_sdm_adjustment",'(1x,A,I10,A,I10,A,I6)') 'GPU check (motion): SDs =', gpu_ncompared, &
                 ', differing =', gpu_ndiffer, ', max diff [2^-21 cell] =', gpu_maxdiff
         endif
#endif

      endif


      !=== 2 : condensation / evaporation ===!
      if( MP_do_condensation ) then

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            do j = JS, JE
            do i = IS, IE
               call sdm_condevp_calc_coef( KE-KS+1, QTRC(KS:KE,i,j,I_QV), TEMP(KS:KE,i,j), PRES(KS:KE,i,j), &
                    Qdry(KS:KE,i,j), dt, gpu_ss(KS:KE,i,j), gpu_eq_a(KS:KE,i,j), gpu_dtivfdk(KS:KE,i,j) )
            enddo
            enddo
            !$acc data copyin(gpu_ss, gpu_eq_a, gpu_dtivfdk)
            !$acc host_data use_device(gpu_ss, gpu_eq_a, gpu_dtivfdk)
            call sdm_gpu_condensation( gpu_ss, gpu_eq_a, gpu_dtivfdk, aslion(1), aslmw(1), CONST_PI, CONST_DWATR, &
                 merge(1, 0, SDM_ventilation) )
            !$acc end host_data
            !$acc end data
         endif
#endif

         call PROF_rapstart('MP_SDM_condensation', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, i, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(ivolumeB, rhowB, QVB, TEMPB, PRESB, QdryB ) &
         !$omp private(t, pb, sdnum_t2, sst_tb, sen_tb, SS_grid, eq_a_grid, dtivfdk_grid, rhow_t )
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            rhow_t(:,1) = 0.0_RP
            rhow_t(:,2) = 0.0_RP

            if( sdnum_t > 0 ) then

               QVB  (:,:,:) = QTRC(KSB:KEB,ISB:IEB,JSB:JEB,I_QV)
               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
               PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)
               QdryB(:,:,:) = Qdry(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_condevp_calc_coef( &
                  dim, QVB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), QdryB(:,:,:), dt, & ! [IN]
                  SS_grid(:,:,:), eq_a_grid(:,:,:), dtivfdk_grid(:,:,:) )          ! [OUT]

            endif

            ! blocking
            do pb = sst_t, sen_t, blocksize

               sdnum_t2 = min(sen_t-pb+1, blocksize)
               sst_tb = pb
               sen_tb = pb + sdnum_t2 - 1

               pwork_t_rp(1:sdnum_t2,t) = sdr(sst_tb:sen_tb)
               call sdm_condevp_calc_evolution( &
                  dim, SS_grid(:,:,:), eq_a_grid(:,:,:), dtivfdk_grid(:,:,:), dt, & ! [IN]
                  SDM_ventilation,                                   & ! [IN]
                  sdnum_t2, sdnumasl, idx(sst_tb:sen_tb), sdasl(sst_tb:sen_tb),   & ! [IN]
                  aslmw(:), aslion(:),                                            & ! [IN]
                  sdr(sst_tb:sen_tb) )                                              ! [INOUT]

               call sdm_sd2rhow_reduction( dim, &
                  sdnum_t2, idx(sst_tb:sen_tb), sdn(sst_tb:sen_tb), pwork_t_rp(1:sdnum_t2,t), sdr(sst_tb:sen_tb), & ! [IN]
                  rhow_t(:,1), rhow_t(:,2) )                                                                        ! [OUT]

            enddo

            ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)
            call sdm_sd2rhow_scaling( dim, ivolumeB(:,:,:),  & ! [IN]
               rhow_t(:,1), rhow_t(:,2),                     & ! [IN]
               rhowB(:,:,:,1), rhowB(:,:,:,2) )                ! [OUT]

            RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = rhowB(:,:,:,1)
            RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = rhowB(:,:,:,2)

         enddo

         call PROF_rapend('MP_SDM_condensation', 2)

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            call sdm_gpu_compare_condensation( sdr, RWORK(:,:,:,1), RWORK(:,:,:,2), gpu_ncompared, gpu_ndiffer, &
                                               gpu_max_rel_r, gpu_max_rel_rhow )
            LOG_INFO("MP_sdm_adjustment",'(1x,A,I10,A,I10,A,ES10.3,A,ES10.3)') 'GPU check (condensation): SDs =', &
                 gpu_ncompared, ', differing =', gpu_ndiffer, ', max rel diff r =', gpu_max_rel_r,   &
                 ', max rel diff rhow =', gpu_max_rel_rhow
         endif
#endif

         ! exchange the vapor and heat to fluid variables
         call sdm_condevp_update(KA, KS, KE, IA, IS, IE, JA, JS, JE, RWORK(:,:,:,1), RWORK(:,:,:,2), & ! [IN]
            DENS(:,:,:), RHOT(:,:,:), QTRC(:,:,:,I_QV), CPtot(:,:,:), CVtot(:,:,:),                  & ! [INOUT]
            TEMP(:,:,:), PRES(:,:,:) )                                                                 ! [OUT]

         if( MP_do_movement ) then
            call sdm_momtrans( KA, KS, KE, IA, IS, IE, JA, JS, JE, & ! [IN]
               RWORK(:,:,:,2), dt,                                 & ! [IN]
               MOMZ(:,:,:) )                                         ! [INOUT]
         endif

      endif

      !=== 3 : stochastic coalescence ===!

      if( MP_do_autoconversion ) then

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            !$acc data copyin(DENS, TEMP, PRES)
            !$acc host_data use_device(DENS, TEMP, PRES)
            call sdm_gpu_coalescence( DENS, TEMP, PRES, dt, aslion(1), aslmw(1),            &
                                      merge(1, 0, SDM_Do_coalescence_noncloudy_grids), merge(1, 0, coal_substep), 1, &
                                      gpu_n0, gpu_n1, gpu_m0, gpu_m1, gpu_events )
            !$acc end host_data
            !$acc end data
            cpu_n0 = 0.0_DP
            cpu_m0 = 0.0_DP
            do n = 1, nb
               do k = sst(n), sen2(n)
                  if( sdrk(k) == INVALID_RP ) cycle
                  cpu_n0 = cpu_n0 + real(sdn(k), DP)
                  cpu_m0 = cpu_m0 + real(sdn(k), DP) * real(sdr(k), DP)**3
               enddo
            enddo
         endif
#endif

         call PROF_rapstart('MP_SDM_autoconversion', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, t, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(ivolumeB, DENSB, TEMPB, PRESB, flag_cloudy, num_cloud_droplets, sort_freq, sort_tag, num_merged)
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            if( sdnum_t == 0 ) cycle

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            if( SDM_Do_coalescence_noncloudy_grids ) then

               !! evaluate the terminal velocity
               if( MP_do_precipitation ) then

                  DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
                  TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
                  PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

                  call sdm_getvz( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), & ! [IN]
                     sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t),                & ! [IN]
                     pwork_t_rp(1:sdnum_t,t) )                                     ! [OUT]

               else

                  pwork_t_rp(1:sdnum_t,t) = 0.0_RP_MP

               endif

               call sdm_coales_preparation( dim, sdnum_t,                & ! [IN]
                  idx(sst_t:sen_t),                                      & ! [IN]
                  sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t) )  ! [OUT]

               ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_coales_rp( dim, dt, ivolumeB(:,:,:), coal_substep,                   & ! [IN]
                  sdnum_t, sdnumasl, pwork_t_rp(1:sdnum_t,t),                                & ! [IN]
                  sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t),                     & ! [IN]
                  idx(sst_t:sen_t), sdrk(sst_t:sen_t), sdri(sst_t:sen_t), sdrj(sst_t:sen_t), & ! [INOUT]
                  sdn(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t),                    & ! [INOUT]
                  num_merged )                                                                 ! [OUT]

               sdvnum(n) = sdvnum(n) - num_merged

            else

               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_is_activated( dim, TEMPB(:,:,:),                  & ! [IN]
                  sdnum_t, sdnumasl,                                      & ! [IN]
                  idx(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t), & ! [IN]
                  aslmw(:), aslion(:),                                    & ! [IN]
                  is_activated_t(1:sdnum_t,t), num_cloud_droplets )         ! [OUT]

               if( num_cloud_droplets > 0 ) then

                  call sdm_flag_cloudy_grids( dim,                           & ! [IN]
                     sdnum_t, idx(sst_t:sen_t), is_activated_t(1:sdnum_t,t), & ! [IN]
                     flag_cloudy(:) )                                          ! [OUT]

                  !! evaluate the terminal velocity
                  if( MP_do_precipitation ) then

                     DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
                     PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

                     call sdm_getvz( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), & ! [IN]
                        sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t),                & ! [IN]
                        pwork_t_rp(1:sdnum_t,t),                                    & ! [OUT]
                        flag_cloudy(:) )                                              ! [IN,OPTIONAL]

                  else

                     pwork_t_rp(1:sdnum_t,t) = 0.0_RP_MP

                  endif

                  ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

                  call sdm_coales_preparation( dim, sdnum_t,                & ! [IN]
                     idx(sst_t:sen_t),                                      & ! [IN]
                     sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t), & ! [IN]
                     flag_cloudy(:) )                                         ! [IN, OPTIONAL]

                  call sdm_coales_rp( dim, dt, ivolumeB(:,:,:), coal_substep,                     & ! [IN]
                     sdnum_t, sdnumasl, pwork_t_rp(1:sdnum_t,t),                                  & ! [IN]
                     sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t),                       & ! [IN]
                     idx(sst_t:sen_t), sdrk(sst_t:sen_t), sdri(sst_t:sen_t), sdrj(sst_t:sen_t),   & ! [INOUT]
                     sdn(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t),                      & ! [INOUT]
                     num_merged )                                                                   ! [OUT]

                  sdvnum(n) = sdvnum(n) - num_merged

               endif

            endif

         enddo

         call PROF_rapend('MP_SDM_autoconversion', 2)

#ifdef SCALE_CUDA
         if( SDM_check_cuda ) then
            cpu_n1 = 0.0_DP
            cpu_m1 = 0.0_DP
            do n = 1, nb
               do k = sst(n), sen2(n)
                  if( sdrk(k) == INVALID_RP ) cycle
                  cpu_n1 = cpu_n1 + real(sdn(k), DP)
                  cpu_m1 = cpu_m1 + real(sdn(k), DP) * real(sdr(k), DP)**3
               enddo
            enddo
            LOG_INFO("MP_sdm_adjustment",'(1x,A,2ES14.6,A,2ES11.3,A,I10)') 'GPU check (coalescence): dN cpu/gpu =', &
                 cpu_n1 - cpu_n0, gpu_n1 - gpu_n0, ', dM/M cpu/gpu =', &
                 (cpu_m1 - cpu_m0) / max(cpu_m0, tiny(cpu_m0)), (gpu_m1 - gpu_m0) / max(gpu_m0, tiny(gpu_m0)), &
                 ', gpu pairs =', gpu_events
         endif
#endif

      endif

      if( MP_do_movement ) then

         call PROF_rapstart('MP_SDM_data_movement', 2)

         call sdm_boundary( &
            pid,                          & ! [IN]
            KS2, KE2, IS2, IE2, JS2, JE2, & ! [IN]
            sdnum, sdnumasl,              & ! [IN]
            nb, nbz, nbx, nby, sst, sen,  & ! [IN]
            SDM_FLAG_tracking,            & ! [IN]
            MP_do_precipitation,          & ! [IN]
            IA, JA, ISBA(:), IEBA(:),     & ! [IN]
            JSBA(:), JEBA(:),             & ! [IN]
            iarea(:,:), dt,               & ! [IN]
            sen2(:), sdvnum(:),           & ! [INOUT]
            sdrk(:), sdri(:), sdrj(:),    & ! [INOUT]
            sdn(:), sdr(:), sdasl(:),     & ! [INOUT]
            sdtrackid, idx,               & ! [INOUT]
            SFLX_rain                     ) ! [OUT]

         call PROF_rapend('MP_SDM_data_movement', 2)

      endif

      return
   end subroutine MP_sdm_adjustment

#ifdef SCALE_CUDA
   !-----------------------------------------------------------------------------
   !> One microphysics step with the SDs resident on the GPU (gpu/DESIGN.md).
   !! Velocity fields, condensation coefficients and the fluid update stay on the CPU for now.
   subroutine MP_sdm_adjustment_gpu( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, &
      TEMP, PRES, Qdry, CPtot, CVtot, dt, &
      GRID_FZ, GRID_FX, GRID_FY, &
      SFLX_rain, sdrk, sdri, sdrj, sdn, sdr, sdasl )
      use scale_comm_cartesC, only: &
         COMM_vars8, COMM_vars, &
         COMM_wait, COMM_vars8_multi, COMM_wait_multi
      use scale_prc, only: &
         PRC_LOCAL_COMM_WORLD, &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_next_2D => PRC_next_2Dtopology, &
         PRC_W, PRC_E, PRC_S, PRC_N
      use scale_const, only: &
         CONST_PI, CONST_DWATR
      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(inout) :: DENS(KA,IA,JA)
      real(RP), intent(inout) :: MOMZ(KA,IA,JA)
      real(RP), intent(inout) :: MOMX(KA,IA,JA)
      real(RP), intent(inout) :: MOMY(KA,IA,JA)
      real(RP), intent(inout) :: RHOT(KA,IA,JA)
      real(RP), intent(inout) :: QTRC(KA,IA,JA,QA_MP)
      real(RP), intent(inout) :: TEMP(KA,IA,JA), PRES(KA,IA,JA)
      real(RP), intent(inout) :: Qdry(KA,IA,JA)
      real(RP), intent(inout) :: CPtot(KA,IA,JA)
      real(RP), intent(inout) :: CVtot(KA,IA,JA)
      real(DP), intent(in)  :: dt
      real(RP), intent(in)  :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)
      real(RP), intent(out) :: SFLX_rain(IA,JA)
      real(RP_MP), intent(inout)    :: sdrk(:), sdri(:), sdrj(:)
      integer(IP_ND), intent(inout) :: sdn(:)
      real(RP_MP), intent(inout)    :: sdr(:), sdasl(:)

      real(RP) :: DZ, DX, DY
      real(DP) :: d1, d2, d3, d4
      integer(8) :: nev
      integer  :: ISB, IEB, JSB, JEB

      ! The grid arrays are resident on the device (gpu_resident); the CUDA side takes their device
      ! addresses. Grid computations are OpenACC versions of the CPU routines (MP_sdm_gpu_* below).

      if( .not. gpu_loaded ) then
         call sdm_gpu_load_blocks( nb, sst, sen2, KSBA, ISBA, JSBA, KE2-KS2+1, IE2-IS2+1, JE2-JS2+1, &
                                   sdrk, sdri, sdrj, sdn, sdr, sdasl )
         if( SDM_FLAG_tracking ) &
            call sdm_gpu_load_tracking( sdtrackid_s2c%id, sdtrackid_s2c%irank, sdtrackid_s2c%prank )
         allocate( gpu_sst0(nb), gpu_sen0(nb) )
         gpu_sst0(:) = sst(:)
         gpu_sen0(:) = sen(:)
         gpu_loaded = .true.
      endif

      !=== 1 : motion of super-droplets ===!
      if( MP_do_movement ) then
         call PROF_rapstart('MP_SDM_comm_vars', 2)
         call COMM_vars( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
         call PROF_rapend('MP_SDM_comm_vars', 2)
         call PROF_rapstart('MP_SDM_comm_wait', 2)
         call COMM_wait( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
         call PROF_rapend('MP_SDM_comm_wait', 2)

         call MP_sdm_gpu_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            DENS, MOMZ, MOMX, MOMY, RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR) )

         call PROF_rapstart('MP_SDM_comm_vars', 2)
         call COMM_vars8_multi( I_COMM_VEL_SDM( (/ ZDIR, XDIR, YDIR /) ),                     &
                                RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_vars', 2)
         call PROF_rapstart('MP_SDM_comm_wait', 2)
         call COMM_wait_multi( I_COMM_VEL_SDM( (/ ZDIR, XDIR, YDIR /) ),                      &
                               RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_wait', 2)

         DZ = GRID_FZ(1) - GRID_FZ(0)
         DX = GRID_FX(1) - GRID_FX(0)
         DY = GRID_FY(1) - GRID_FY(0)

         if( IS >= 4 .and. JS >= 4 ) then ! IHALO, JHALO >= 3
            ISB = IS-2
            IEB = IE+2
            JSB = JS-2
            JEB = JE+2
         else
            LOG_ERROR("MP_sdm_adjustment_gpu",*) 'The GPU version needs IHALO, JHALO >= 3'
            call PRC_abort
         endif
         call MP_sdm_gpu_velocity_derivatives( KA, KS, KE, IA, ISB, IEB, JA, JSB, JEB, &
            RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR), DZ, DX, DY,       &
            RWORK2(:,:,:,1,ZDIR), RWORK2(:,:,:,2,ZDIR),                                &
            RWORK2(:,:,:,1,XDIR), RWORK2(:,:,:,2,XDIR),                                &
            RWORK2(:,:,:,1,YDIR), RWORK2(:,:,:,2,YDIR)                                 )

         call PROF_rapstart('MP_SDM_tracking', 2)
         !$acc host_data use_device(RWORK, RWORK2, DENS, TEMP, PRES)
         call sdm_gpu_motion( RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR),        &
                              RWORK2(:,:,:,1,ZDIR), RWORK2(:,:,:,2,ZDIR),                     &
                              RWORK2(:,:,:,1,XDIR), RWORK2(:,:,:,2,XDIR),                     &
                              RWORK2(:,:,:,1,YDIR), RWORK2(:,:,:,2,YDIR),                     &
                              DENS, TEMP, PRES, dt, DZ, DX, DY, merge(1, 0, MP_do_precipitation), &
                                 sdm_gpu_wrap(1), sdm_gpu_wrap(2) )
         !$acc end host_data
         call PROF_rapend('MP_SDM_tracking', 2)
      endif

      !=== 2 : condensation / evaporation ===!
      if( MP_do_condensation ) then
         call PROF_rapstart('MP_SDM_condensation', 2)
         call MP_sdm_gpu_condensation_coefs( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            QTRC(:,:,:,I_QV), TEMP, PRES, Qdry, dt, gpu_ss, gpu_eq_a, gpu_dtivfdk )
         !$acc host_data use_device(gpu_ss, gpu_eq_a, gpu_dtivfdk, RWORK)
         call sdm_gpu_condensation( gpu_ss, gpu_eq_a, gpu_dtivfdk, aslion(1), aslmw(1), CONST_PI, CONST_DWATR, &
              merge(1, 0, SDM_ventilation) )
         call sdm_gpu_get_rhow( RWORK(:,:,:,1), RWORK(:,:,:,2) )
         !$acc end host_data
         call PROF_rapend('MP_SDM_condensation', 2)

         ! exchange the vapor and heat to fluid variables
         call MP_sdm_gpu_fluid_update( KA, KS, KE, IA, IS, IE, JA, JS, JE, RWORK(:,:,:,1), RWORK(:,:,:,2), &
            DENS, RHOT, QTRC(:,:,:,I_QV), CPtot, CVtot, TEMP, PRES )
         if( MP_do_movement ) then
            call MP_sdm_gpu_momentum_transfer( KA, KS, KE, IA, IS, IE, JA, JS, JE, RWORK(:,:,:,2), dt, MOMZ )
         endif
      endif

      !=== 3 : stochastic coalescence ===!
      if( MP_do_autoconversion ) then
         call PROF_rapstart('MP_SDM_autoconversion', 2)
         !$acc host_data use_device(DENS, TEMP, PRES)
         call sdm_gpu_coalescence( DENS, TEMP, PRES, dt, aslion(1), aslmw(1), &
                                   merge(1, 0, SDM_Do_coalescence_noncloudy_grids), merge(1, 0, coal_substep), 0, &
                                   d1, d2, d3, d4, nev )
         !$acc end host_data
         call PROF_rapend('MP_SDM_autoconversion', 2)
      endif

      !=== boundaries, precipitation and sort ===!
      call PROF_rapstart('MP_SDM_data_movement', 2)
      !$acc host_data use_device(SFLX_rain)
      call sdm_gpu_boundary( PRC_LOCAL_COMM_WORLD, PRC_next_2D(PRC_W), PRC_next_2D(PRC_E), &
                             PRC_next_2D(PRC_S), PRC_next_2D(PRC_N), dt, CONST_PI, CONST_DWATR, SFLX_rain )
      !$acc end host_data
      call PROF_rapend('MP_SDM_data_movement', 2)

      return
   end subroutine MP_sdm_adjustment_gpu

   !-----------------------------------------------------------------------------
   !> Face velocities on the device, as get_velocity (sdm_motion.f90)
   subroutine MP_sdm_gpu_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE, DENS, MOMZ, MOMX, MOMY, VELZ, VELX, VELY )
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      real(RP), intent(in)  :: DENS(KA,IA,JA)
      real(RP), intent(in)  :: MOMZ(KA,IA,JA)
      real(RP), intent(in)  :: MOMX(KA,IA,JA)
      real(RP), intent(in)  :: MOMY(KA,IA,JA)
      real(RP), intent(out) :: VELZ(KA,IA,JA)
      real(RP), intent(out) :: VELX(KA,IA,JA)
      real(RP), intent(out) :: VELY(KA,IA,JA)

      integer :: k, i, j, kk

      ! below KS and above KE, VELX and VELY repeat the values at KS and KE
      !$acc parallel loop async collapse(3) default(present) private(kk)
      do j = JS, JE
      do i = IS, IE
      do k = 1, KA
         if( k >= KS .and. k <= KE-1 ) then
            VELZ(k,i,j) = 2.0_RP * MOMZ(k,i,j) / ( DENS(k,i,j)+DENS(k+1,i,j) )
         else
            VELZ(k,i,j) = 0.0_RP
         endif
         kk = min( max( k, KS ), KE )
         VELX(k,i,j) = 2.0_RP * MOMX(kk,i,j) / ( DENS(kk,i,j)+DENS(kk,i+1,j) )
         VELY(k,i,j) = 2.0_RP * MOMY(kk,i,j) / ( DENS(kk,i,j)+DENS(kk,i,j+1) )
      enddo
      enddo
      enddo

      return
   end subroutine MP_sdm_gpu_velocity

   !-----------------------------------------------------------------------------
   !> Velocity derivatives on the device, as get_derivative_of_velocity (sdm_motion.f90)
   subroutine MP_sdm_gpu_velocity_derivatives( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      VELZ, VELX, VELY, DZ, DX, DY, VELZ_DX, VELZ_DY, VELX_DY, VELX_DZ, VELY_DX, VELY_DZ )
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      real(RP), intent(in)  :: VELZ(KA,IA,JA)
      real(RP), intent(in)  :: VELX(KA,IA,JA)
      real(RP), intent(in)  :: VELY(KA,IA,JA)
      real(RP), intent(in)  :: DZ, DX, DY
      real(RP), intent(out) :: VELZ_DX(KA,IA,JA), VELZ_DY(KA,IA,JA)
      real(RP), intent(out) :: VELX_DY(KA,IA,JA), VELX_DZ(KA,IA,JA)
      real(RP), intent(out) :: VELY_DX(KA,IA,JA), VELY_DZ(KA,IA,JA)

      integer :: k, i, j, kk

      !$acc parallel loop async collapse(3) default(present)
      do j = JS, JE
      do i = IS, IE
      do k = 1, KA
         if( k >= KS .and. k <= KE ) then
            VELZ_DX(k,i,j) = ( VELZ(k,i+1,j) - VELZ(k,i-1,j) ) / (2.0_RP*DX)
            VELZ_DY(k,i,j) = ( VELZ(k,i,j+1) - VELZ(k,i,j-1) ) / (2.0_RP*DY)
         else
            VELZ_DX(k,i,j) = 0.0_RP
            VELZ_DY(k,i,j) = 0.0_RP
         endif
      enddo
      enddo
      enddo

      ! below KS and above KE, the derivatives of VELX and VELY repeat the values at KS and KE
      !$acc parallel loop async collapse(3) default(present) private(kk)
      do j = JS, JE
      do i = IS-1, IE
      do k = 1, KA
         kk = min( max( k, KS ), KE )
         VELX_DY(k,i,j) = ( VELX(kk,i,j+1) - VELX(kk,i,j-1) ) / (2.0_RP*DY)
         VELX_DZ(k,i,j) = ( VELX(kk+1,i,j) - VELX(kk-1,i,j) ) / (2.0_RP*DZ)
      enddo
      enddo
      enddo

      !$acc parallel loop async collapse(3) default(present) private(kk)
      do j = JS-1, JE
      do i = IS, IE
      do k = 1, KA
         kk = min( max( k, KS ), KE )
         VELY_DX(k,i,j) = ( VELY(kk,i+1,j) - VELY(kk,i-1,j) ) / (2.0_RP*DX)
         VELY_DZ(k,i,j) = ( VELY(kk+1,i,j) - VELY(kk-1,i,j) ) / (2.0_RP*DZ)
      enddo
      enddo
      enddo

      return
   end subroutine MP_sdm_gpu_velocity_derivatives

   !-----------------------------------------------------------------------------
   !> Per-cell coefficients of the droplet growth equation on the device, as sdm_condevp_calc_coef
   !! (sdm_condensation_water.f90), with the same precisions
   subroutine MP_sdm_gpu_condensation_coefs( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      QV, TEMP, PRES, Qdry, dt, SS, eq_a_grid, dtivfdk_grid )
      use scale_const, only: &
         EPSvap => CONST_EPSvap
      use scale_atmos_saturation, only: &
         ATMOS_SATURATION_psat_liq
      use m_sdm_common, only: &
         RLRv_D, LatGas, L_RL_K, CurveF
      integer,     intent(in)  :: KA, KS, KE
      integer,     intent(in)  :: IA, IS, IE
      integer,     intent(in)  :: JA, JS, JE
      real(RP),    intent(in)  :: QV(KA,IA,JA)
      real(RP),    intent(in)  :: TEMP(KA,IA,JA)
      real(RP),    intent(in)  :: PRES(KA,IA,JA)
      real(RP),    intent(in)  :: Qdry(KA,IA,JA)
      real(DP),    intent(in)  :: dt
      real(RP_MP), intent(out) :: SS(KA,IA,JA)
      real(RP_MP), intent(out) :: eq_a_grid(KA,IA,JA)
      real(RP_MP), intent(out) :: dtivfdk_grid(KA,IA,JA)

      real(RP)    :: Es, Qsat
      real(RP_MP) :: ivt, Fac_dd, Fac_kk
      integer(DP) :: fac, fac_cubed
      real(RP_MP) :: RLRv_D_fac, L_RL_K_fac, CurveF_fac
      integer     :: k, i, j

      ! unit conversion [m to um] factor
      fac = 10**6
      fac_cubed = fac**3
      RLRv_D_fac = RLRv_D * fac / fac_cubed ! [m to um]
      L_RL_K_fac = L_RL_K * fac / fac_cubed ! [m to um] and 10**(-6) for saturation water vapor pressure
      CurveF_fac = CurveF * fac             ! [m to um]

      !$acc parallel loop async collapse(3) default(present) private(Es, Qsat, ivt, Fac_dd, Fac_kk)
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
         call ATMOS_SATURATION_psat_liq( TEMP(k,i,j), Es )
         Qsat = EPSvap * Qdry(k,i,j) * Es / ( PRES(k,i,j) - Es )
         SS(k,i,j) = QV(k,i,j) / Qsat - 1.0_RP

         ivt    = 1.0_RP_MP / TEMP(k,i,j)
         Fac_dd = RLRv_D_fac * TEMP(k,i,j) / Es
         Fac_kk = ( LatGas*ivt - 1.0_RP ) * L_RL_K_fac * ivt

         eq_a_grid(k,i,j)    = CurveF_fac * ivt
         dtivfdk_grid(k,i,j) = dt / ( Fac_dd + Fac_kk )
      enddo
      enddo
      enddo

      return
   end subroutine MP_sdm_gpu_condensation_coefs

   !-----------------------------------------------------------------------------
   !> Vapour and heat exchange with the fluid on the device, as sdm_condevp_update
   !! (sdm_condensation_water.f90) evaluated point by point
   subroutine MP_sdm_gpu_fluid_update( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      rhowp, rhowc, DENS, RHOT, QV, CPtot, CVtot, TEMP, PRES )
      use scale_const, only: &
         P00 => CONST_PRE00
      use scale_atmos_hydrometeor, only: &
         CP_VAPOR, &
         CV_VAPOR, &
         ATMOS_HYDROMETEOR_LHV
      use scale_atmos_thermodyn, only: &
         ATMOS_THERMODYN_rhot2temp_pres
      integer,  intent(in)    :: KA, KS, KE
      integer,  intent(in)    :: IA, IS, IE
      integer,  intent(in)    :: JA, JS, JE
      real(RP), intent(in)    :: rhowp(KA,IA,JA) ! liquid water density before condensation
      real(RP), intent(in)    :: rhowc(KA,IA,JA) ! and after
      real(RP), intent(inout) :: DENS(KA,IA,JA)
      real(RP), intent(inout) :: RHOT(KA,IA,JA)
      real(RP), intent(inout) :: QV(KA,IA,JA)
      real(RP), intent(inout) :: CPtot(KA,IA,JA)
      real(RP), intent(inout) :: CVtot(KA,IA,JA)
      real(RP), intent(inout) :: TEMP(KA,IA,JA)
      real(RP), intent(inout) :: PRES(KA,IA,JA)

      real(RP) :: dens_old, rhov, drhoqv, drhoql, Rtot, CPExnr, LHV
      integer  :: k, i, j

      !$acc parallel loop async collapse(3) default(present) &
      !$acc private(dens_old, rhov, drhoqv, drhoql, Rtot, CPExnr, LHV)
      do j = JS, JE
      do i = IS, IE
      do k = KS, KE
         dens_old = DENS(k,i,j)
         rhov = DENS(k,i,j)*QV(k,i,j)

         drhoql = rhowc(k,i,j) - rhowp(k,i,j)
         drhoqv = -drhoql

         DENS(k,i,j) = DENS(k,i,j) + drhoqv

         rhov = rhov + drhoqv
         QV(k,i,j) = rhov / DENS(k,i,j)
         RHOT(k,i,j) = RHOT(k,i,j) * (DENS(k,i,j)/dens_old)

         CPtot(k,i,j) = ( dens_old*CPtot(k,i,j) + CP_VAPOR*drhoqv ) / DENS(k,i,j)
         CVtot(k,i,j) = ( dens_old*CVtot(k,i,j) + CV_VAPOR*drhoqv ) / DENS(k,i,j)
         Rtot = CPtot(k,i,j) - CVtot(k,i,j)

         call ATMOS_THERMODYN_rhot2temp_pres( DENS(k,i,j), RHOT(k,i,j), Rtot, CVtot(k,i,j), CPtot(k,i,j), &
                                              TEMP(k,i,j), PRES(k,i,j) )

         CPExnr = CPtot(k,i,j)*(RHOT(k,i,j)*Rtot/P00)**(Rtot/CVtot(k,i,j))

         call ATMOS_HYDROMETEOR_LHV( TEMP(k,i,j), LHV )

         RHOT(k,i,j) = RHOT(k,i,j) + LHV * drhoql / CPExnr

         call ATMOS_THERMODYN_rhot2temp_pres( DENS(k,i,j), RHOT(k,i,j), Rtot, CVtot(k,i,j), CPtot(k,i,j), &
                                              TEMP(k,i,j), PRES(k,i,j) )
      enddo
      enddo
      enddo

      return
   end subroutine MP_sdm_gpu_fluid_update

   !-----------------------------------------------------------------------------
   !> Momentum of the condensed water on the device, as sdm_momtrans (sdm_motion.f90)
   subroutine MP_sdm_gpu_momentum_transfer( KA, KS, KE, IA, IS, IE, JA, JS, JE, rhow, dt, MOMZ )
      use scale_const, only: &
         GRAV => CONST_GRAV
      integer,  intent(in)    :: KA, KS, KE
      integer,  intent(in)    :: IA, IS, IE
      integer,  intent(in)    :: JA, JS, JE
      real(RP), intent(in)    :: rhow(KA,IA,JA)
      real(DP), intent(in)    :: dt
      real(RP), intent(inout) :: MOMZ(KA,IA,JA)

      integer :: k, i, j

      !$acc parallel loop async collapse(3) default(present)
      do j = JS, JE
      do i = IS, IE
      do k = KS-1, KE
         if( k == KS-1 .or. k == KE ) then
            MOMZ(k,i,j) = 0.0_RP
         else
            MOMZ(k,i,j) = MOMZ(k,i,j) - 0.5_RP*( rhow(k,i,j) + rhow(k+1,i,j) )*GRAV*dt
         endif
      enddo
      enddo
      enddo

      return
   end subroutine MP_sdm_gpu_momentum_transfer

   !-----------------------------------------------------------------------------
   !> Copy the device SDs back into the CPU block arrays. For history output the block ranges
   !! are repacked to the current numbers; restart files keep the initial layout, which the
   !! reader assumes (a block that outgrows its initial range stops the run, as in the CPU version).
   subroutine MP_sdm_gpu_to_blocks( for_restart )
      use m_sdm_idutil, only: &
         get_particle_cell_index
      logical, intent(in) :: for_restart
      integer :: n, sst_t, sen_t, sdnum_t

      if( for_restart ) then
         sst(:) = gpu_sst0(:)
         sen(:) = gpu_sen0(:)
      endif
      call sdm_gpu_store_blocks( nb, nbz, nbx, nby, merge(0, 1, for_restart), sst, sen, KSBA, ISBA, JSBA, &
                                 KE2-KS2+1, IE2-IS2+1, JE2-JS2+1,               &
                                 sdrk_s2c, sdri_s2c, sdrj_s2c, sdn_s2c, sdr_s2c, sdasl_s2c, sen2, sdvnum )
      if( SDM_FLAG_tracking ) &
         call sdm_gpu_store_tracking( sdtrackid_s2c%id, sdtrackid_s2c%irank, sdtrackid_s2c%prank )
      do n = 1, nb
         sst_t = sst(n)
         sen_t = sen2(n)
         sdnum_t = sen_t - sst_t + 1
         if( sdnum_t <= 0 ) cycle
         call get_particle_cell_index( KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
            sdnum_t, sdrk_s2c(sst_t:sen_t), sdri_s2c(sst_t:sen_t), sdrj_s2c(sst_t:sen_t), &
            idx(sst_t:sen_t) )
      enddo

      return
   end subroutine MP_sdm_gpu_to_blocks

   !> The initial SDs made on the GPU (sdm_gpu_mkinit) as MP_sdm_mkinit_position_rp, MP_sdm_mkinit_id and
   !> MP_sdm_mkinit_attribute make them on the CPU, straight into the device layout: here the inputs of
   !> the CPU blocks (their SDs and CDF), the Sobol tables, the aerosol terms and the coefficients of the
   !> equilibrium radius per cell (as sdm_condevp_mkinit, block by block) are made with the operations of
   !> those routines; sen2 and sdvnum come back
   subroutine MP_sdm_gpu_mkinit( KA1, KS1, KE1, IA1, IS1, IE1, JA1, JS1, JE1, GRID_FZ )
      use scale_prc, only: &
         PRC_abort, &
         PRC_myrank
      use scale_const, only: &
         EPSvap => CONST_EPSvap
      use scale_atmos_refstate, only: &
         ATMOS_REFSTATE1D_DENS
      use scale_atmos_saturation, only: &
         ATMOS_SATURATION_psat_liq
      use m_sdm_common, only: &
         one_pi, &
         rho_amsul, &
         CurveF, &
         ASL_FF, &
         num_threads
      use m_sdm_random_mt, only: &
         msize => MINSIZE_RANDOM_DP
      use m_sdm_qrandom, only: &
         QRANDOM_set_seed, &
         QRANDOM_table, &
         QRANDOM_NBITS
      integer,  intent(in) :: KA1, KS1, KE1
      integer,  intent(in) :: IA1, IS1, IE1
      integer,  intent(in) :: JA1, JS1, JE1
      real(RP), intent(in) :: GRID_FZ(0:KA1)

      real(RP)    :: CDF(KA1), CDFA(KA1)
      real(RP)    :: CDFB(KS2-1:KE2)
      real(DP)    :: cdfb_all(KE2-KS2+2,nb)
      integer     :: nvalid(nb)
      real(RP_MP) :: sdininum_t
      integer(8)  :: vt(4,QRANDOM_NBITS), vtc(QRANDOM_NBITS,4)
      real(DP)    :: recip
      integer(DP), allocatable :: seeds(:)
      integer(8)  :: idx0, advance
      integer     :: lsize
      ! aerosol
      real(DP)               :: sd_alpha
      integer                :: nmesh, iters
      real(DP), allocatable  :: tx(:), tcdf(:), tdist(:)
      character(len=H_SHORT) :: rounding_mode
      real(DP) :: n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, sgm2_amsul, rmax_amsul, rmin_amsul
      real(DP) :: aer(16), alpha, check
      real(RP) :: DENS50
      integer(DP) :: fac, fac_cubed, fac_aero
      ! equilibrium radius
      real(RP_MP), allocatable :: ss(:,:,:), eqa(:,:,:)
      real(RP)    :: QVB(KS2:KE2,IS2:IE2,JS2:JE2), QdryB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2), PRESB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: Es((KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)), TEMPL((KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1))
      real(RP)    :: Qsat
      real(RP_MP) :: CurveF_fac, ASL_FF_fac, error
      integer     :: dim, l
      ! results
      integer  :: over
      real(DP) :: nmax(nb), nmin(nb)
      integer  :: k, i, j, n, KSB, KEB, ISB, IEB, JSB, JEB

      call MP_sdm_aerosol_setup( sd_alpha, nmesh, rounding_mode, &
                                 n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, sgm2_amsul, &
                                 rmax_amsul, rmin_amsul )
      if( IP_ND /= DP ) then
         LOG_ERROR("MP_sdm_gpu_mkinit",*) 'The GPU version needs 64-bit multiplicities; set SDM_use_cuda = .false.'
         call PRC_abort
      endif
      ! the tables of the proposal distribution (alpha < 1), searched in iters steps as by the CPU version
      allocate( tx(nmesh), tcdf(nmesh), tdist(nmesh) )
      tx(:) = 0.0_DP
      tcdf(:) = 0.0_DP
      tdist(:) = 0.0_DP
      if( sd_alpha < 1.0_DP ) then
         call MP_sdm_aerosol_tables( sd_alpha, nmesh, n1_amsul, n2_amsul, rb1_amsul, rb2_amsul, sgm1_amsul, &
                                     sgm2_amsul, rmax_amsul, rmin_amsul, tx, tcdf, tdist )
      endif
      iters = ceiling(log(real(nmesh))/log(2.0))

      ! the CDF of the positions (MP_sdm_mkinit_position_rp) and of the reference density (MP_sdm_mkinit_attribute)
      CDFA(1:KS1-1) = 0
      do k = KS1, KE1
         if( GRID_FZ(k) <= sdm_zupper ) then
            CDFA(k) = CDFA(k-1) + ATMOS_REFSTATE1D_DENS(k) * ( GRID_FZ(k) - GRID_FZ(k-1) )
         else
            CDFA(k) = CDFA(k-1)
         endif
      enddo
      if( CDFA(KE1) /= 0 ) then
         CDFA(1:KE1) = CDFA(1:KE1) / CDFA(KE1)
      endif
      CDFA(KE1+1:KA1) = 1
      if( SDM_INIT_Use_dens ) then
         CDF(:) = CDFA(:)
      else
         CDF(1:KS1-1) = 0
         do k = KS1, KE1
            if( GRID_FZ(k) <= sdm_zupper ) then
               CDF(k) = CDF(k-1) + ( GRID_FZ(k) - GRID_FZ(k-1) )
            else
               CDF(k) = CDF(k-1)
            endif
         enddo
         if( CDF(KE1) /= 0 ) then
            CDF(1:KE1) = CDF(1:KE1) / CDF(KE1)
         endif
         CDF(KE1+1:KA1) = 1
      endif

      ! the SDs and the CDF of every CPU block
      do n = 1, nb
         KSB = KSBA(n)
         KEB = KEBA(n)
         CDFB(:) = CDF(KSB-1:KEB)
         if( ( CDFB(KE2) - CDFB(KS2-1) ) /= 0 ) then
            CDFB = ( CDFB - CDFB(KS2-1) ) / ( CDFB(KE2) - CDFB(KS2-1) )
         endif
         cdfb_all(:,n) = CDFB(:)
         sdininum_t = sdininum_s2c*( CDF(KEB) - CDF(KSB-1) ) / (nbx*nby)
         nvalid(n) = nint(sdininum_t)
      enddo

      ! the Sobol points: block n starts at idx0 + (n-1) * advance (QRANDOM_uniform with one thread)
      vtc(:,:) = 0
      recip = 0.0_DP
      idx0 = 0
      advance = 0
      if( SDM_Use_qmc ) then
         call QRANDOM_table( 4_8, vt, recip )
         vtc(:,:) = transpose( vt )
         allocate( seeds(num_threads) )
         call QRANDOM_set_seed( 4_8, 2_8**32, seeds )
         idx0 = seeds(1)
         if( mod(idx0,128_8) > 0 ) idx0 = idx0 + 128 - mod(idx0,128_8)
         lsize = max( msize, ceiling(maxval(sen-sst+1)/2.0)*2 )
         advance = 2048_8 * ( ( lsize + 2047 ) / 2048 )
      endif

      ! the aerosol terms in the operations of MP_sdm_mkinit_attribute
      do k = KS1-1, KE1-1
         if( CDFA(k) <= 0.5_RP .and. CDFA(k+1) > 0.5_RP ) then
            exit
         endif
      enddo
      if( k <= KE1-1 ) then
         alpha = ( 0.5_RP - CDFA(k) ) / (CDFA(k+1)-CDFA(k))
         DENS50 = (1.0_DP-alpha)*ATMOS_REFSTATE1D_DENS(k) + alpha*ATMOS_REFSTATE1D_DENS(k+1)
      endif
      check = 2.0_RP_MP**63.0_RP_MP
      fac_aero = 10_8**12
      aer(1)  = log(rmin_amsul)
      aer(2)  = log(rmax_amsul) - log(rmin_amsul)
      aer(3)  = 4.0_RP / 3.0_RP * ONE_PI
      aer(4)  = rho_amsul
      aer(5)  = fac_aero
      aer(6)  = log(rb1_amsul)
      aer(7)  = 2.0_DP*log(sgm1_amsul)*log(sgm1_amsul)
      aer(8)  = log(rb2_amsul)
      aer(9)  = 2.0_DP*log(sgm2_amsul)*log(sgm2_amsul)
      aer(10) = n1_amsul
      aer(11) = sqrt(2.0_DP*ONE_PI)*log(sgm1_amsul)
      aer(12) = n2_amsul
      aer(13) = sqrt(2.0_DP*ONE_PI)*log(sgm2_amsul)
      aer(14) = real(sdm_inisdnc,kind=DP) / real(sdm_sdnmlvol,kind=DP)
      aer(15) = real(sdnumasl_s2c,kind=DP)
      aer(16) = 1.0_DP/(log(rmax_amsul)-log(rmin_amsul))

      ! the coefficients of the equilibrium radius per cell, block by block as sdm_condevp_mkinit
      fac = 10**6
      fac_cubed = fac**3
      CurveF_fac = CurveF * fac
      ASL_FF_fac = ASL_FF * fac_cubed / fac_aero
      error = 1.0E-6_RP_MP
      allocate( ss(KA1,IA1,JA1), eqa(KA1,IA1,JA1) )
      ss(:,:,:) = 0.0_RP_MP
      eqa(:,:,:) = 1.0_RP_MP
      if( MP_do_condensation ) then
         dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)
         do n = 1, nb
            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            QVB  (:,:,:) = QTRC1(KSB:KEB,ISB:IEB,JSB:JEB,I_QV)
            TEMPB(:,:,:) = TEMP1(KSB:KEB,ISB:IEB,JSB:JEB)
            PRESB(:,:,:) = PRES1(KSB:KEB,ISB:IEB,JSB:JEB)
            QdryB(:,:,:) = Qdry1(KSB:KEB,ISB:IEB,JSB:JEB)
            TEMPL(:) = reshape( TEMPB, (/ dim /) )
            call ATMOS_SATURATION_psat_liq( dim, 1, dim, TEMPL(:), Es(:) )
            l = 0
            do j = JS2, JE2
            do i = IS2, IE2
            do k = KS2, KE2
               l = l + 1
               Qsat = EPSvap * QdryB(k,i,j) * Es(l) / ( PRESB(k,i,j) - Es(l) )
               ss(KSB+k-KS2,ISB+i-IS2,JSB+j-JS2) = QVB(k,i,j) / Qsat - 1.0_RP
               eqa(KSB+k-KS2,ISB+i-IS2,JSB+j-JS2) = CurveF_fac / TEMPB(k,i,j)
            enddo
            enddo
            enddo
         enddo
      endif

      call sdm_gpu_mkinit( nb, sst, nvalid, KSBA, ISBA, JSBA, KE2-KS2+1, IE2-IS2+1, JE2-JS2+1, cdfb_all,  &
                           merge(1, 0, SDM_INIT_Use_dens), merge(1, 0, SDM_Use_qmc), vtc, recip, idx0, advance, &
                           merge(1, 0, sd_alpha < 1.0_DP), nmesh, iters, tx, tcdf, tdist,                        &
                           merge(1, 0, sd_alpha == 0.0_DP), n1_amsul+n2_amsul,                                    &
                           aer, ATMOS_REFSTATE1D_DENS, DENS50, merge(1, 0, rounding_mode == "stochastic"),       &
                           check, merge(1, 0, MP_do_condensation), ss, eqa, aslion(1), aslmw(1), ASL_FF_fac,     &
                           error, merge(1, 0, SDM_FLAG_tracking), sdvnum, nmax, nmin, over )

      do n = 1, nb
         sen2(n) = sst(n) + nvalid(n) - 1
      enddo
      LOG_INFO("MP_sdm_mkinit",*) "maximum / minimum number of droplets (multiplicity) :", maxval(nmax), minval(nmin)
      if( over /= 0 ) then
         LOG_ERROR("MP_sdm_mkinit",*) "number of droplets exceeds upper range of",IP_ND,"byte integer"
         call PRC_abort
      end if

      allocate( gpu_sst0(nb), gpu_sen0(nb) )
      gpu_sst0(:) = sst(:)
      gpu_sen0(:) = sen(:)
      gpu_loaded = .true.

      return
   end subroutine MP_sdm_gpu_mkinit

   !> SD history in the resident GPU mode: the SDs to write are selected on the device and copied into
   !> pinned host memory (sdm_gpu_history_stage) in the order of the CPU block layout, so that
   !> sdm_history_write writes the same SDs in the same order as from the CPU block layout. The write
   !> (NetCDF, compression) is queued to the output worker (MP_sdm_gpu_history_job), which waits for
   !> the copies; the model waits only for the number of SDs.
   subroutine MP_sdm_gpu_history_write
      use iso_c_binding, only: &
         c_ptr, c_funloc, c_size_t
      use scale_prc, only: &
         PRC_myrank, &
         PRC_abort
      use scale_time, only: &
         TIME_NOWDAYSEC
      type(c_ptr) :: stage
      integer :: nsel
      logical :: all

      all = .not. SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED
      !$acc host_data use_device(TEMP1)
      stage = sdm_gpu_history_stage( TEMP1, aslion(1), aslmw(1), merge(1, 0, all), nb, nbx, nby, KSBA, ISBA, JSBA, &
                                     KE2-KS2+1, IE2-IS2+1, JE2-JS2+1, merge(1, 0, SDM_FLAG_tracking), PRC_myrank, &
                                     TIME_NOWDAYSEC, nsel )
      !$acc end host_data

      if( file_aio_job_c( c_funloc(MP_sdm_gpu_history_job), stage, int(nsel, c_size_t) * 41_c_size_t ) /= 0 ) then
         LOG_ERROR("MP_sdm_gpu_history_write",*) 'cannot queue the SD history to the output worker'
         call PRC_abort
      endif

      return
   end subroutine MP_sdm_gpu_history_write

   !> The write of MP_sdm_gpu_history_write, called by the output worker with the stage of the SDs;
   !> returns the first NetCDF error, which the main thread reports at the next FILE_aio_wait
   function MP_sdm_gpu_history_job( stage ) result( status ) bind(C)
      use iso_c_binding, only: &
         c_int, c_ptr, c_double, c_f_pointer, c_int8_t, c_int32_t, c_int64_t
      use m_sdm_common, only: &
         INVALID, &
         tracking_id
      use m_sdm_file, only: &
         sdm_history_write, &
         sdm_file_in_worker, &
         sdm_file_worker_status
      type(c_ptr), value :: stage
      integer(c_int) :: status

      type(c_ptr) :: p_start, p_n, p_rk, p_ri, p_rj, p_r, p_asl, p_act, p_id, p_irank, p_prank
      integer(c_int)     :: nsel
      real(c_double)     :: time
      integer(c_int32_t), pointer :: start(:), id(:), irank(:), prank(:)
      integer(c_int64_t), pointer :: sn(:)
      real(RP_MP),        pointer :: rk(:), ri(:), rj(:), r(:), asl(:)
      integer(c_int8_t),  pointer :: act(:)
      logical(1), allocatable :: activated(:)
      integer,    allocatable :: hsst(:), hsen(:)
      type(tracking_id) :: tid
      integer :: num, n

      if( sdm_gpu_history_wait( stage ) /= 0 ) then
         call sdm_gpu_history_release( stage )
         status = -1001  ! FILE_STAGED_ERROR (scale_file_staged.h)
         return
      endif
      call sdm_gpu_history_buffers( stage, nsel, time, p_start, p_n, p_rk, p_ri, p_rj, p_r, p_asl, p_act, &
                                    p_id, p_irank, p_prank )
      ! an empty slot behind the SDs: HISTORY_PARTICLE_write_npb reads the entry after the last one
      num = nsel
      if( nsel < sdnum_s2c ) num = nsel + 1
      call c_f_pointer( p_start, start, (/ nb+1 /) )
      call c_f_pointer( p_n,  sn, (/ num /) )
      call c_f_pointer( p_rk, rk, (/ num /) )
      call c_f_pointer( p_ri, ri, (/ num /) )
      call c_f_pointer( p_rj, rj, (/ num /) )
      call c_f_pointer( p_r,  r,  (/ num /) )
      call c_f_pointer( p_asl, asl, (/ num /) )
      allocate( activated(num), hsst(nb), hsen(nb) )
      if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then
         activated(1:nsel) = .true.
      else
         call c_f_pointer( p_act, act, (/ num /) )
         do n = 1, nsel
            activated(n) = act(n) /= 0
         enddo
      endif
      if( num > nsel ) then
         rk(num) = INVALID
         ri(num) = INVALID
         rj(num) = INVALID
         sn(num) = 0
         r(num) = 0.0_RP_MP
         asl(num) = 0.0_RP_MP
         activated(num) = .false.
      endif
      do n = 1, nb
         hsst(n) = start(n) + 1
         hsen(n) = start(n+1)
      enddo
      if( SDM_FLAG_tracking ) then
         call c_f_pointer( p_id, id, (/ num /) )
         call c_f_pointer( p_irank, irank, (/ num /) )
         call c_f_pointer( p_prank, prank, (/ num /) )
         allocate( tid%id(num), tid%irank(num), tid%prank(num) )
         tid%id(1:nsel) = id(1:nsel)
         tid%irank(1:nsel) = irank(1:nsel)
         tid%prank(1:nsel) = prank(1:nsel)
         if( num > nsel ) then
            tid%id(num) = 0
            tid%irank(num) = 0
            tid%prank(num) = 0
         endif
      endif

      sdm_file_in_worker = .true.
      sdm_file_worker_status = 0  ! NF90_NOERR
      call sdm_history_write( fid, num, sdnumasl_s2c, rk, ri, rj, sn, r, asl, &
                              SDM_FLAG_tracking, tid, activated, SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, &
                              nb, hsst, hsen, time=time )
      sdm_file_in_worker = .false.
      status = sdm_file_worker_status
      call sdm_gpu_history_release( stage )

      return
   end function MP_sdm_gpu_history_job
#endif

   subroutine MP_sdm_adjustment_ipos( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE, &
      DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, &
      TEMP, PRES, Qdry, CPtot, CVtot, dt, &
      GRID_FZ, GRID_FX, GRID_FY, ivolume,   &
      SFLX_rain,  &
      sdnum, sdnumasl,  &
      sdqk, sdqi, sdqj, idx, &
      sdn, sdr, sdasl,  &
      sdtrackid )
      use scale_comm_cartesC, only: &
         COMM_vars8, COMM_vars, &
         COMM_wait
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_3Dto2Dtopology
      use scale_tracer
      use scale_atmos_thermodyn, only: &
         ATMOS_THERMODYN_specific_heat
      use scale_atmos_diagnostic, only: &
         ATMOS_DIAGNOSTIC_get_therm_rhot
      use m_sdm_common, only: &
         INVALID => INVALID_POS, &
         nt => num_threads, &
         INVALID_POS, &
         QG => QGRID
      use m_sdm_idutil, only: &
         get_particle_cell_index
      use m_sdm_sd2fluid, only: &
         sdm_sd2rhow, sdm_sd2rhow_reduction, sdm_sd2rhow_scaling, &
         sdm_flag_cloudy_grids
      use m_sdm_condensation_water, only: &
         sdm_condevp, sdm_condevp_calc_coef, sdm_condevp_calc_evolution, &
         sdm_condevp_update, sdm_is_activated
      use m_sdm_coalescence, only: &
         sdm_coales_preparation, sdm_coales_ipos
      use m_sdm_motion, only: &
         sdm_getvz, sdm_getvz_ipos, sdm_momtrans, &
         particle_advection_cgrid_dci1_rk2_ipos, &
         particle_advection_cgrid_dci2_rk2_ipos, &
         get_velocity, get_derivative_of_velocity
      use m_sdm_boundary, only: &
         sdm_boundary

      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE

      real(RP), intent(inout) :: DENS(KA,IA,JA)
      real(RP), intent(inout) :: MOMZ(KA,IA,JA)
      real(RP), intent(inout) :: MOMX(KA,IA,JA)
      real(RP), intent(inout) :: MOMY(KA,IA,JA)
      real(RP), intent(inout) :: RHOT(KA,IA,JA)
      real(RP), intent(inout) :: QTRC(KA,IA,JA,QA_MP)
      real(RP), intent(inout) :: TEMP(KA,IA,JA), PRES(KA,IA,JA)
      real(RP), intent(inout) :: Qdry(KA,IA,JA)
      real(RP), intent(inout) :: CPtot(KA,IA,JA)
      real(RP), intent(inout) :: CVtot(KA,IA,JA)

      real(DP), intent(in)  :: dt
      real(RP), intent(in)  :: GRID_FZ(0:KA), GRID_FX(0:IA), GRID_FY(0:JA)
      real(RP), intent(in)  :: ivolume(KA,IA,JA)

      real(RP), intent(out) :: SFLX_rain(IA,JA)! precipitation rate and accumlation [m]

      integer, intent(in)   :: sdnum, sdnumasl

      integer(IP_POS), intent(inout) :: sdqk(1:sdnum)
      integer(IP_POS), intent(inout) :: sdqi(1:sdnum)
      integer(IP_POS), intent(inout) :: sdqj(1:sdnum)
      integer(IP_IDX), intent(inout) :: idx(sdnum)

      integer(IP_ND), intent(inout) :: sdn(1:sdnum)
      real(RP_MP), intent(inout)    :: sdr(1:sdnum)
      real(RP_MP), intent(inout)    :: sdasl(1:sdnum*sdnumasl)
      type(tracking_id), intent(inout) :: sdtrackid

      ! thread local variables
      integer :: sdnum_t ! number of super droplets (truncated unnecessary buffer)
      real(RP)    :: DENSB(KS2:KE2,IS2:IE2,JS2:JE2), QdryB(KS2:KE2,IS2:IE2,JS2:JE2), QVB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2), PRESB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP)    :: rhowB(KS2:KE2,IS2:IE2,JS2:JE2,2)
      real(RP)    :: ivolumeB(KS2:KE2,IS2:IE2,JS2:JE2), iareaB(IS2:IE2,JS2:JE2)
      real(RP)    :: SFLX_rainB(IS2:IE2,JS2:JE2)

      integer,  parameter :: BHALO=1
      integer(IP_VEL) :: VELZB(KS2-BHALO-1:KE2+BHALO,IS2-BHALO:IE2+BHALO,JS2-BHALO:JE2+BHALO)
      integer(IP_VEL) :: DVELZB(KS2-BHALO-1:KE2+BHALO,IS2-BHALO:IE2+BHALO,JS2-BHALO:JE2+BHALO,2)
      integer(IP_VEL) :: VELXB(IS2-BHALO-1:IE2+BHALO,KS2-BHALO:KE2+BHALO,JS2-BHALO:JE2+BHALO)
      integer(IP_VEL) :: DVELXB(IS2-BHALO-1:IE2+BHALO,KS2-BHALO:KE2+BHALO,JS2-BHALO:JE2+BHALO,2)
      integer(IP_VEL) :: VELYB(JS2-BHALO-1:JE2+BHALO,KS2-BHALO:KE2+BHALO,IS2-BHALO:IE2+BHALO)
      integer(IP_VEL) :: DVELYB(JS2-BHALO-1:JE2+BHALO,KS2-BHALO:KE2+BHALO,IS2-BHALO:IE2+BHALO,2)

      logical     :: flag_cloudy((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1))
      integer     :: num_cloud_droplets
      integer     :: sort_freq((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1) ! number of super-droplets in each grid
      integer     :: sort_tag((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1)  ! accumulated number of super-droplets in each grid
      integer     :: num_merged

      real(RP_MP) :: SS_grid(KS2:KE2,IS2:IE2,JS2:JE2), eq_a_grid(KS2:KE2,IS2:IE2,JS2:JE2), dtivfdk_grid(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: rhow_t((IE2-IS2+1)*(JE2-JS2+1)*(KE2-KS2+1)+1, 2)

      integer :: pb, sdnum_t2, sst_tb, sen_tb
      integer,parameter :: blocksize = 1024

      real(RP) :: DZ, DX, DY
      integer :: sst_t, sen_t
      integer :: KSB, KEB
      integer :: ISB, IEB
      integer :: JSB, JEB
      integer :: dim
      integer :: t, n, k, i, j

      ! Calculate super-droplets process. (order: adjustment->tendency )
      !   1 : motion of super-droplets (advection, terminal velocity) + momentum transfer between fluid and particle
      !   2 : condensation / evaporation
      !   3 : stochastic coalescence

      !=== 1 : motion of super-droplets ===!

      if( MP_do_movement ) then

        call PROF_rapstart('MP_SDM_comm_vars', 2)
        call COMM_vars( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
        call PROF_rapend('MP_SDM_comm_vars', 2)
        call PROF_rapstart('MP_SDM_comm_wait', 2)
        call COMM_wait( DENS(:,:,:), I_COMM_DENS_SDM, gid=gid, recv_dir = recv_dir )
        call PROF_rapend('MP_SDM_comm_wait', 2)

         call get_velocity( KA, KS, KE, IA, IS, IE, JA, JS, JE,   & ! [IN]
            & DENS(:,:,:), MOMZ(:,:,:), MOMX(:,:,:), MOMY(:,:,:), & ! [IN]
            & RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR) )   ! [OUT]

         call PROF_rapstart('MP_SDM_comm_vars', 2)
         !call COMM_vars8( RWORK(:,:,:,:), I_COMM_VEL_SDM, gid=gid )
         call COMM_vars8( RWORK(:,:,:,ZDIR), I_COMM_VEL_SDM(ZDIR), gid=gid )
         call COMM_vars8( RWORK(:,:,:,XDIR), I_COMM_VEL_SDM(XDIR), gid=gid )
         call COMM_vars8( RWORK(:,:,:,YDIR), I_COMM_VEL_SDM(YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_vars', 2)

         call PROF_rapstart('MP_SDM_comm_wait', 2)
         !call COMM_wait ( RWORK(:,:,:,:), I_COMM_VEL_SDM(:), gid=gid )
         call COMM_wait ( RWORK(:,:,:,ZDIR), I_COMM_VEL_SDM(ZDIR), gid=gid )
         call COMM_wait ( RWORK(:,:,:,XDIR), I_COMM_VEL_SDM(XDIR), gid=gid )
         call COMM_wait ( RWORK(:,:,:,YDIR), I_COMM_VEL_SDM(YDIR), gid=gid )
         call PROF_rapend('MP_SDM_comm_wait', 2)

         DZ = GRID_FZ(1) - GRID_FZ(0)
         DX = GRID_FX(1) - GRID_FX(0)
         DY = GRID_FY(1) - GRID_FY(0)

         if( SDM_DCI_Order == 2 ) then

            if( IS >= 4 .and. JS >= 4 ) then ! IHALO, JHALO >= 3
               ISB = IS-2
               IEB = IE+2
               JSB = JS-2
               JEB = JE+2
            else
               ISB = IS
               IEB = IE
               JSB = JS
               JEB = JE
            endif

            call get_derivative_of_velocity( KA, KS, KE, IA, ISB, IEB, JA, JSB, JEB, & ! [IN]
               RWORK(:,:,:,ZDIR), RWORK(:,:,:,XDIR), RWORK(:,:,:,YDIR), DZ, DX, DY,        & ! [IN]
               RWORK2(:,:,:,1,ZDIR), RWORK2(:,:,:,2,ZDIR),                               & ! [OUT]
               RWORK2(:,:,:,1,XDIR), RWORK2(:,:,:,2,XDIR),                               & ! [OUT]
               RWORK2(:,:,:,1,YDIR), RWORK2(:,:,:,2,YDIR)                                ) ! [OUT]

            if( BHALO > 1 .AND. ( .NOT. ( IS >= 4 .and. JS >= 4 ) ) ) then ! IHALO, JHALO <= 2

               call PROF_rapstart('MP_SDM_comm_vars', 2)
               call COMM_vars8( RWORK2(:,:,:,1,ZDIR), I_COMM_DVEL_SDM(1,ZDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,ZDIR), I_COMM_DVEL_SDM(2,ZDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,1,XDIR), I_COMM_DVEL_SDM(1,XDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,XDIR), I_COMM_DVEL_SDM(2,XDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,1,YDIR), I_COMM_DVEL_SDM(1,YDIR), gid=gid )
               call COMM_vars8( RWORK2(:,:,:,2,YDIR), I_COMM_DVEL_SDM(2,YDIR), gid=gid )
               call PROF_rapend('MP_SDM_comm_vars', 2)

               call PROF_rapstart('MP_SDM_comm_wait', 2)
               call COMM_wait ( RWORK2(:,:,:,1,ZDIR), I_COMM_DVEL_SDM(1,ZDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,ZDIR), I_COMM_DVEL_SDM(2,ZDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,1,XDIR), I_COMM_DVEL_SDM(1,XDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,XDIR), I_COMM_DVEL_SDM(2,XDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,1,YDIR), I_COMM_DVEL_SDM(1,YDIR), gid=gid )
               call COMM_wait ( RWORK2(:,:,:,2,YDIR), I_COMM_DVEL_SDM(2,YDIR), gid=gid )
               call PROF_rapend('MP_SDM_comm_wait', 2)

            endif

         endif

         call PROF_rapstart('MP_SDM_tracking', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, t, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim, k, i, j) &
         !$omp private(DENSB, TEMPB, PRESB) &
         !$omp private(VELZB, DVELZB, VELXB, DVELXB, VELYB, DVELYB )
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            if( sdnum_t == 0 ) cycle

            !! evaluate the terminal velocity
            if( MP_do_precipitation ) then

               KSB = KSBA(n)
               KEB = KEBA(n)
               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)
               dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

               DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
               PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_getvz_ipos( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:),                   & ! [IN]
                  sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t), real( 1.0_RP / DZ * dt * QG, RP_MP ), & ! [IN]
                   pwork_t_ip(1:sdnum_t,t) )                                                           ! [OUT]

            else

               pwork_t_ip(1:sdnum_t,t) = 0.0_RP_MP

            endif

            ! 2nd order Runge-Kutta

            KSB = KSBA(n) - BHALO - 1
            KEB = KEBA(n) + BHALO
            ISB = ISBA(n) - BHALO
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO
            JEB = JEBA(n) + BHALO

            !VELZB (:,:,:)   = RWORK (KSB:KEB,ISB:IEB,JSB:JEB,  ZDIR) / DZ * dt
            !DVELZB(:,:,:,1) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,1,ZDIR) * DX / DZ * dt
            !DVELZB(:,:,:,2) = RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,2,ZDIR) * DY / DZ * dt
            VELZB (:,:,:)   = nint( RWORK (KSB:KEB,ISB:IEB,JSB:JEB,  ZDIR) / DZ * dt * QG )
            DVELZB(:,:,:,1) = nint( RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,1,ZDIR) * DX / DZ * dt * QG )
            DVELZB(:,:,:,2) = nint( RWORK2(KSB:KEB,ISB:IEB,JSB:JEB,2,ZDIR) * DY / DZ * dt * QG )

            KSB = KSBA(n) - BHALO
            KEB = KEBA(n) + BHALO

            ISB = ISBA(n) - BHALO-1
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO
            JEB = JEBA(n) + BHALO

            do j = JSB, JEB
               do k = KSB, KEB
                  do i = ISB, IEB
                     !VELXB (i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1)   = RWORK (k,i,j,  XDIR) / DX * dt
                     !DVELXB(i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1,1) = RWORK2(k,i,j,1,XDIR) * DY / DX * dt
                     !DVELXB(i-ISB+IS2-2,k-KSB+KS2-1,j-JSB+JS2-1,2) = RWORK2(k,i,j,2,XDIR) * DZ / DX * dt
                     VELXB (i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO)   = nint( RWORK (k,i,j,  XDIR) / DX * dt * QG )
                     DVELXB(i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO,1) = nint( RWORK2(k,i,j,1,XDIR) * DY / DX * dt * QG )
                     DVELXB(i-ISB+IS2-BHALO-1,k-KSB+KS2-BHALO,j-JSB+JS2-BHALO,2) = nint( RWORK2(k,i,j,2,XDIR) * DZ / DX * dt * QG )
                  enddo
               enddo
            enddo

            ISB = ISBA(n) - BHALO
            IEB = IEBA(n) + BHALO
            JSB = JSBA(n) - BHALO-1
            JEB = JEBA(n) + BHALO

            do i = ISB, IEB
               do k = KSB, KEB
                  do j = JSB, JEB
                     !VELYB (j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1)   = RWORK (k,i,j,  YDIR) / DY * dt
                     !DVELYB(j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1,1) = RWORK2(k,i,j,1,YDIR) * DX / DY * dt
                     !DVELYB(j-JSB+JS2-2,k-KSB+KS2-1,i-ISB+IS2-1,2) = RWORK2(k,i,j,2,YDIR) * DZ / DY * dt
                     VELYB (j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO)   = nint( RWORK (k,i,j,  YDIR) / DY * dt * QG )
                     DVELYB(j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO,1) = nint( RWORK2(k,i,j,1,YDIR) * DX / DY * dt * QG )
                     DVELYB(j-JSB+JS2-BHALO-1,k-KSB+KS2-BHALO,i-ISB+IS2-BHALO,2) = nint( RWORK2(k,i,j,2,YDIR) * DZ / DY * dt * QG )
                  enddo
               enddo
            enddo

            if( SDM_DCI_Order == 2 ) then

               call particle_advection_cgrid_dci2_rk2_ipos( KS2, KE2, IS2, IE2, JS2, JE2, BHALO,                        & ! [IN]
                  VELZB(:,:,:), VELXB(:,:,:), VELYB(:,:,:),                                                             & ! [IN]
                  DVELZB(:,:,:,1), DVELZB(:,:,:,2), DVELXB(:,:,:,1), DVELXB(:,:,:,2), DVELYB(:,:,:,1), DVELYB(:,:,:,2), & ! [IN]
                  sdnum_t, pwork_t_ip(1:sdnum_t,t),                                                                     & ! [IN]
                  sdqk(sst_t:sen_t), sdqi(sst_t:sen_t), sdqj(sst_t:sen_t) )                                               ! [OUT]

            elseif( SDM_DCI_Order == 1 ) then

               call particle_advection_cgrid_dci1_rk2_ipos( KS2, KE2, IS2, IE2, JS2, JE2, BHALO,                        & ! [IN]
                  VELZB(:,:,:), VELXB(:,:,:), VELYB(:,:,:),                                                             & ! [IN]
                  sdnum_t, pwork_t_ip(1:sdnum_t,t),                                                                     & ! [IN]
                  sdqk(sst_t:sen_t), sdqi(sst_t:sen_t), sdqj(sst_t:sen_t) )                                               ! [OUT]

            endif

         enddo

         call PROF_rapend('MP_SDM_tracking', 2)

      endif

      !=== 2 : condensation / evaporation ===!
      if( MP_do_condensation ) then

         call PROF_rapstart('MP_SDM_condensation', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, i, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(ivolumeB, rhowB, QVB, TEMPB, PRESB, QdryB ) &
         !$omp private(t, pb, sdnum_t2, sst_tb, sen_tb, SS_grid, eq_a_grid, dtivfdk_grid, rhow_t )
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            rhow_t(:,1) = 0.0_RP
            rhow_t(:,2) = 0.0_RP

            if( sdnum_t > 0 ) then

               QVB  (:,:,:) = QTRC(KSB:KEB,ISB:IEB,JSB:JEB,I_QV)
               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
               PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)
               QdryB(:,:,:) = Qdry(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_condevp_calc_coef( &
                  dim, QVB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), QdryB(:,:,:), dt, & ! [IN]
                  SS_grid(:,:,:), eq_a_grid(:,:,:), dtivfdk_grid(:,:,:) )          ! [OUT]

            endif

            ! blocking
            do pb = sst_t, sen_t, blocksize

               sdnum_t2 = min(sen_t-pb+1, blocksize)
               sst_tb = pb
               sen_tb = pb + sdnum_t2 - 1

               pwork_t_rp(1:sdnum_t2,t) = sdr(sst_tb:sen_tb)
               call sdm_condevp_calc_evolution( &
                  dim, SS_grid(:,:,:), eq_a_grid(:,:,:), dtivfdk_grid(:,:,:), dt, & ! [IN]
                  SDM_ventilation,                                   & ! [IN]
                  sdnum_t2, sdnumasl, idx(sst_tb:sen_tb), sdasl(sst_tb:sen_tb),   & ! [IN]
                  aslmw(:), aslion(:),                                            & ! [IN]
                  sdr(sst_tb:sen_tb) )                                              ! [INOUT]

               call sdm_sd2rhow_reduction( dim, &
                  sdnum_t2, idx(sst_tb:sen_tb), sdn(sst_tb:sen_tb), pwork_t_rp(1:sdnum_t2,t), sdr(sst_tb:sen_tb), & ! [IN]
                  rhow_t(:,1), rhow_t(:,2) )                                                                        ! [OUT]

            enddo

            ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)
            call sdm_sd2rhow_scaling( dim, ivolumeB(:,:,:),  & ! [IN]
               rhow_t(:,1), rhow_t(:,2),                     & ! [IN]
               rhowB(:,:,:,1), rhowB(:,:,:,2) )                ! [OUT]

            RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = rhowB(:,:,:,1)
            RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = rhowB(:,:,:,2)

         enddo

         call PROF_rapend('MP_SDM_condensation', 2)

         ! exchange the vapor and heat to fluid variables
         call sdm_condevp_update(KA, KS, KE, IA, IS, IE, JA, JS, JE, RWORK(:,:,:,1), RWORK(:,:,:,2), & ! [IN]
            DENS(:,:,:), RHOT(:,:,:), QTRC(:,:,:,I_QV), CPtot(:,:,:), CVtot(:,:,:),                  & ! [INOUT]
            TEMP(:,:,:), PRES(:,:,:) )                                                                 ! [OUT]

         if( MP_do_movement ) then
            call sdm_momtrans( KA, KS, KE, IA, IS, IE, JA, JS, JE, & ! [IN]
               RWORK(:,:,:,2), dt,                                 & ! [IN]
               MOMZ(:,:,:) )                                         ! [INOUT]
         endif

      endif

      !=== 3 : stochastic coalescence ===!

      if( MP_do_autoconversion ) then

         call PROF_rapstart('MP_SDM_autoconversion', 2)

         !$omp parallel do OMP_SCHEDULE_SDM_ &
         !$omp private(n, t, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
         !$omp private(ivolumeB, DENSB, TEMPB, PRESB, flag_cloudy, num_cloud_droplets, sort_freq, sort_tag, num_merged)
         do n = 1, nb
            t = 1
            !$ t = omp_get_thread_num() + 1

            sst_t = sst(n)
            !sen_t = sen(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            if( sdnum_t == 0 ) cycle

            KSB = KSBA(n)
            KEB = KEBA(n)
            ISB = ISBA(n)
            IEB = IEBA(n)
            JSB = JSBA(n)
            JEB = JEBA(n)
            dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

            if( SDM_Do_coalescence_noncloudy_grids ) then

               !! evaluate the terminal velocity
               if( MP_do_precipitation ) then

                  DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
                  TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)
                  PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

                  call sdm_getvz( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), & ! [IN]
                     sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t),                & ! [IN]
                     pwork_t_rp(1:sdnum_t,t) )                                     ! [OUT]

               endif

               call sdm_coales_preparation( dim, sdnum_t,                & ! [IN]
                  idx(sst_t:sen_t),                                      & ! [IN]
                  sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t) )  ! [OUT]

               ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_coales_ipos( dim, dt, ivolumeB(:,:,:), coal_substep,                 & ! [IN]
                  sdnum_t, sdnumasl, pwork_t_rp(1:sdnum_t,t),                                & ! [IN]
                  sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t),                     & ! [IN]
                  idx(sst_t:sen_t), sdqk(sst_t:sen_t), sdqi(sst_t:sen_t), sdqj(sst_t:sen_t), & ! [INOUT]
                  sdn(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t),                    & ! [INOUT]
                  num_merged )                                                                 ! [OUT]

               sdvnum(n) = sdvnum(n) - num_merged

            else

               TEMPB(:,:,:) = TEMP(KSB:KEB,ISB:IEB,JSB:JEB)

               call sdm_is_activated( dim, TEMPB(:,:,:),                  & ! [IN]
                  sdnum_t, sdnumasl,                                      & ! [IN]
                  idx(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t), & ! [IN]
                  aslmw(:), aslion(:),                                    & ! [IN]
                  is_activated_t(1:sdnum_t,t), num_cloud_droplets )         ! [OUT]

               if( num_cloud_droplets > 0 ) then

                  call sdm_flag_cloudy_grids( dim,                           & ! [IN]
                     sdnum_t, idx(sst_t:sen_t), is_activated_t(1:sdnum_t,t), & ! [IN]
                     flag_cloudy(:) )                                          ! [OUT]

                  !! evaluate the terminal velocity
                  if( MP_do_precipitation ) then

                     DENSB(:,:,:) = DENS(KSB:KEB,ISB:IEB,JSB:JEB)
                     PRESB(:,:,:) = PRES(KSB:KEB,ISB:IEB,JSB:JEB)

                     call sdm_getvz( dim, DENSB(:,:,:), TEMPB(:,:,:), PRESB(:,:,:), & ! [IN]
                        sdnum_t, idx(sst_t:sen_t), sdr(sst_t:sen_t),                & ! [IN]
                        pwork_t_rp(1:sdnum_t,t),                                    & ! [OUT]
                        flag_cloudy(:) )                                              ! [IN,OPTIONAL]

                  endif

                  ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

                  call sdm_coales_preparation( dim, sdnum_t,                & ! [IN]
                     idx(sst_t:sen_t),                                      & ! [IN]
                     sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t), & ! [IN]
                     flag_cloudy(:) )                                         ! [IN, OPTIONAL]

                  call sdm_coales_ipos( dim, dt, ivolumeB(:,:,:), coal_substep,                 & ! [IN]
                     sdnum_t, sdnumasl, pwork_t_rp(1:sdnum_t,t),                                & ! [IN]
                     sort_freq(:), sort_tag(:), coales_pair_t(1:sdnum_t,t),                     & ! [IN]
                     idx(sst_t:sen_t), sdqk(sst_t:sen_t), sdqi(sst_t:sen_t), sdqj(sst_t:sen_t), & ! [INOUT]
                     sdn(sst_t:sen_t), sdr(sst_t:sen_t), sdasl(sst_t:sen_t),                    & ! [INOUT]
                     num_merged )                                                                 ! [OUT]

                  sdvnum(n) = sdvnum(n) - num_merged

               endif

            endif

         enddo

         call PROF_rapend('MP_SDM_autoconversion', 2)

      endif

      if( MP_do_movement ) then

         call PROF_rapstart('MP_SDM_data_movement', 2)

         call sdm_boundary( &
            pid,                          & ! [IN]
            KS2, KE2, IS2, IE2, JS2, JE2, & ! [IN]
            sdnum, sdnumasl,              & ! [IN]
            nb, nbz, nbx, nby, sst, sen,  & ! [IN]
            SDM_FLAG_tracking,            & ! [IN]
            MP_do_precipitation,          & ! [IN]
            IA, JA, ISBA(:), IEBA(:),     & ! [IN]
            JSBA(:), JEBA(:),             & ! [IN]
            iarea(:,:), dt,               & ! [IN]
            sen2(:), sdvnum(:),           & ! [INOUT]
            sdqk(:), sdqi(:), sdqj(:),    & ! [INOUT]
            sdn(:), sdr(:), sdasl(:),     & ! [INOUT]
            sdtrackid, idx,               & ! [INOUT]
            SFLX_rain                     ) ! [OUT]


         call PROF_rapend('MP_SDM_data_movement', 2)

      endif

      return
   end subroutine MP_sdm_adjustment_ipos

   !-----------------------------------------------------------------------------
   subroutine ATMOS_PHY_MP_sdm_restart_read
      use m_sdm_file, only: &
         sdm_restart_read
      implicit none

      LOG_NEWLINE
      LOG_INFO("ATMOS_PHY_MP_sdm_restart_read",*) 'Open restart file (ATMOS PHY MP SDM) '
      LOG_INFO("ATMOS_PHY_MP_sdm_restart_read",*) 'basename: ', trim(SDM_RESTART_IN_BASENAME)

      call FILE_aio_wait
      call PROF_rapstart('MP_SDM_restart_read', 2)
      if( SDM_movement_use_int ) then
         call sdm_restart_read(SDM_RESTART_IN_BASENAME,sdnum_s2c,sdnumasl_s2c,sdqk_s2c,sdqi_s2c,sdqj_s2c,sdn_s2c,sdr_s2c,sdasl_s2c, &
            SDM_FLAG_tracking, sdtrackid_s2c, &
            aslmw, aslion, aslrho, &
            nb, nbx, nby, nbz, DZ, DX, DY, sst, sen )
      else
         call sdm_restart_read(SDM_RESTART_IN_BASENAME,sdnum_s2c,sdnumasl_s2c,sdrk_s2c,sdri_s2c,sdrj_s2c,sdn_s2c,sdr_s2c,sdasl_s2c, &
            SDM_FLAG_tracking, sdtrackid_s2c, &
            aslmw, aslion, aslrho, &
            nb, nbx, nby, nbz, DZ, DX, DY, sst, sen )
      endif

      call PROF_rapend  ('MP_SDM_restart_read', 2)

      LOG_INFO("ATMOS_PHY_MP_sdm_restart_read",*) 'Closed restart file (ATMOS PHY MP SDM)  '

      return
   end subroutine ATMOS_PHY_MP_sdm_restart_read
   !-----------------------------------------------------------------------------
   subroutine ATMOS_PHY_MP_sdm_restart_create(otime)
      use scale_time, only: &
         TIME_gettimelabel
      use m_sdm_random_mt, only: &
         random_restart_write
      use m_sdm_file, only: &
         sdm_restart_create
      implicit none

      real(DP), intent(in) :: otime
      character(len=H_LONG)  :: basename
      character(len=19) :: timelabel

      call TIME_gettimelabel(timelabel)
      basename = trim(SDM_RESTART_OUT_BASENAME)// '_'// trim(timelabel)

#ifdef SCALE_CUDA
      if( SDM_use_cuda .and. gpu_loaded ) then
         call PROF_rapstart('MP_SDM_restart_blocks', 2)
         call MP_sdm_gpu_to_blocks( for_restart=.true. )
         call PROF_rapend  ('MP_SDM_restart_blocks', 2)
      endif
#endif

      LOG_NEWLINE
      LOG_INFO("ATMOS_PHY_MP_sdm_restart_create",*) 'Create restart file (ATMOS_PHY_MP_SDM) '
      LOG_INFO("ATMOS_PHY_MP_sdm_restart_create",*) 'basename: ', trim(basename)

      call FILE_aio_wait
      call PROF_rapstart('MP_SDM_restart_file', 2)
      if( SDM_movement_use_int ) then
         call sdm_restart_create(basename, sdnum_s2c, sdnumasl_s2c, &
            sdqk_s2c, sdqi_s2c, sdqj_s2c, sdn_s2c, sdr_s2c, sdasl_s2c, &
            SDM_FLAG_tracking, sdtrackid_s2c, &
            aslmw, aslion, aslrho, nb, DZ, DX, DY, OFFSET_Z, OFFSET_X, OFFSET_Y, sst, sen, nbx, nby, nbz )
      else
         call sdm_restart_create(basename, sdnum_s2c, sdnumasl_s2c, &
            sdrk_s2c, sdri_s2c, sdrj_s2c, sdn_s2c, sdr_s2c, sdasl_s2c, &
            SDM_FLAG_tracking, sdtrackid_s2c, &
            aslmw, aslion, aslrho, nb, DZ, DX, DY, OFFSET_Z, OFFSET_X, OFFSET_Y, sst, sen, nbx, nby, nbz )
      endif
      call PROF_rapend  ('MP_SDM_restart_file', 2)

      !--- output restart file of Random number
      call RANDOM_restart_write

      LOG_INFO("ATMOS_PHY_MP_sdm_restart_create",*) 'Closed restart file (ATMOS_PHY_MP_SDM)'

      return
   end subroutine ATMOS_PHY_MP_sdm_restart_create

   subroutine ATMOS_PHY_MP_sdm_sd2_2mombulk_of_11category(KA,KS,KE,IA,IS,IE,JA,JS,JE,DENS,TEMP,QTRC)
      use scale_atmos_grid_cartesC_gconv, only: &
         gconv_3Dto2Dtopology, &
         gconv_2Dto3Dtopology
      use m_sdm_condensation_water, only: &
         sdm_is_activated
      use m_sdm_sd2fluid, only: &
         sdm_sd2qhqcqr,sdm_sd2nhncnr
      implicit none
      integer,  parameter   :: QA   = 11
      integer,  parameter   :: I_QV = 1
      integer,  parameter   :: I_QC = 2
      integer,  parameter   :: I_QR = 3
      integer,  parameter   :: I_QI = 4
      integer,  parameter   :: I_QS = 5
      integer,  parameter   :: I_QG = 6
      integer,  parameter   :: I_NC = 7
      integer,  parameter   :: I_NR = 8
      integer,  parameter   :: I_NI = 9
      integer,  parameter   :: I_NS = 10
      integer,  parameter   :: I_NG = 11
      integer,  intent(in) :: KA, KS, KE
      integer,  intent(in) :: IA, IS, IE
      integer,  intent(in) :: JA, JS, JE
      real(RP), intent(in) :: DENS(KA,IA,JA)
      real(RP), intent(in) :: TEMP(KA,IA,JA)
      real(RP), intent(out) :: QTRC(KA,IA,JA,QA)

      real(RP) :: ivolumeB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: DENSB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: TEMPB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QHB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QCB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: QRB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NHB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NCB(KS2:KE2,IS2:IE2,JS2:JE2)
      real(RP) :: NRB(KS2:KE2,IS2:IE2,JS2:JE2)

      integer  :: n, i, j, k         ! index

      integer :: sdnum_t ! number of super droplets (truncated unnecessary buffer)
      integer :: sst_t, sen_t
      integer :: KSB, KEB, ISB, IEB, JSB, JEB
      integer :: dim
      integer :: num_cloud_droplets

      if( flag_first_call ) return

      call gconv_3Dto2Dtopology( DENS,  1, DENS1 )
      call gconv_3Dto2Dtopology( TEMP,  1, TEMP1 )

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
      !$omp private(TEMPB, num_cloud_droplets)
      do n = 1, nb

         sst_t = sst(n)
         sen_t = sen2(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)
         ISB = ISBA(n)
         IEB = IEBA(n)
         JSB = JSBA(n)
         JEB = JEBA(n)
         dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

         TEMPB(:,:,:) = TEMP1(KSB:KEB,ISB:IEB,JSB:JEB)

         call sdm_is_activated( &
            dim, TEMPB(:,:,:),                                              & ! [IN]
            sdnum_t, sdnumasl_s2c,                                          & ! [IN]
            idx(sst_t:sen_t), sdr_s2c(sst_t:sen_t),sdasl_s2c(sst_t:sen_t),  & ! [IN]
            aslmw(:), aslion(:),                                            & ! [IN]
            is_activated(sst_t:sen_t), num_cloud_droplets )                   ! [OUT]

      enddo

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
      !$omp private(ivolumeB, DENSB, QHB, QCB, QRB )
      do n = 1, nb

         sst_t = sst(n)
         sen_t = sen2(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)
         ISB = ISBA(n)
         IEB = IEBA(n)
         JSB = JSBA(n)
         JEB = JEBA(n)
         dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

         DENSB(:,:,:) = DENS1(KSB:KEB,ISB:IEB,JSB:JEB)
         ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

         call sdm_sd2qhqcqr( &
            dim, DENSB(:,:,:), ivolumeB(:,:,:),                                                      & ! [IN]
            sdnum_t,                                                                                 & ! [IN]
            idx(sst_t:sen_t), sdn_s2c(sst_t:sen_t), sdr_s2c(sst_t:sen_t), is_activated(sst_t:sen_t), & ! [IN]
            sdm_rqc2qr,                                                                              & ! [IN]
            QHB(:,:,:), QCB(:,:,:), QRB(:,:,:) )                                                       ! [OUT]

         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = QHB(:,:,:)
         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = QCB(:,:,:)
         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,3) = QRB(:,:,:)

      enddo

      call gconv_2Dto3Dtopology( RWORK(:,:,:,2),  1, QTRC(:,:,:,I_QC) )
      call gconv_2Dto3Dtopology( RWORK(:,:,:,3),  1, QTRC(:,:,:,I_QR) )

      !$omp parallel do OMP_SCHEDULE_SDM_ &
      !$omp private(n, sst_t, sen_t, sdnum_t, KSB, KEB, ISB, IEB, JSB, JEB, dim) &
      !$omp private(ivolumeB, DENSB, NHB, NCB, NRB)
      do n = 1, nb

         sst_t = sst(n)
         sen_t = sen2(n)
         sdnum_t = sen_t - sst_t + 1

         KSB = KSBA(n)
         KEB = KEBA(n)
         ISB = ISBA(n)
         IEB = IEBA(n)
         JSB = JSBA(n)
         JEB = JEBA(n)
         dim = (KE2-KS2+1)*(IE2-IS2+1)*(JE2-JS2+1)

         DENSB(:,:,:) = DENS1(KSB:KEB,ISB:IEB,JSB:JEB)
         ivolumeB(:,:,:) = ivolume(KSB:KEB,ISB:IEB,JSB:JEB)

         call sdm_sd2nhncnr( &
            dim, DENSB(:,:,:), ivolumeB(:,:,:),                                                      & ! [IN]
            sdnum_t,                                                                                 & ! [IN]
            idx(sst_t:sen_t), sdn_s2c(sst_t:sen_t), sdr_s2c(sst_t:sen_t), is_activated(sst_t:sen_t), & ! [IN]
            sdm_rqc2qr,                                                                              & ! [IN]
            NHB(:,:,:), NCB(:,:,:), NRB(:,:,:) )                                                       ! [OUT]

         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,1) = NHB(:,:,:)
         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,2) = NCB(:,:,:)
         RWORK(KSB:KEB,ISB:IEB,JSB:JEB,3) = NRB(:,:,:)

      enddo

      call gconv_2Dto3Dtopology( RWORK(:,:,:,2),  1, QTRC(:,:,:,I_NC) )
      call gconv_2Dto3Dtopology( RWORK(:,:,:,3),  1, QTRC(:,:,:,I_NR) )

   end subroutine ATMOS_PHY_MP_sdm_sd2_2mombulk_of_11category

end module scale_atmos_phy_mp_sdm
!-------------------------------------------------------------------------------
