#include "sdm_shifta.h"
#include "scalelib.h"
module m_sdm_file
   !$ use omp_lib
   use, intrinsic :: ieee_arithmetic
   use netcdf
   use scale_precision
   use scale_io
   use scale_const, only: &
      CONST_UNDEF2, CONST_UNDEF4, CONST_UNDEF8, CONST_UNDEF

   implicit none
   private

   public :: sdm_restart_create, sdm_restart_read
   public :: sdm_history_create, sdm_history_write, sdm_history_close
   public :: sdm_history_check_blocks

   public :: FILE_PARTICLE_setup
   public :: FILE_PARTICLE_finalize
   public :: FILE_PARTICLE_create
   public :: FILE_PARTICLE_open
   public :: FILE_PARTICLE_close

   public :: FILE_PARTICLE_reg
   public :: FILE_PARTICLE_reg_axis
   public :: FILE_PARTICLE_endreg

   public :: FILE_PARTICLE_write_header
   public :: FILE_PARTICLE_write
   public :: FILE_PARTICLE_read

   public :: HISTORY_PARTICLE_reg_axis
   public :: HISTORY_PARTICLE_write_steps
   public :: HISTORY_PARTICLE_write

   interface sdm_restart_create
      module procedure sdm_restart_create
      module procedure sdm_restart_create_ipos
   end interface sdm_restart_create

   interface sdm_restart_read
      module procedure sdm_restart_read
      module procedure sdm_restart_read_ipos
   end interface sdm_restart_read

   interface sdm_history_write
      module procedure sdm_history_write
      module procedure sdm_history_write_ipos
   end interface sdm_history_write

   interface HISTORY_PARTICLE_write
      module procedure HISTORY_PARTICLE_write_rdp
      module procedure HISTORY_PARTICLE_write_rsp
      module procedure HISTORY_PARTICLE_write_i1
      module procedure HISTORY_PARTICLE_write_i2
      module procedure HISTORY_PARTICLE_write_i4
      module procedure HISTORY_PARTICLE_write_i8
      module procedure HISTORY_PARTICLE_write_logical
      module procedure HISTORY_PARTICLE_write_2d_rdp
      module procedure HISTORY_PARTICLE_write_2d_rsp
   end interface

   interface HISTORY_PARTICLE_write_iptoi2
      module procedure HISTORY_PARTICLE_write_i4toi2
      module procedure HISTORY_PARTICLE_write_i8toi2
   end interface

   interface HISTORY_PARTICLE_write_rptoi2
      module procedure HISTORY_PARTICLE_write_rdptoi2
      module procedure HISTORY_PARTICLE_write_rsptoi2
   end interface

   interface HISTORY_PARTICLE_write_rp_log10
      module procedure HISTORY_PARTICLE_write_rdp_log10
      module procedure HISTORY_PARTICLE_write_rsp_log10
   end interface

   interface FILE_PARTICLE_reg_attribute
      module procedure FILE_PARTICLE_reg_attribute_rsp
      module procedure FILE_PARTICLE_reg_attribute_rdp
      module procedure FILE_PARTICLE_reg_attribute_i2
      module procedure FILE_PARTICLE_reg_attribute_isp
      module procedure FILE_PARTICLE_reg_attribute_idp
      module procedure FILE_PARTICLE_reg_attribute_char
   end interface FILE_PARTICLE_reg_attribute

   interface FILE_PARTICLE_write_axis
      module procedure FILE_PARTICLE_write_axis_rsp
      module procedure FILE_PARTICLE_write_axis_rdp
   end interface FILE_PARTICLE_write_axis

   interface FILE_PARTICLE_write
      module procedure FILE_PARTICLE_write_rdp
      module procedure FILE_PARTICLE_write_rsp
      module procedure FILE_PARTICLE_write_2d_rdp
      module procedure FILE_PARTICLE_write_2d_rsp
      module procedure FILE_PARTICLE_write_i2
      module procedure FILE_PARTICLE_write_i4
      module procedure FILE_PARTICLE_write_i8
   end interface

   interface FILE_PARTICLE_read_axis
      module procedure FILE_PARTICLE_read_axis_rsp
      module procedure FILE_PARTICLE_read_axis_rdp
   end interface FILE_PARTICLE_read_axis

   interface FILE_PARTICLE_read
      module procedure FILE_PARTICLE_read_rdp
      module procedure FILE_PARTICLE_read_rsp
      module procedure FILE_PARTICLE_read_2d_rdp
      module procedure FILE_PARTICLE_read_2d_rsp
      module procedure FILE_PARTICLE_read_i2
      module procedure FILE_PARTICLE_read_i4
      module procedure FILE_PARTICLE_read_i8
   end interface

   character(len=H_MID) :: FILE_HISTORY_PARTICLE_H_TITLE = 'SCALE-RM FILE_PARTICLE OUTPUT' !< title of the output file

   ! namelist variables
   integer              :: FILE_PARTICLE_DEFLATE_LEVEL = 2
#ifdef SDM_H5CHUNK
   logical              :: FILE_PARTICLE_PARALLEL_CHUNKS = .true. !< SD restart: the chunks are compressed and expanded by several threads (sdm_h5chunk.c)
#else
   logical              :: FILE_PARTICLE_PARALLEL_CHUNKS = .false. !< SD restart through NetCDF only (built without SCALE_HDF5_LIBS)
#endif

#ifdef SDM_H5CHUNK
   ! sdm_h5chunk.c: HDF5 direct chunk writes and reads of the SD restart variables (built when SCALE_HDF5_LIBS is given)
   interface
      function sdm_h5_open( fname, write ) result( fid ) bind(C, name='sdm_h5_open')
         use, intrinsic :: iso_c_binding, only: c_char, c_int64_t, c_int
         character(kind=c_char), intent(in) :: fname(*)
         integer(c_int), value :: write
         integer(c_int64_t) :: fid
      end function sdm_h5_open
      function sdm_h5_read_var( fid, name, data, n, elem ) result( err ) bind(C, name='sdm_h5_read_var')
         use, intrinsic :: iso_c_binding, only: c_char, c_int64_t, c_int, c_ptr
         integer(c_int64_t), value :: fid
         character(kind=c_char), intent(in) :: name(*)
         type(c_ptr), value :: data
         integer(c_int64_t), value :: n
         integer(c_int), value :: elem
         integer(c_int) :: err
      end function sdm_h5_read_var
      function sdm_h5_write_var( fid, name, data, n, elem, level, valid, undef ) result( err ) &
            bind(C, name='sdm_h5_write_var')
         use, intrinsic :: iso_c_binding, only: c_char, c_int64_t, c_int, c_ptr
         integer(c_int64_t), value :: fid
         character(kind=c_char), intent(in) :: name(*)
         type(c_ptr), value :: data
         integer(c_int64_t), value :: n
         integer(c_int), value :: elem, level
         type(c_ptr), value :: valid, undef
         integer(c_int) :: err
      end function sdm_h5_write_var
      function sdm_h5_close( fid ) result( err ) bind(C, name='sdm_h5_close')
         use, intrinsic :: iso_c_binding, only: c_int64_t, c_int
         integer(c_int64_t), value :: fid
         integer(c_int) :: err
      end function sdm_h5_close
   end interface
#endif

   ! half precision (if supported)
#if defined PGI
   integer, parameter :: RLP=2
#elif defined A64FX
   integer, parameter :: RLP=2
#else
   integer, parameter :: RLP=4
#endif

   integer(1),  parameter, public :: UNDEF_BYTE  = -128
   integer(2),  parameter, public :: UNDEF_SHORT = -32768
   integer(SP), parameter, public :: UNDEF_INT   = (-2)**31
   integer(DP), parameter, public :: UNDEF_INT64 = (-2_8)**63

   ! set while the output worker of the GPU version writes the SD history: a NetCDF error is then kept
   ! here and reported by the main thread (FILE_aio_wait), instead of stopping the model from the worker
   logical, public :: sdm_file_in_worker = .false.
   integer, public :: sdm_file_worker_status = NF90_NOERR

   ! netcdf setting for compression
   character(len=H_SHORT) :: real_datatype

   integer,parameter :: file_max = 10
   integer,parameter :: nvars_max = 100
   integer, save :: fid_=0

   type ncvarinfo
      integer :: varid
      character(len=H_SHORT) :: name
      character(len=H_LONG)  :: long_name
      character(len=H_SHORT) :: units
      character(len=H_SHORT) :: standard_name
      integer :: ndims
      integer, allocatable :: dimids(:)
      integer :: nf90_datatype
      character(len=H_SHORT) :: datatype
      integer, allocatable :: chunk(:)
      ! Zarr store of the SD history (FILE_HISTORY_FORMAT = "ZARR")
      logical :: zproc = .false.  ! the process index is the last dimension (else written by process 0)
      logical :: ztime = .false.  ! a time dimension (the last NetCDF index is the record)
      integer :: zpad  = 0        ! the first dimension (index) filled up to this length
   end type ncvarinfo

   type fileinfo
      integer :: fid
      character(len=H_SHORT) :: basename
      type(ncvarinfo) :: vars_info(nvars_max)
      integer :: nvars=0
      integer :: blocksize
      integer :: chunksize
      character(len=H_SHORT) :: REAL_DATATYPE
      integer :: step=1
      integer :: step_ti=1

      real(SP),    allocatable :: particle_work_r4(:)
      real(DP),    allocatable :: particle_work_r8(:)
      integer(1),  allocatable :: particle_work_i1(:)
      integer(2),  allocatable :: particle_work_i2(:)
      integer(SP), allocatable :: particle_work_i4(:)
      integer(DP), allocatable :: particle_work_i8(:)
      ! Zarr store (one for all processes) instead of a NetCDF file of each process
      logical :: zarr = .false.
      integer :: zfid = -1                   ! file id of scale_file
      character(len=H_SHORT) :: zdims(20)    ! dimension names (index: the dimension id)
      integer :: nzdims = 0

   end type fileinfo

   type(fileinfo) :: files(file_max)

   integer :: varid_time
   integer :: varid_nsd
   integer :: varid_range

   ! ids
   integer :: index_dimid
   integer :: numasl_dimid
   integer :: nv_dimid
   integer :: time_dimid
   integer :: step_dimid

   integer :: varid_nsdb
   integer :: varid_z
   integer :: varid_x
   integer :: varid_y
   integer :: varid_nd
   integer :: varid_rad
   integer :: varid_maero
   integer :: varid_act
   integer :: varid_id
   integer :: varid_irank
   integer :: varid_prank

   ! one write of a variable of an SD file: NetCDF, or the Zarr store (particle_put_zarr)
   interface particle_put
      module procedure particle_put_i1
      module procedure particle_put_i2
      module procedure particle_put_i4
      module procedure particle_put_i8
      module procedure particle_put_r4
      module procedure particle_put_r8
   end interface particle_put

   ! the whole array of a process to the Zarr store of the SD restart (invalid SDs: the missing value)
   interface restart_put_zarr
      module procedure restart_put_zarr_r4
      module procedure restart_put_zarr_r8
      module procedure restart_put_zarr_i2
      module procedure restart_put_zarr_i4
      module procedure restart_put_zarr_i8
   end interface restart_put_zarr

   NAMELIST / PARAM_FILE_PARTICLE / &
      FILE_PARTICLE_DEFLATE_LEVEL, &
      FILE_PARTICLE_PARALLEL_CHUNKS

contains

   subroutine FILE_PARTICLE_setup
      use scale_prc, only: &
         PRC_abort
      integer :: ierr

      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_FILE_PARTICLE,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("FILE_PARTICLE_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("FILE_PARTICLE_setup",*) 'Not appropriate names in namelist PARAM_FILE_PARTICLE. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_FILE_PARTICLE)
#ifndef SDM_H5CHUNK
      if( FILE_PARTICLE_PARALLEL_CHUNKS ) then
         LOG_ERROR("FILE_PARTICLE_setup",*) 'FILE_PARTICLE_PARALLEL_CHUNKS = .true. needs a build with SCALE_HDF5_LIBS (HDF5, libdeflate)'
         call PRC_abort
      endif
#endif

   end subroutine FILE_PARTICLE_setup

   subroutine FILE_PARTICLE_finalize

   end subroutine FILE_PARTICLE_finalize

   subroutine FILE_PARTICLE_create(fid,FILE_PARTICLE_BASENAME,BLOCKSIZE,CHUNKSIZE,REAL_DATATYPE,zarr,whole)
      use scale_prc, only: &
         PRC_myrank, &
         PRC_nprocs, &
         PRC_abort
      use scale_file, only: &
         FILE_create,         &
         FILE_set_option,     &
         FILE_set_zarr_chunk, &
         FILE_zarr_def_dim
      integer, intent(out) :: fid
      character(len=H_LONG), intent(in) :: FILE_PARTICLE_BASENAME
      integer, intent(in) :: BLOCKSIZE
      integer, intent(in) :: CHUNKSIZE
      character(len=H_SHORT), intent(in) :: REAL_DATATYPE
      logical, intent(in), optional :: zarr  ! one Zarr store for all processes (the SD history)
      logical, intent(in), optional :: whole ! Zarr: every write covers all slots of a process (restart)
      logical :: existed
      character(len=H_LONG) :: basename
      character(len=H_LONG) :: OUT_FILE_NAME
      character(len=H_LONG) :: fname
      integer :: nsplit, zchunk, zshard
      logical :: whole_

      fid_ = fid_ + 1
      fid = fid_

      basename = FILE_PARTICLE_BASENAME

      call IO_get_fname( &
       fname, &
       trim(basename), &
       rank=PRC_myrank )

      files(fid)%zarr = .false.
      if( present(zarr) ) files(fid)%zarr = zarr
      files(fid)%nzdims = 0
      if( files(fid)%zarr ) then
         ! the particles of a step, process and chunksize in one chunk, written by that process
         call FILE_create( trim(basename), FILE_HISTORY_PARTICLE_H_TITLE, H_SOURCE, H_INSTITUTE, &
                           files(fid)%zfid, existed, aggregate=.true., time_units='seconds', zarr=.true. )
         call FILE_set_option( files(fid)%zfid, 'zarr', 'time_bounds', '0' )
         ! a shard: the chunks of one step of one process (all of index; numatype in particle_def_dim_zarr);
         ! a chunk: chunksize, at most 1 GiB of 8-byte values (Blosc compresses at most 2 GiB); the history writes
         ! chunksize elements at a time, so there a smaller chunk divides chunksize, while the writes of a restart
         ! cover all slots and leave a partial last chunk
         zchunk = int( min( int(chunksize,8), 2_8**27 ) )
         zshard = ( (blocksize+chunksize-1) / chunksize ) * chunksize
         if ( zchunk < chunksize ) then
            whole_ = .false.
            if ( present(whole) ) whole_ = whole
            if ( .not. whole_ ) then
               nsplit = ( chunksize + zchunk - 1 ) / zchunk
               do while ( mod(chunksize, nsplit) /= 0 .and. nsplit <= 64 * ( ( chunksize + zchunk - 1 ) / zchunk ) )
                  nsplit = nsplit + 1
               end do
               if ( mod(chunksize, nsplit) /= 0 ) then
                  LOG_ERROR("FILE_PARTICLE_create",*) 'the SD history of ', chunksize, ' slots per block needs a Zarr chunk ', &
                                                      'of at most 2**27 that divides it; use more blocks (nbx, nby, nbz)'
                  call PRC_abort
               end if
               zchunk = chunksize / nsplit
            else
               zshard = ( (blocksize+zchunk-1) / zchunk ) * zchunk
            end if
         end if
         call FILE_set_zarr_chunk( 'index',    zchunk, shard=zshard )
         call FILE_set_zarr_chunk( 'process',  1 )
         call FILE_zarr_def_dim( files(fid)%zfid, 'process', PRC_nprocs )
         OUT_FILE_NAME = trim(basename) // ".zarr"
      else
         OUT_FILE_NAME = trim(fname) // ".nc"
         call check( nf90_create(OUT_FILE_NAME, ior(NF90_CLOBBER, NF90_NETCDF4), files(fid)%fid) )
      endif

      files(fid)%basename = trim(OUT_FILE_NAME)

      files(fid)%blocksize = blocksize
      files(fid)%chunksize = chunksize
      files(fid)%real_datatype = real_datatype

      if( files(fid)%REAL_DATATYPE == "REAL4" .or. files(fid)%REAL_DATATYPE == "REAL2" ) then
         allocate( files(fid)%particle_work_r4(files(fid)%chunksize) )
      elseif( files(fid)%REAL_DATATYPE == "REAL8" ) then
         allocate( files(fid)%particle_work_r8(files(fid)%chunksize) )
      endif

      allocate( files(fid)%particle_work_i1(files(fid)%chunksize) )
      allocate( files(fid)%particle_work_i2(files(fid)%chunksize) )
      allocate( files(fid)%particle_work_i4(files(fid)%chunksize) )
      allocate( files(fid)%particle_work_i8(files(fid)%chunksize) )

      if( allocated( files(fid)%particle_work_r4 ) ) then
         files(fid)%particle_work_r4 = CONST_UNDEF4
      endif

      if( allocated( files(fid)%particle_work_r8 ) ) then
         files(fid)%particle_work_r8 = CONST_UNDEF8
      endif

      files(fid)%particle_work_i1 = UNDEF_BYTE
      files(fid)%particle_work_i2 = UNDEF_SHORT
      files(fid)%particle_work_i4 = UNDEF_INT
      files(fid)%particle_work_i8 = UNDEF_INT64

   end subroutine FILE_PARTICLE_create

   subroutine FILE_PARTICLE_open(fid,FILE_PARTICLE_BASENAME,BLOCKSIZE,REAL_DATATYPE)
      use scale_prc, only: &
         PRC_myrank
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y, &
         PRC_NUM_Z, &
         PRC_2Drank
      integer, intent(out) :: fid
      character(len=H_LONG), intent(in) :: FILE_PARTICLE_BASENAME
      integer, intent(in) :: BLOCKSIZE
      character(len=H_SHORT), intent(in) :: REAL_DATATYPE
      character(len=H_LONG) :: basename
      character(len=H_LONG) :: OUT_FILE_NAME
      character(len=H_LONG) :: fname
      integer :: rankx, ranky, rank

      fid_ = fid_ + 1
      fid = fid_

      basename = FILE_PARTICLE_BASENAME

      !rankx = PRC_2Drank(PRC_myrank,1)
      !if( rankx>=PRC_NUM_X/2 ) then
      !   rankx = rankx - PRC_NUM_X/2
      !endif
      !ranky = PRC_2Drank(PRC_myrank,2)
      !if( ranky>=PRC_NUM_Y/2 ) then
      !   ranky = ranky - PRC_NUM_Y/2
      !endif
      !rank = PRC_2Drank(PRC_myrank,3) + rankx*PRC_NUM_Z + ranky*PRC_NUM_Z*PRC_NUM_X
      rank = PRC_myrank

      call IO_get_fname( &
       fname, &
       trim(basename), &
       rank=rank )

      OUT_FILE_NAME = trim(fname) // ".nc"

      call check( nf90_open(OUT_FILE_NAME, NF90_NOWRITE, files(fid)%fid) )

      files(fid)%basename = trim(OUT_FILE_NAME)

      files(fid)%blocksize = blocksize
      files(fid)%real_datatype = real_datatype

   end subroutine FILE_PARTICLE_open

   subroutine FILE_PARTICLE_close(fid)
      use scale_file, only: &
         FILE_close
      integer, intent(in) :: fid

      files(fid)%nvars = 0
      files(fid)%step = 1
      files(fid)%step_ti = 1
      if( files(fid)%zarr ) then
         call FILE_close( files(fid)%zfid )
         files(fid)%zarr = .false.
      else
         call check( nf90_close(files(fid)%fid) )
      endif

      if( allocated( files(fid)%particle_work_r4 ) ) then
         deallocate( files(fid)%particle_work_r4 )
      endif

      if( allocated( files(fid)%particle_work_r8 ) ) then
         deallocate( files(fid)%particle_work_r8 )
      endif

      if( allocated( files(fid)%particle_work_i1 ) ) then
         deallocate( files(fid)%particle_work_i1 )
      endif

      if( allocated( files(fid)%particle_work_i2 ) ) then
         deallocate( files(fid)%particle_work_i2 )
      endif

      if( allocated( files(fid)%particle_work_i4 ) ) then
         deallocate( files(fid)%particle_work_i4 )
      endif

      if( allocated( files(fid)%particle_work_i8 ) ) then
         deallocate( files(fid)%particle_work_i8 )
      endif

   end subroutine FILE_PARTICLE_close

   subroutine FILE_PARTICLE_reg(fid,name,long_name,units,standard_name,ndims,dims,datatype,id,chunk,fillvalue)
      integer :: fid
      character(len=*), intent(in)  :: name
      character(len=*), intent(in)  :: long_name
      character(len=*), intent(in)  :: units
      character(len=*), intent(in)  :: standard_name
      integer, intent(in)           :: ndims
      integer, intent(in)           :: dims(:)
      character(len=*), intent(in)  :: datatype
      integer, intent(out)          :: id
      integer, intent(in), optional :: chunk(:)
      logical, intent(in), optional :: fillvalue

      integer :: nf90_real_datatype
      integer :: nf90_datatype
      logical :: fillvalue_

      if( files(fid)%nvars+1>=nvars_max ) then
         stop
      endif

      id = files(fid)%nvars + 1

      files(fid)%vars_info(id)%name = name
      files(fid)%vars_info(id)%long_name = long_name
      files(fid)%vars_info(id)%units = units
      files(fid)%vars_info(id)%standard_name = standard_name
      if( allocated( files(fid)%vars_info(id)%dimids) ) then
         deallocate( files(fid)%vars_info(id)%dimids )
      endif
      allocate( files(fid)%vars_info(id)%dimids(1:ndims) )

      files(fid)%vars_info(id)%dimids(1:ndims) = dims(:)
      files(fid)%vars_info(id)%ndims = ndims

      if( files(fid)%real_datatype == "REAL8" ) then
         nf90_real_datatype = NF90_REAL8
      elseif( files(fid)%real_datatype == "REAL4" ) then
         nf90_real_datatype = NF90_REAL
      elseif( files(fid)%real_datatype == "REAL2" ) then
         nf90_real_datatype = NF90_REAL
      endif

      if( datatype == "REAL" ) then
         nf90_datatype = nf90_real_datatype
      elseif( datatype == "REAL8" ) then
         nf90_datatype = NF90_REAL8
      elseif( datatype == "REAL4" ) then
         nf90_datatype = NF90_REAL
      elseif( datatype == "REAL2" ) then
         nf90_datatype = NF90_REAL
      elseif( datatype == "BYTE" ) then
         nf90_datatype = NF90_BYTE
      elseif( datatype == "SHORT" ) then
         nf90_datatype = NF90_SHORT
      elseif( datatype == "INT" ) then
         nf90_datatype = NF90_INT
      elseif( datatype == "INT64" ) then
         nf90_datatype = NF90_INT64
      endif

      files(fid)%vars_info(id)%nf90_datatype = nf90_datatype

      if( datatype == "REAL" ) then
         files(fid)%vars_info(id)%datatype = real_datatype
      else
         files(fid)%vars_info(id)%datatype = datatype
      endif

      if( allocated( files(fid)%vars_info(id)%chunk) ) then
         deallocate( files(fid)%vars_info(id)%chunk )
      endif

      if( present(chunk) ) then
         allocate( files(fid)%vars_info(id)%chunk(1:ndims) )
         files(fid)%vars_info(id)%chunk(1:ndims) = chunk(:)
      endif

      files(fid)%nvars = files(fid)%nvars + 1

      if( files(fid)%zarr ) then
         fillvalue_ = .true.
         if( present(fillvalue) ) fillvalue_ = fillvalue
         call particle_reg_zarr( fid, id, fillvalue_ )
         return
      endif

      ! define variables
      if( .not. allocated(files(fid)%vars_info(id)%chunk) ) then

         call check( nf90_def_var(files(fid)%fid, files(fid)%vars_info(id)%name, files(fid)%vars_info(id)%nf90_datatype, files(fid)%vars_info(id)%dimids, files(fid)%vars_info(id)%varid ) )

      else

         call check( nf90_def_var(files(fid)%fid, &
            files(fid)%vars_info(id)%name, files(fid)%vars_info(id)%nf90_datatype, files(fid)%vars_info(id)%dimids, files(fid)%vars_info(id)%varid,  &
            chunksizes=files(fid)%vars_info(id)%chunk, shuffle=.true., fletcher32=.false., deflate_level=FILE_PARTICLE_DEFLATE_LEVEL ) )

      endif

      ! attributes for variables
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'long_name', files(fid)%vars_info(id)%long_name) )
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'units', files(fid)%vars_info(id)%units ) )

      if( files(fid)%vars_info(id)%standard_name /= "" ) then
         call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'standard_name', files(fid)%vars_info(id)%standard_name) )
      endif

      ! missing_value
      fillvalue_ = .true.
      if( present(fillvalue) ) then
         fillvalue_ = fillvalue
      endif

      if( fillvalue_ ) then

         if( files(fid)%vars_info(id)%nf90_datatype     == NF90_REAL ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    CONST_UNDEF4) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', CONST_UNDEF4) )
         elseif( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    CONST_UNDEF8) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', CONST_UNDEF8) )
         elseif( files(fid)%vars_info(id)%nf90_datatype == NF90_BYTE ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    UNDEF_BYTE) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', UNDEF_BYTE) )
         elseif( files(fid)%vars_info(id)%nf90_datatype == NF90_SHORT ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    UNDEF_SHORT) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', UNDEF_SHORT) )
         elseif( files(fid)%vars_info(id)%nf90_datatype == NF90_INT ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    UNDEF_INT) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', UNDEF_INT) )
         elseif( files(fid)%vars_info(id)%nf90_datatype == NF90_INT64 ) then
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, '_FillValue',    UNDEF_INT64) )
            call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'missing_value', UNDEF_INT64) )
         endif

      endif

      ! for half precision
      if( files(fid)%vars_info(id)%nf90_datatype == nf90_real_datatype .and. files(fid)%real_datatype == "REAL2" ) then
         call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, 'real_precision',    "half") )
      endif

   end subroutine FILE_PARTICLE_reg

   subroutine FILE_PARTICLE_reg_attribute_rsp(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      real(SP), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, val )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_rsp

   subroutine FILE_PARTICLE_reg_attribute_rdp(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      real(DP), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, val )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_rdp

   subroutine FILE_PARTICLE_reg_attribute_i2(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      integer(2), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, int(val) )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_i2

   subroutine FILE_PARTICLE_reg_attribute_isp(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      integer(SP), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, val )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_isp

   subroutine FILE_PARTICLE_reg_attribute_idp(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      integer(DP), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, real(val,DP) )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_idp

   subroutine FILE_PARTICLE_reg_attribute_char(fid,id,attribute,val)
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      character(len=*), intent(in) :: attribute
      character(len=*), intent(in) :: val

      ! attributes for variables
      if( files(fid)%zarr ) then
         call FILE_set_attribute( files(fid)%zfid, files(fid)%vars_info(id)%name, attribute, val )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, files(fid)%vars_info(id)%varid, attribute, val) )

   end subroutine FILE_PARTICLE_reg_attribute_char

   subroutine FILE_PARTICLE_reg_axis(fid, name, dim, dimid)
      integer, intent(in) :: fid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dim
      integer, intent(out) :: dimid

      if( files(fid)%zarr ) then
         call particle_def_dim_zarr( fid, name, dim, dimid )
      else
         call check( nf90_def_dim(files(fid)%fid, name, dim, dimid) )
      endif

   end subroutine FILE_PARTICLE_reg_axis

   subroutine FILE_PARTICLE_endreg(fid)
      integer, intent(in) :: fid

      if( files(fid)%zarr ) return
      call check( nf90_enddef(files(fid)%fid) )

   end subroutine FILE_PARTICLE_endreg

   subroutine FILE_PARTICLE_write_header(fid)
      use scale_prc, only: &
         PRC_myrank, &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_2Drank,     &
         PRC_NUM_X,      &
         PRC_NUM_Y,      &
         PRC_NUM_Z,      &
         PRC_PERIODIC_X, &
         PRC_PERIODIC_Y
      use scale_time, only: &
         TIME_NOWDATE,     &
         TIME_NOWSUBSEC,   &
         !TIME_NOWSTEP,     &
         TIME_DTSEC,       &
         !TIME_STARTDAYSEC, &
         NOWSEC => TIME_NOWDAYSEC
      use scale_calendar, only: &
         CALENDAR_get_name
      use scale_file, only: &
         FILE_get_CFtunits, &
         FILE_set_attribute
      use scale_atmos_grid_cartesC_index
      integer, intent(in) :: fid

      character(len=H_LONG) :: title
      character(len=34) :: tunits
      character(len=H_SHORT) :: calendar
      character(len=7) :: flag

      ! global attribute (inherited from scale-rm netcdf file)
      title = FILE_HISTORY_PARTICLE_H_TITLE

      if( files(fid)%zarr ) then  ! title, source, institution: FILE_create; nothing of one process
         call FILE_set_attribute( files(fid)%zfid, "global", "grid_name", "cartesC" )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_prc_num_z", (/PRC_NUM_Z/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_prc_num_x", (/PRC_NUM_X/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_prc_num_y", (/PRC_NUM_Y/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_periodic_z", "false" )
         flag = "false"
         if( PRC_PERIODIC_X ) flag = "true"
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_periodic_x", flag )
         flag = "false"
         if( PRC_PERIODIC_Y ) flag = "true"
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_periodic_y", flag )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_kmaxg", (/KMAXG/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_imaxg", (/IMAXG/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_jmaxg", (/JMAXG/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_khalo", (/KHALO/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_ihalo", (/IHALO/) )
         call FILE_set_attribute( files(fid)%zfid, "global", "scale_cartesC_index_jhalo", (/JHALO/) )
         call CALENDAR_get_name( calendar )
         call FILE_get_CFtunits( TIME_NOWDATE, tunits )
         call FILE_set_attribute( files(fid)%zfid, "global", "calendar", calendar )
         call FILE_set_attribute( files(fid)%zfid, "global", "time_units", tunits )
         call FILE_set_attribute( files(fid)%zfid, "global", "time_start", (/TIME_NOWSUBSEC/) )
         return
      endif
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "title", title) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "source", H_SOURCE) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "institution", H_INSTITUTE) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "rankid", PRC_myrank) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "grid_name", "cartesC" ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_rankz", (/PRC_2Drank(PRC_myrank,3)/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_rankx", (/PRC_2Drank(PRC_myrank,1)/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_ranky", (/PRC_2Drank(PRC_myrank,2)/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_num_z", (/PRC_NUM_Z/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_num_x", (/PRC_NUM_X/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_prc_num_y", (/PRC_NUM_Y/) ) )

      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_periodic_z", "false" ) )
      if( PRC_PERIODIC_X ) then
         flag = "true"
      else
         flag = "false"
      endif
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_periodic_x", flag ) )

      if( PRC_PERIODIC_Y ) then
         flag = "true"
      else
         flag = "false"
      endif
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_periodic_y", flag ) )

      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_kmaxg", (/KMAXG/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_imaxg", (/IMAXG/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_jmaxg", (/JMAXG/) ) )

      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_khalo", (/KHALO/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_ihalo", (/IHALO/) ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "scale_cartesC_index_jhalo", (/JHALO/) ) )

      call CALENDAR_get_name( calendar )
      call FILE_get_CFtunits( TIME_NOWDATE, tunits )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "calendar", calendar ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "time_units", tunits ) )
      call check( nf90_put_att(files(fid)%fid, NF90_GLOBAL, "time_start", (/TIME_NOWSUBSEC/) ) )

   end subroutine FILE_PARTICLE_write_header

   subroutine FILE_PARTICLE_write_axis_rsp(fid,varid,dim,val)
      integer, intent(in) :: fid
      integer, intent(in) :: dim
      integer, intent(in) :: varid
      real(SP), intent(in) :: val(dim)

      call particle_put( fid, files(fid)%vars_info(varid)%varid, val, (/1/), (/dim/) )

   end subroutine FILE_PARTICLE_write_axis_rsp

   subroutine FILE_PARTICLE_write_axis_rdp(fid,varid,dim,val)
      integer, intent(in) :: fid
      integer, intent(in) :: dim
      integer, intent(in) :: varid
      real(DP), intent(in) :: val(dim)

      call particle_put( fid, files(fid)%vars_info(varid)%varid, val, (/1/), (/dim/) )

   end subroutine FILE_PARTICLE_write_axis_rdp

   subroutine FILE_PARTICLE_write_npb(fid,id,nb,npb)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: nb
      integer, intent(in) :: npb(nb)
      integer :: start(1), count(1)
      integer :: varid

      varid = files(fid)%vars_info(id)%varid

      start = (/1/)
      count = (/nb/)
      call particle_put( fid, varid, npb, start, count )

   end subroutine FILE_PARTICLE_write_npb

   subroutine FILE_PARTICLE_write_rdp(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      real(DP), intent(in) :: sddata(:)
      integer, intent(in) :: st
      integer :: start(1), count(1)
      integer :: n
      integer :: varid
      integer :: dim

      dim = size(sddata)

      varid = files(fid)%vars_info(id)%varid

      start = (/st/)
      count = (/dim/)

      if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
         files(fid)%particle_work_r8 = CONST_UNDEF8
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r8(ilist(n)) = sddata(ilist(n))
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r8(1:dim), start, count )
      elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
         files(fid)%particle_work_r4 = CONST_UNDEF4
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n)),RLP) ! cast
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
      elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
         files(fid)%particle_work_r4 = CONST_UNDEF4
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n)),SP)
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
      endif

   end subroutine FILE_PARTICLE_write_rdp

   subroutine FILE_PARTICLE_write_rsp(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      real(SP), intent(in) :: sddata(:)
      integer, intent(in) :: st
      integer :: start(1), count(1)
      integer :: n
      integer :: varid
      integer :: dim

      dim = size(sddata)

      varid = files(fid)%vars_info(id)%varid

      start = (/st/)
      count = (/dim/)

      if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
         files(fid)%particle_work_r8 = CONST_UNDEF8
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r8(ilist(n)) = sddata(ilist(n))
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r8(1:dim), start, count )
      elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
         files(fid)%particle_work_r4 = CONST_UNDEF4
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n)),RLP) ! cast
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
      elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
         files(fid)%particle_work_r4 = CONST_UNDEF4
         do n = 1, num_of_valid_particles
            files(fid)%particle_work_r4(ilist(n)) = sddata(ilist(n))
         enddo
         call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
      endif

   end subroutine FILE_PARTICLE_write_rsp

   subroutine FILE_PARTICLE_write_2d_rdp(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: st
      real(DP), intent(in) :: sddata(:,:)
      integer :: start(2), count(2)
      integer :: n,s
      integer :: varid
      integer :: dim, dim2

      dim = size(sddata,1)
      dim2 = size(sddata,2)

      varid = files(fid)%vars_info(id)%varid

      do s = 1, dim2
         start = (/st, s/)
         count = (/dim, 1/)

         if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
            files(fid)%particle_work_r8 = CONST_UNDEF8
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r8(ilist(n)) = sddata(ilist(n),s)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r8(1:dim), start, count )
         elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
            files(fid)%particle_work_r4 = CONST_UNDEF4
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n),s),RLP) ! cast
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
         elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
            files(fid)%particle_work_r4 = CONST_UNDEF4
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n),s),SP)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
         endif

      enddo

   end subroutine FILE_PARTICLE_write_2d_rdp

   subroutine FILE_PARTICLE_write_2d_rsp(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: st
      real(SP), intent(in) :: sddata(:,:)
      integer :: start(2), count(2)
      integer :: n,s
      integer :: varid
      integer :: dim, dim2

      dim = size(sddata,1)
      dim2 = size(sddata,2)

      varid = files(fid)%vars_info(id)%varid

      do s = 1, dim2
         start = (/st, s/)
         count = (/dim, 1/)

         if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
            files(fid)%particle_work_r8 = CONST_UNDEF8
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r8(ilist(n)) = sddata(ilist(n),s)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r8(1:dim), start, count )
         elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
            files(fid)%particle_work_r4 = CONST_UNDEF4
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r4(ilist(n)) = real(sddata(ilist(n),s),RLP) ! cast
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
         elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
            files(fid)%particle_work_r4 = CONST_UNDEF4
            do n = 1, num_of_valid_particles
               files(fid)%particle_work_r4(ilist(n)) = sddata(ilist(n),s)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_r4(1:dim), start, count )
         endif

      enddo

   end subroutine FILE_PARTICLE_write_2d_rsp

   subroutine FILE_PARTICLE_write_i2(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: st
      integer(2), intent(in) :: sddata(:)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid
      integer :: dim

      dim = size(sddata)

      varid = files(fid)%vars_info(id)%varid

      start = (/st/)
      count = (/dim/)

      files(fid)%particle_work_i2 = UNDEF_SHORT
      do n = 1, num_of_valid_particles
         files(fid)%particle_work_i2(ilist(n)) = sddata(ilist(n))
      enddo
      call particle_put( fid, varid, files(fid)%particle_work_i2(1:dim), start, count )

   end subroutine FILE_PARTICLE_write_i2

   subroutine FILE_PARTICLE_write_i4(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: st
      integer(4), intent(in) :: sddata(:)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid
      integer :: dim

      dim = size(sddata)

      varid = files(fid)%vars_info(id)%varid

      start = (/st/)
      count = (/dim/)

      files(fid)%particle_work_i4 = UNDEF_INT
      do n = 1, num_of_valid_particles
         files(fid)%particle_work_i4(ilist(n)) = sddata(ilist(n))
      enddo
      call particle_put( fid, varid, files(fid)%particle_work_i4(1:dim), start, count )

   end subroutine FILE_PARTICLE_write_i4

   subroutine FILE_PARTICLE_write_i8(fid,id,num_of_valid_particles,ilist,st,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: st
      integer(8), intent(in) :: sddata(:)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid
      integer :: dim

      dim = size(sddata)

      varid = files(fid)%vars_info(id)%varid

      start = (/st/)
      count = (/dim/)

      files(fid)%particle_work_i8 = UNDEF_INT64
      do n = 1, num_of_valid_particles
         files(fid)%particle_work_i8(ilist(n)) = sddata(ilist(n))
      enddo
      call particle_put( fid, varid, files(fid)%particle_work_i8(1:dim), start, count )

   end subroutine FILE_PARTICLE_write_i8

   subroutine FILE_PARTICLE_read_axis_rdp(fid,name,dim,data)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: dim
      real(DP), intent(out) :: data(dim)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/dim/)

      call check( nf90_get_var(files(fid)%fid, varid, data(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_axis_rdp

   subroutine FILE_PARTICLE_read_axis_rsp(fid,name,dim,data)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: dim
      real(SP), intent(out) :: data(dim)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/dim/)

      call check( nf90_get_var(files(fid)%fid, varid, data(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_axis_rsp

   subroutine FILE_PARTICLE_read_rdp(fid,name,num_of_particles,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      real(DP), intent(out) :: sddata(num_of_particles)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/files(fid)%blocksize/)

      call check( nf90_get_var(files(fid)%fid, varid, sddata(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_rdp

   subroutine FILE_PARTICLE_read_rsp(fid,name,num_of_particles,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      real(SP), intent(out) :: sddata(num_of_particles)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/files(fid)%blocksize/)

      call check( nf90_get_var(files(fid)%fid, varid, sddata(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_rsp

   subroutine FILE_PARTICLE_read_2d_rdp(fid,name,num_of_particles,numatype,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: numatype
      real(DP), intent(out) :: sddata(num_of_particles,numatype)

      integer :: start(2), count(2)
      integer :: n,s
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      do s = 1, numatype
         start = (/1, s/)
         count = (/files(fid)%blocksize, 1/)

         call check( nf90_get_var(files(fid)%fid, varid, sddata(:,s), start = start, count = count) )
      enddo

   end subroutine FILE_PARTICLE_read_2d_rdp

   subroutine FILE_PARTICLE_read_2d_rsp(fid,name,num_of_particles,numatype,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: numatype
      real(SP), intent(out) :: sddata(num_of_particles,numatype)

      integer :: start(2), count(2)
      integer :: n,s
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      do s = 1, numatype
         start = (/1, s/)
         count = (/files(fid)%blocksize, 1/)

         call check( nf90_get_var(files(fid)%fid, varid, sddata(:,s), start = start, count = count) )
      enddo

   end subroutine FILE_PARTICLE_read_2d_rsp

   subroutine FILE_PARTICLE_read_i2(fid,name,num_of_particles,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      integer(2), intent(out) :: sddata(num_of_particles)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/files(fid)%blocksize/)

      call check( nf90_get_var(files(fid)%fid, varid, sddata(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_i2

   subroutine FILE_PARTICLE_read_i4(fid,name,num_of_particles,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      integer(4), intent(out) :: sddata(num_of_particles)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/files(fid)%blocksize/)

      call check( nf90_get_var(files(fid)%fid, varid, sddata(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_i4

   subroutine FILE_PARTICLE_read_i8(fid,name,num_of_particles,sddata)
      integer, intent(in) :: fid
      character(len=*), intent(in)  :: name
      integer, intent(in) :: num_of_particles
      integer(8), intent(out) :: sddata(num_of_particles)
      integer :: start(1), count(1)
      integer :: n
      integer :: varid

      call check( nf90_inq_varid(files(fid)%fid, trim(name), varid) )

      start = (/1/)
      count = (/files(fid)%blocksize/)

      call check( nf90_get_var(files(fid)%fid, varid, sddata(:), start = start, count = count) )

   end subroutine FILE_PARTICLE_read_i8

   subroutine HISTORY_PARTICLE_reg_axis(fid, nv_dimid, time_dimid, step_dimid)
      integer, intent(in) :: fid
      integer, intent(out) :: nv_dimid
      integer, intent(out) :: time_dimid
      integer, intent(out) :: step_dimid
      character(len=H_SHORT) :: name
      character(len=H_LONG)  :: long_name
      character(len=H_SHORT) :: units
      character(len=H_SHORT) :: standard_name
      integer :: ndims
      character(len=H_SHORT) :: datatype

      if( files(fid)%zarr ) then  ! time: the records of the store; step: grows with the writes
         call particle_def_dim_zarr( fid, 'nv',    2, nv_dimid   )
         call particle_def_dim_zarr( fid, 'time', -1, time_dimid )
         call particle_def_dim_zarr( fid, 'step',  0, step_dimid )
      else
         call check( nf90_def_dim(files(fid)%fid, 'nv', 2, nv_dimid) )
         call check( nf90_def_dim(files(fid)%fid, 'time', NF90_UNLIMITED, time_dimid) )
         call check( nf90_def_dim(files(fid)%fid, 'step', NF90_UNLIMITED, step_dimid) )
      endif

      name = "time"
      long_name = "time"
      units = "seconds"
      standard_name = ""
      ndims = 1
      datatype = "REAL8"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name,ndims,(/time_dimid/),datatype,varid_time,fillvalue=.false.)

      name = "NSD"
      long_name = "number of SDs"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = "INT"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name,ndims,(/time_dimid/),datatype,varid_nsd,fillvalue=.false.)

      name = "range"
      long_name = "range of steps"
      units = "1"
      standard_name = ""
      ndims = 2
      datatype = "INT"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name,ndims,(/nv_dimid,time_dimid/),datatype,varid_range,fillvalue=.false.)

   end subroutine HISTORY_PARTICLE_reg_axis

   subroutine HISTORY_PARTICLE_write_steps(fid,NOWSEC,num_of_valid_particles,range)
      integer, intent(in) :: fid
      real(DP), intent(in) :: NOWSEC
      integer, intent(in) :: num_of_valid_particles
      integer, intent(out) :: range(2)
      integer :: step, step_ti

      step = files(fid)%step
      step_ti = files(fid)%step_ti

      if( .not. files(fid)%zarr ) then  ! the time coordinate of a Zarr store comes with the records
         call check( nf90_put_var(files(fid)%fid, files(fid)%vars_info(varid_time)%varid, (/NOWSEC/), start = (/step_ti/), count = (/1/)) )
      endif

      if( num_of_valid_particles == 0 ) then
         range(1) = -1
         range(2) = -2
      elseif( num_of_valid_particles > 0 ) then
         ! count steps
         range(1) = step
         range(2) = step + ( ceiling( real(num_of_valid_particles,SP) / real(files(fid)%blocksize,SP) ) -1 )
      endif

      call particle_put( fid, files(fid)%vars_info(varid_nsd)%varid, (/num_of_valid_particles/), (/step_ti/), (/1/), time=NOWSEC )
      call particle_put( fid, files(fid)%vars_info(varid_range)%varid, range, (/1, step_ti/), (/2, 1/), time=NOWSEC )

      ! update counter
      if( num_of_valid_particles > 0 ) then
         files(fid)%step = range(2) + 1
      endif
      files(fid)%step_ti = files(fid)%step_ti + 1

   end subroutine HISTORY_PARTICLE_write_steps

   subroutine HISTORY_PARTICLE_write_npb(fid,id,num_of_valid_particles,ilist,range,nb,sst,sen)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer,intent(in) :: range(2)
      integer, intent(in) :: nb
      integer, intent(in) :: sst(nb), sen(nb)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, step, j, c
      integer :: varid
      integer :: npb(nb)

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         start = (/1,step/)
         count = (/nb, 1/)

         npb = 0

         n = ns
         do j = 1, nb

            c = 0
            do while( ilist(n) >= sst(j) .and. ilist(n) <= sen(j) .and. n <= ne )
               n = n + 1
               c = c + 1
            enddo

            npb(j) = c

         enddo

         call particle_put( fid, varid, npb, start, count )

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_npb

   subroutine HISTORY_PARTICLE_write_rdp(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer,intent(in) :: range(2)
      real(DP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do n = nns, nne
                  files(fid)%particle_work_r8(n-nns+1) = sddata(ilist(n))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = real(sddata(ilist(n)),RLP) ! cast
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = sddata(ilist(n))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rdp

   subroutine HISTORY_PARTICLE_write_rsp(fid,id,num_of_valid_particles,ilist,range,sddata,rounding)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer,intent(in) :: range(2)
      real(SP), intent(in) :: sddata(:)
      character(len=*), intent(in), optional :: rounding
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do n = nns, nne
                  files(fid)%particle_work_r8(n-nns+1) = sddata(ilist(n))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               if( present(rounding) ) then
                  if( rounding=="down" ) then
                     call ieee_set_rounding_mode(ieee_down)
                     do n = nns, nne
                        files(fid)%particle_work_r4(n-nns+1) = real(sddata(ilist(n)),RLP) ! cast
                     enddo
                     call ieee_set_rounding_mode(ieee_nearest)
                  endif
               else
                  do n = nns, nne
                     files(fid)%particle_work_r4(n-nns+1) = real(sddata(ilist(n)),RLP) ! cast
                  enddo
               endif
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = sddata(ilist(n))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rsp

   subroutine HISTORY_PARTICLE_write_rsp_log10(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer,intent(in) :: range(2)
      real(SP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do n = nns, nne
                  files(fid)%particle_work_r8(n-nns+1) = log10(sddata(ilist(n)))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = real(log10(sddata(ilist(n))),RLP) ! cast
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = log10(sddata(ilist(n)))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rsp_log10

   subroutine HISTORY_PARTICLE_write_rdp_log10(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer,intent(in) :: range(2)
      real(DP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do n = nns, nne
                  files(fid)%particle_work_r8(n-nns+1) = log10(sddata(ilist(n)))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = real(log10(sddata(ilist(n))),RLP) ! cast
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do n = nns, nne
                  files(fid)%particle_work_r4(n-nns+1) = log10(sddata(ilist(n)))
               enddo
               call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rdp_log10

   subroutine HISTORY_PARTICLE_write_rsptoi2(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      real(SP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne
      integer :: tmp(files(fid)%chunksize)
      integer,parameter :: shift = 9

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               tmp(n-nns+1) = sddata(ilist(n)) ! convert to integer
               files(fid)%particle_work_i2(n-nns+1) = shifta(tmp(n-nns+1), shift)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rsptoi2

   subroutine HISTORY_PARTICLE_write_rdptoi2(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      real(DP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne
      integer(DP) :: tmp(files(fid)%chunksize)
      integer,parameter :: shift = 38

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               tmp(n-nns+1) = sddata(ilist(n)) ! convert to integer
               !print*,tmp(n-nns+1),shifta(tmp(n-nns+1), shift)
               files(fid)%particle_work_i2(n-nns+1) = shifta(tmp(n-nns+1), shift)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_rdptoi2

   subroutine HISTORY_PARTICLE_write_i8(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(DP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i8(n-nns+1) = sddata(ilist(n))
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i8(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i8

   subroutine HISTORY_PARTICLE_write_i4(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(SP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i4(n-nns+1) = sddata(ilist(n))
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i4(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i4

   subroutine HISTORY_PARTICLE_write_i2(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(2), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i2(n-nns+1) = sddata(ilist(n))
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i2

   subroutine HISTORY_PARTICLE_write_i4toi2(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(SP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne
      integer, parameter :: shift = 9

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i2(n-nns+1) = shifta(sddata(ilist(n)),shift)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i4toi2

   subroutine HISTORY_PARTICLE_write_i8toi2(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(DP), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne
      integer, parameter :: shift = 38

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i2(n-nns+1) = shifta(sddata(ilist(n)),shift)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i8toi2

   subroutine HISTORY_PARTICLE_write_i2_lr(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(2), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne
      integer, parameter :: shift = 2

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i2(n-nns+1) = shifta(sddata(ilist(n)), shift)
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i2(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i2_lr

   subroutine HISTORY_PARTICLE_write_i1(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      integer(1), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               files(fid)%particle_work_i1(n-nns+1) = sddata(ilist(n))
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i1(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_i1

   subroutine HISTORY_PARTICLE_write_logical(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      logical(1), intent(in) :: sddata(:)
      integer :: start(2), count(2)
      integer :: ns, ne
      integer :: n, m, step
      integer :: varid
      integer :: nns, nne

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,step/)
            count = (/nne-nns+1, 1/)

            do n = nns, nne
               if( sddata(ilist(n))) then
                  files(fid)%particle_work_i1(n-nns+1) = 1
               else
                  files(fid)%particle_work_i1(n-nns+1) = 0
               endif
            enddo
            call particle_put( fid, varid, files(fid)%particle_work_i1(1:nne-nns+1), start, count )

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_logical

   subroutine HISTORY_PARTICLE_write_2d_rdp(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      real(DP), intent(in) :: sddata(:,:)
      integer :: start(3), count(3)
      integer :: ns, ne
      integer :: n,m,i,step
      integer :: varid
      integer :: dim2
      integer :: nns, nne

      dim2 = size(sddata,2)

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,1, step/)
            count = (/nne-nns+1, 1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r8(n-nns+1) = sddata(ilist(n),i)
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
               enddo
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r4(n-nns+1) = real(sddata(ilist(n),i),RLP) ! cast
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
               enddo
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r4(n-nns+1) = sddata(ilist(n),i)
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
               enddo
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_2d_rdp

   subroutine HISTORY_PARTICLE_write_2d_rsp(fid,id,num_of_valid_particles,ilist,range,sddata)
      integer, intent(in) :: fid
      integer, intent(in) :: id
      integer, intent(in) :: num_of_valid_particles
      integer, intent(in) :: ilist(:)
      integer, intent(in) :: range(2)
      real(SP), intent(in) :: sddata(:,:)
      integer :: start(3), count(3)
      integer :: ns, ne
      integer :: n,m,i,step
      integer :: varid
      integer :: dim2
      integer :: nns, nne

      dim2 = size(sddata,2)

      varid = files(fid)%vars_info(id)%varid

      do step = range(1), range(2)

         ns = 1 + files(fid)%blocksize *(step-range(1))
         ne = min(ns + files(fid)%blocksize-1,num_of_valid_particles)

         do m = ns, ne, files(fid)%chunksize

            nns = m
            nne = min(nns+files(fid)%chunksize-1,ne)

            start = (/m-ns+1,1, step/)
            count = (/nne-nns+1, 1, 1/)

            if( files(fid)%vars_info(id)%nf90_datatype == NF90_REAL8 ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r8(n-nns+1) = sddata(ilist(n),i)
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r8(1:nne-nns+1), start, count )
               enddo
            elseif( files(fid)%vars_info(id)%datatype == "REAL2" ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r4(n-nns+1) = real(sddata(ilist(n),i),RLP) ! cast
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
               enddo
            elseif( files(fid)%vars_info(id)%datatype == "REAL4" ) then
               do i = 1, dim2
                  do n = nns, nne
                     files(fid)%particle_work_r4(n-nns+1) = sddata(ilist(n),i)
                  enddo
                  start(2) = i
                  call particle_put( fid, varid, files(fid)%particle_work_r4(1:nne-nns+1), start, count )
               enddo
            endif

         enddo

      enddo

      call particle_sync( fid )

   end subroutine HISTORY_PARTICLE_write_2d_rsp

   subroutine sdm_restart_create(RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, sd_rk, sd_ri, sd_rj, sd_n, sd_r, sd_asl, &
      SDM_FLAG_tracking, sdtrackid, &
      aslmw, aslion, aslrho, nb, dz, dx, dy, offset_z, offset_x, offset_y, sst, sen, nbx, nby, nbz)
      use scale_file_cartesC, only: &
         FILE_CARTESC_zarr
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         QGRID, &
         INVALID, &
         tracking_id
      character(len=H_LONG), intent(in) :: RESTART_PARTICLE_BASENAME
      integer, intent(in) :: sdnum, sdnumasl
      real(RP_MP), intent(in)    :: sd_rk(sdnum)
      real(RP_MP), intent(in)    :: sd_ri(sdnum)
      real(RP_MP), intent(in)    :: sd_rj(sdnum)
      integer(IP_ND), intent(in)    :: sd_n(sdnum)
      real(RP_MP), intent(in)    :: sd_r(sdnum)
      real(RP_MP), intent(in)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(in) :: sdtrackid
      real(RP_MP), intent(in)    :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      integer, intent(in) :: nb
      real(RP), intent(in) :: dz, dx, dy
      real(RP), intent(in) :: offset_z(nb)
      real(RP), intent(in) :: offset_x(nb)
      real(RP), intent(in) :: offset_y(nb)
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      integer, intent(in) :: nbx, nby, nbz  ! blocks along x, y, z (Zarr store)
      logical, allocatable :: valid(:)
      integer :: varid_bst
      integer :: fid

      character(len=H_SHORT) :: name
      character(len=H_LONG)  :: long_name
      character(len=H_SHORT) :: units
      character(len=H_SHORT) :: standard_name
      integer :: ndims
      character(len=H_SHORT) :: datatype
      integer :: chunk(1), chunk2(2)
      integer :: nst, nen
      integer :: npb(nb)
      ! ids
      integer :: index_dimid
      integer :: numasl_dimid

      integer :: varid_nsdb
      integer :: varid_aslmw
      integer :: varid_aslion
      integer :: varid_aslrho
      integer :: varid_z
      integer :: varid_x
      integer :: varid_y
      integer :: varid_nd
      integer :: varid_rad
      integer :: varid_maero
      integer :: varid_id
      integer :: varid_irank
      integer :: varid_prank

      integer :: nb_dimid
      integer :: varid_offset_z
      integer :: varid_offset_x
      integer :: varid_offset_y

      integer :: ilist(sdnum/nb)
      integer :: num_of_valid_particles
      integer :: blocksize, chunksize
      character(len=H_SHORT) :: real_datatype
      character(len=H_SHORT) :: pos_datatype
      character(len=H_SHORT) :: nd_datatype

      integer :: n, m

      blocksize = sdnum
      chunksize = sdnum / nb

      if( RP_MP==DP ) then
         real_datatype = "REAL8"
      elseif( RP_MP==SP ) then
         real_datatype = "REAL4"
      endif

      pos_datatype = real_datatype

      if( IP_ND == SP ) then
         nd_datatype = "INT"
      elseif( IP_ND == DP ) then
         nd_datatype = "INT64"
      endif

      call FILE_PARTICLE_create(fid,RESTART_PARTICLE_BASENAME,blocksize,chunksize,real_datatype,zarr=FILE_CARTESC_zarr(), &
                                whole=.true.)
      call FILE_PARTICLE_write_header(fid)
      call FILE_PARTICLE_reg_axis(fid, 'index', sdnum, index_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'numatype', sdnumasl, numasl_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'nb', nb, nb_dimid)

      name = "AslMw"
      long_name = "Molecular mass of chemical material contained as water soluble aerosol"
      units = "g"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslmw,fillvalue=.false.)

      name = "AslIon"
      long_name = "Ion of chemical material contained as water soluble aerosol"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslion,fillvalue=.false.)

      name = "AslRho"
      long_name = "Density of chemical material contained as water soluble aerosol"
      units = "g/m3"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslrho,fillvalue=.false.)

      name = "Offset_Z"
      long_name = "Offset to convert index in cartesC z-direction to cartesC z coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_z,fillvalue=.false.)

      name = "Offset_X"
      long_name = "Offset to convert index in cartesC x-direction to cartesC x coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_x,fillvalue=.false.)

      name = "Offset_Y"
      long_name = "Offset to convert index in cartesC y-direction to cartesC y coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_y,fillvalue=.false.)

      chunk  = (/ chunksize /)
      chunk2 = (/ chunksize, 1/)

      name = "NSDB"
      long_name = "Number of SDs in block"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = "INT"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_nsdb)

      name = "Z"
      long_name = "Super droplet position (index) in cartesC z-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_z, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_z,"scale_factor",dz)

      name = "X"
      long_name = "Super droplet position (index) in cartesC x-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_x, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_x,"scale_factor",dx)

      name = "Y"
      long_name = "Super droplet position (index) in cartesC y-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_y, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_y,"scale_factor",dy)

      name = "ND"
      long_name = "Number of droplets"
      units = "1"
      standard_name = "multiplicity"
      ndims = 1
      datatype = nd_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_nd, chunk=chunk)

      name = "Rad"
      long_name = "Equivalent radius of a super droplet"
      units = "micro m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_rad, chunk=chunk)

      !name = "MAero"
      !long_name = "Mass of aerosol disolved in a super droplet"
      !units = "pg"
      !standard_name = ""
      !ndims = 2
      !datatype = real_datatype
      !call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
      !   ndims,(/index_dimid,numasl_dimid/),datatype, &
      !   varid_maero, chunk=chunk2)
      name = "MAero"
      long_name = "Mass of aerosol disolved in a super droplet"
      units = "pg"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_maero, chunk=chunk)

      if( SDM_FLAG_tracking ) then

         name = "ID"
         long_name = "ID of particle labeled at initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_id, chunk=chunk)

         name = "IRank"
         long_name = "Initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_irank, chunk=chunk)

         name = "PRank"
         long_name = "MPI rank at previously outputted time"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_prank, chunk=chunk)

      endif

      if( files(fid)%zarr ) then
         call restart_layout_zarr( fid, nb_dimid, nbx, nby, nbz, varid_bst, sdnum )
         call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",QGRID)
         call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",QGRID)
         call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",QGRID)
      endif

      call FILE_PARTICLE_endreg(fid)

      call FILE_PARTICLE_write_axis(fid,varid_aslmw,  sdnumasl, aslmw)
      call FILE_PARTICLE_write_axis(fid,varid_aslion, sdnumasl, aslion)
      call FILE_PARTICLE_write_axis(fid,varid_aslrho, sdnumasl, aslrho)

      call FILE_PARTICLE_write_axis(fid, varid_offset_z,  nb, offset_z)
      call FILE_PARTICLE_write_axis(fid, varid_offset_x,  nb, offset_x)
      call FILE_PARTICLE_write_axis(fid, varid_offset_y,  nb, offset_y)

      do n = 1, nb
         npb(n) = 0
         do m = sst(n), sen(n)
            if (sd_rk(m) == INVALID ) cycle
            npb(n) = npb(n) + 1
         enddo
      enddo

      call FILE_PARTICLE_write_npb(fid,varid_nsdb,nb,npb)
      if( files(fid)%zarr ) call FILE_PARTICLE_write_npb(fid,varid_bst,nb,sst)

      call particle_sync( fid )

      if( files(fid)%zarr ) then  ! the whole arrays of this process, one shard each
         allocate( valid(sdnum) )
         !$omp parallel do
         do n = 1, sdnum
            valid(n) = sd_rk(n) /= INVALID
         enddo
         call restart_put_zarr( fid, varid_z,     valid, sd_rk )
         call restart_put_zarr( fid, varid_x,     valid, sd_ri )
         call restart_put_zarr( fid, varid_y,     valid, sd_rj )
         call restart_put_zarr( fid, varid_nd,    valid, sd_n )
         call restart_put_zarr( fid, varid_rad,   valid, sd_r )
         call restart_put_zarr( fid, varid_maero, valid, sd_asl(1:sdnum) )
         if( SDM_FLAG_tracking ) then
            call restart_put_zarr( fid, varid_id,    valid, sdtrackid%id )
            call restart_put_zarr( fid, varid_irank, valid, sdtrackid%irank )
            call restart_put_zarr( fid, varid_prank, valid, sdtrackid%prank )
         endif
         call FILE_PARTICLE_close(fid)
         return
      endif

#ifdef SDM_H5CHUNK
      if( FILE_PARTICLE_PARALLEL_CHUNKS .and. FILE_PARTICLE_DEFLATE_LEVEL > 0 ) then
         call restart_write_chunks( fid, RESTART_PARTICLE_BASENAME, sdnum, sd_rk, sd_ri, sd_rj, sd_n, sd_r, &
                                    sd_asl(1:sdnum), SDM_FLAG_tracking, sdtrackid )
         return
      endif
#endif

      do m=1, sdnum, chunksize

         num_of_valid_particles = 0
         nst = m
         nen = min(m+chunksize-1,sdnum)
         do n = nst, nen
            if (sd_rk(n) == INVALID ) cycle
            num_of_valid_particles = num_of_valid_particles + 1
            ilist(num_of_valid_particles) = n - nst + 1
         enddo

         call FILE_PARTICLE_write(fid,varid_z,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_rk(nst:nen))
         call FILE_PARTICLE_write(fid,varid_x,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_ri(nst:nen))
         call FILE_PARTICLE_write(fid,varid_y,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_rj(nst:nen))
         call FILE_PARTICLE_write(fid,varid_nd,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_n(nst:nen))
         call FILE_PARTICLE_write(fid,varid_rad,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_R(nst:nen))
         call FILE_PARTICLE_write(fid,varid_maero,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_asl(nst:nen))

         if( SDM_FLAG_tracking ) then
            call FILE_PARTICLE_write(fid,varid_id,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%id(nst:nen))
            call FILE_PARTICLE_write(fid,varid_irank,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%irank(nst:nen))
            call FILE_PARTICLE_write(fid,varid_prank,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%prank(nst:nen))
         endif

         call particle_sync( fid )

      enddo

      call FILE_PARTICLE_close(fid)

   end subroutine sdm_restart_create

#ifdef SDM_H5CHUNK
   !> The SD variables of a restart file (sdm_restart_create) after its definition: the file is closed
   !> and the variables are written with HDF5 direct chunk writes, the chunks compressed by several
   !> threads (sdm_h5chunk.c). The values are those FILE_PARTICLE_write gives: empty slots (position
   !> INVALID) hold the undefined value.
   subroutine restart_write_chunks( fid, basename, sdnum, sd_rk, sd_ri, sd_rj, sd_n, sd_r, sd_asl, tracking, sdtrackid )
      use, intrinsic :: iso_c_binding, only: c_null_char, c_loc, c_int64_t, c_int, c_ptr, c_signed_char
      use scale_prc, only: &
         PRC_abort, &
         PRC_myrank
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         INVALID, &
         tracking_id
      integer,        intent(in) :: fid
      character(len=*), intent(in) :: basename   !< as given to FILE_PARTICLE_create
      integer,        intent(in) :: sdnum
      real(RP_MP),    intent(in), target :: sd_rk(sdnum), sd_ri(sdnum), sd_rj(sdnum), sd_r(sdnum), sd_asl(sdnum)
      integer(IP_ND), intent(in), target :: sd_n(sdnum)
      logical,        intent(in) :: tracking
      type(tracking_id), intent(in), target :: sdtrackid

      character(len=H_LONG) :: fname
      integer(c_signed_char), allocatable, target :: valid(:)
      real(RP_MP),    target :: undef_r
      integer(IP_ND), target :: undef_n
      integer,        target :: undef_i
      integer(c_int64_t) :: hid
      integer :: n

      if( IP_ND /= DP ) then
         LOG_ERROR("restart_write_chunks",*) 'FILE_PARTICLE_PARALLEL_CHUNKS needs INT64 multiplicities'
         call PRC_abort
      endif
      if( RP_MP == SP ) then
         undef_r = CONST_UNDEF4
      else
         undef_r = CONST_UNDEF8
      endif
      undef_n = UNDEF_INT64
      undef_i = UNDEF_INT

      ! the file name as in FILE_PARTICLE_create (files(fid)%basename is cut to its length)
      call IO_get_fname( fname, trim(basename), rank=PRC_myrank )
      fname = trim(fname) // ".nc"
      call FILE_PARTICLE_close(fid)
      hid = sdm_h5_open( trim(fname)//c_null_char, 1_c_int )
      if( hid < 0 ) then
         LOG_ERROR("restart_write_chunks",*) 'cannot open ', trim(fname), ' with HDF5'
         call PRC_abort
      endif

      ! the slots in use; the others are written as undefined (the threads of sdm_h5chunk.c fill them)
      allocate( valid(sdnum) )
      do n = 1, sdnum
         valid(n) = merge( 1_c_signed_char, 0_c_signed_char, sd_rk(n) /= INVALID )
      enddo
      call put( "Z",     c_loc(sd_rk),  storage_size(sd_rk(1))/8, c_loc(undef_r) )
      call put( "X",     c_loc(sd_ri),  storage_size(sd_ri(1))/8, c_loc(undef_r) )
      call put( "Y",     c_loc(sd_rj),  storage_size(sd_rj(1))/8, c_loc(undef_r) )
      call put( "ND",    c_loc(sd_n),   storage_size(sd_n(1))/8,  c_loc(undef_n) )
      call put( "Rad",   c_loc(sd_r),   storage_size(sd_r(1))/8,  c_loc(undef_r) )
      call put( "MAero", c_loc(sd_asl), storage_size(sd_asl(1))/8, c_loc(undef_r) )
      if( tracking ) then
         call put( "ID",    c_loc(sdtrackid%id),    storage_size(sdtrackid%id(1))/8,    c_loc(undef_i) )
         call put( "IRank", c_loc(sdtrackid%irank), storage_size(sdtrackid%irank(1))/8, c_loc(undef_i) )
         call put( "PRank", c_loc(sdtrackid%prank), storage_size(sdtrackid%prank(1))/8, c_loc(undef_i) )
      endif
      deallocate( valid )

      if( sdm_h5_close(hid) /= 0 ) then
         LOG_ERROR("restart_write_chunks",*) 'cannot close ', trim(fname)
         call PRC_abort
      endif

   contains

      subroutine put( name, ptr, elem, undef )
         character(len=*), intent(in) :: name
         type(c_ptr),      intent(in) :: ptr, undef
         integer,          intent(in) :: elem
         if( sdm_h5_write_var( hid, trim(name)//c_null_char, ptr, int(sdnum,c_int64_t), int(elem,c_int), &
                               int(FILE_PARTICLE_DEFLATE_LEVEL,c_int), c_loc(valid), undef ) /= 0 ) then
            LOG_ERROR("restart_write_chunks",*) 'cannot write ', trim(name), ' to ', trim(fname)
            call PRC_abort
         endif
      end subroutine put

   end subroutine restart_write_chunks
#endif

   subroutine sdm_restart_create_ipos(RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, sd_qk, sd_qi, sd_qj, sd_n, sd_r, sd_asl, &
      SDM_FLAG_tracking, sdtrackid, &
      aslmw, aslion, aslrho, nb, dz, dx, dy, offset_z, offset_x, offset_y, sst, sen, nbx, nby, nbz)
      use scale_file_cartesC, only: &
         FILE_CARTESC_zarr
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         QGRID, &
         INVALID => INVALID_POS, &
         tracking_id
      character(len=H_LONG), intent(in) :: RESTART_PARTICLE_BASENAME
      integer, intent(in) :: sdnum, sdnumasl
      integer(IP_POS), intent(in)    :: sd_qk(sdnum)
      integer(IP_POS), intent(in)    :: sd_qi(sdnum)
      integer(IP_POS), intent(in)    :: sd_qj(sdnum)
      integer(IP_ND), intent(in)    :: sd_n(sdnum)
      real(RP_MP), intent(in)    :: sd_r(sdnum)
      real(RP_MP), intent(in)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(in) :: sdtrackid
      real(RP_MP), intent(in)    :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      integer, intent(in) :: nb
      real(RP), intent(in) :: dz, dx, dy
      real(RP), intent(in) :: offset_z(nb)
      real(RP), intent(in) :: offset_x(nb)
      real(RP), intent(in) :: offset_y(nb)
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      integer, intent(in) :: nbx, nby, nbz  ! blocks along x, y, z (Zarr store)
      logical, allocatable :: valid(:)
      integer :: varid_bst
      integer :: fid

      character(len=H_SHORT) :: name
      character(len=H_LONG)  :: long_name
      character(len=H_SHORT) :: units
      character(len=H_SHORT) :: standard_name
      integer :: ndims
      character(len=H_SHORT) :: datatype
      integer :: chunk(1), chunk2(2)
      integer :: nst, nen
      integer :: npb(nb)
      ! ids
      integer :: index_dimid
      integer :: numasl_dimid

      integer :: varid_nsdb
      integer :: varid_aslmw
      integer :: varid_aslion
      integer :: varid_aslrho
      integer :: varid_z
      integer :: varid_x
      integer :: varid_y
      integer :: varid_nd
      integer :: varid_rad
      integer :: varid_maero
      integer :: varid_id
      integer :: varid_irank
      integer :: varid_prank

      integer :: nb_dimid
      integer :: varid_offset_z
      integer :: varid_offset_x
      integer :: varid_offset_y

      integer :: ilist(sdnum/nb)
      integer :: num_of_valid_particles
      integer :: blocksize, chunksize
      character(len=H_SHORT) :: real_datatype
      character(len=H_SHORT) :: pos_datatype
      character(len=H_SHORT) :: nd_datatype

      integer :: n, m

      blocksize = sdnum
      chunksize = sdnum / nb

      if( RP_MP==DP ) then
         real_datatype = "REAL8"
      elseif( RP_MP==SP ) then
         real_datatype = "REAL4"
      endif

      if( IP_POS == 2 ) then
         pos_datatype = "SHORT"
      else
         pos_datatype = "INT"
      endif

      if( IP_ND == SP ) then
         nd_datatype = "INT"
      elseif( IP_ND == DP ) then
         nd_datatype = "INT64"
      endif

      call FILE_PARTICLE_create(fid,RESTART_PARTICLE_BASENAME,blocksize,chunksize,real_datatype,zarr=FILE_CARTESC_zarr(), &
                                whole=.true.)
      call FILE_PARTICLE_write_header(fid)
      call FILE_PARTICLE_reg_axis(fid, 'index', sdnum, index_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'numatype', sdnumasl, numasl_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'nb', nb, nb_dimid)

      name = "AslMw"
      long_name = "Molecular mass of chemical material contained as water soluble aerosol"
      units = "g"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslmw,fillvalue=.false.)

      name = "AslIon"
      long_name = "Ion of chemical material contained as water soluble aerosol"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslion,fillvalue=.false.)

      name = "AslRho"
      long_name = "Density of chemical material contained as water soluble aerosol"
      units = "g/m3"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslrho,fillvalue=.false.)

      name = "Offset_Z"
      long_name = "Offset to convert index in cartesC z-direction to cartesC z coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_z,fillvalue=.false.)

      name = "Offset_X"
      long_name = "Offset to convert index in cartesC x-direction to cartesC x coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_x,fillvalue=.false.)

      name = "Offset_Y"
      long_name = "Offset to convert index in cartesC y-direction to cartesC y coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_y,fillvalue=.false.)

      chunk  = (/ chunksize /)
      chunk2 = (/ chunksize, 1/)

      name = "NSDB"
      long_name = "Number of SDs in block"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = "INT"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_nsdb)

      name = "Z"
      long_name = "Super droplet position (index) in cartesC z-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_z, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_z,"scale_factor",dz)

      name = "X"
      long_name = "Super droplet position (index) in cartesC x-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_x, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_x,"scale_factor",dx)

      name = "Y"
      long_name = "Super droplet position (index) in cartesC y-direction"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_y, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_y,"scale_factor",dy)

      call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",QGRID)
      call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",QGRID)
      call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",QGRID)

      name = "ND"
      long_name = "Number of droplets"
      units = "1"
      standard_name = "multiplicity"
      ndims = 1
      datatype = nd_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_nd, chunk=chunk)

      name = "Rad"
      long_name = "Equivalent radius of a super droplet"
      units = "micro m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid/),datatype, &
         varid_rad, chunk=chunk)

      name = "MAero"
      long_name = "Mass of aerosol disolved in a super droplet"
      units = "pg"
      standard_name = ""
      datatype = real_datatype
      if( files(fid)%zarr ) then  ! (index, process) as in the real-position store, written and read whole
         ndims = 1
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_maero, chunk=chunk)
      else
         ndims = 2
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid,numasl_dimid/),datatype, &
            varid_maero, chunk=chunk2)
      endif

      if( SDM_FLAG_tracking ) then

         name = "ID"
         long_name = "ID of particle labeled at initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_id, chunk=chunk)

         name = "IRank"
         long_name = "Initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_irank, chunk=chunk)

         name = "PRank"
         long_name = "MPI rank at previously outputted time"
         units = "1"
         standard_name = ""
         ndims = 1
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid/),datatype, &
            varid_prank, chunk=chunk)

      endif

      if( files(fid)%zarr ) then
         call restart_layout_zarr( fid, nb_dimid, nbx, nby, nbz, varid_bst, sdnum )
      endif

      call FILE_PARTICLE_endreg(fid)

      call FILE_PARTICLE_write_axis(fid,varid_aslmw,  sdnumasl, aslmw)
      call FILE_PARTICLE_write_axis(fid,varid_aslion, sdnumasl, aslion)
      call FILE_PARTICLE_write_axis(fid,varid_aslrho, sdnumasl, aslrho)

      call FILE_PARTICLE_write_axis(fid, varid_offset_z,  nb, offset_z)
      call FILE_PARTICLE_write_axis(fid, varid_offset_x,  nb, offset_x)
      call FILE_PARTICLE_write_axis(fid, varid_offset_y,  nb, offset_y)

      do n = 1, nb
         npb(n) = 0
         do m = sst(n), sen(n)
            if (sd_qk(m) == INVALID ) cycle
            npb(n) = npb(n) + 1
         enddo
      enddo

      call FILE_PARTICLE_write_npb(fid,varid_nsdb,nb,npb)
      if( files(fid)%zarr ) call FILE_PARTICLE_write_npb(fid,varid_bst,nb,sst)

      call particle_sync( fid )

      if( files(fid)%zarr ) then  ! the whole arrays of this process, one shard each
         allocate( valid(sdnum) )
         !$omp parallel do
         do n = 1, sdnum
            valid(n) = sd_qk(n) /= INVALID
         enddo
         call restart_put_zarr( fid, varid_z,     valid, sd_qk )
         call restart_put_zarr( fid, varid_x,     valid, sd_qi )
         call restart_put_zarr( fid, varid_y,     valid, sd_qj )
         call restart_put_zarr( fid, varid_nd,    valid, sd_n )
         call restart_put_zarr( fid, varid_rad,   valid, sd_r )
         call restart_put_zarr( fid, varid_maero, valid, sd_asl(1:sdnum) )
         if( SDM_FLAG_tracking ) then
            call restart_put_zarr( fid, varid_id,    valid, sdtrackid%id )
            call restart_put_zarr( fid, varid_irank, valid, sdtrackid%irank )
            call restart_put_zarr( fid, varid_prank, valid, sdtrackid%prank )
         endif
         call FILE_PARTICLE_close(fid)
         return
      endif

      do m=1, sdnum, chunksize

         num_of_valid_particles = 0
         nst = m
         nen = min(m+chunksize-1,sdnum)
         do n = nst, nen
            if (sd_qk(n) == INVALID ) cycle
            num_of_valid_particles = num_of_valid_particles + 1
            ilist(num_of_valid_particles) = n - nst + 1
         enddo

         call FILE_PARTICLE_write(fid,varid_z,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_qk(nst:nen))
         call FILE_PARTICLE_write(fid,varid_x,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_qi(nst:nen))
         call FILE_PARTICLE_write(fid,varid_y,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_qj(nst:nen))
         call FILE_PARTICLE_write(fid,varid_nd,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_n(nst:nen))
         call FILE_PARTICLE_write(fid,varid_rad,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_R(nst:nen))
         call FILE_PARTICLE_write(fid,varid_maero,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sd_asl(nst:nen))

         if( SDM_FLAG_tracking ) then
            call FILE_PARTICLE_write(fid,varid_id,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%id(nst:nen))
            call FILE_PARTICLE_write(fid,varid_irank,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%irank(nst:nen))
            call FILE_PARTICLE_write(fid,varid_prank,num_of_valid_particles,ilist(1:num_of_valid_particles),m,sdtrackid%prank(nst:nen))
         endif

         call particle_sync( fid )

      enddo

      call FILE_PARTICLE_close(fid)

   end subroutine sdm_restart_create_ipos

   subroutine sdm_restart_read(RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, sd_rk, sd_ri, sd_rj, sd_n, sd_r, sd_asl, &
      SDM_FLAG_tracking, sdtrackid, &
      aslmw, aslion, aslrho, &
      nb, nbx, nby, nbz, dz, dx, dy, sst, sen)
      use iso_c_binding, only: &
         c_loc
      use scale_prc, only: &
         PRC_myrank, &
         PRC_abort
      use scale_file_cartesC, only: &
         FILE_CARTESC_input_zarr
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         INVALID, &
         tracking_id
      character(len=H_LONG), intent(in) :: RESTART_PARTICLE_BASENAME
      integer, intent(in) :: sdnum, sdnumasl
      real(RP_MP), intent(out), target :: sd_rk(sdnum)
      real(RP_MP), intent(out), target :: sd_ri(sdnum)
      real(RP_MP), intent(out), target :: sd_rj(sdnum)
      integer(IP_ND), intent(out) :: sd_n(sdnum)
      real(RP_MP), intent(out)    :: sd_r(sdnum)
      real(RP_MP), intent(out)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(inout) :: sdtrackid
      real(RP_MP), intent(out)    :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      integer,  intent(in) :: nb, nbx, nby, nbz         ! the block layout of this run (Zarr store)
      real(RP), intent(in) :: dz, dx, dy
      integer,  intent(in) :: sst(nb), sen(nb)
      character(len=H_LONG) :: ncfile
      logical,     allocatable :: valid(:)
      real(DP),    allocatable :: pk(:), pi(:), pj(:)
      real(DP) :: pos_undef
      integer  :: ninexact
      integer(8) :: nsd_store, nvalid

      real(RP_MP) :: UNDEF
      integer :: fid
      character(len=H_SHORT) :: name
      integer :: blocksize
      character(len=H_SHORT) :: real_datatype
      integer :: n

      call IO_get_fname( ncfile, trim(RESTART_PARTICLE_BASENAME), rank=PRC_myrank )
      if( FILE_CARTESC_input_zarr( RESTART_PARTICLE_BASENAME, trim(ncfile)//'.nc' ) ) then
         if( RP_MP == 4 ) then
            pos_undef = real( CONST_UNDEF4, DP )
         else
            pos_undef = real( CONST_UNDEF8, DP )
         endif
         call restart_read_zarr( RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, valid, pk, pi, pj,         &
                                 c_loc(sd_rk), c_loc(sd_ri), c_loc(sd_rj), RP_MP, nsd_store, sd_n, sd_r, sd_asl, &
                                 SDM_FLAG_tracking, sdtrackid, aslmw, aslion, aslrho,                         &
                                 nb, nbx, nby, nbz, dz, dx, dy, sst, sen, pos_undef, .false. )
         if( .not. allocated( pk ) ) then  ! the same layout: the positions as stored
            nvalid = 0
            !$omp parallel do reduction(+:nvalid)
            do n = 1, sdnum
               if( real( sd_rk(n), DP ) == pos_undef ) then
                  sd_rk(n) = INVALID
                  sd_ri(n) = INVALID
                  sd_rj(n) = INVALID
               else
                  nvalid = nvalid + 1
               endif
            enddo
            call check_nsd( nvalid, nsd_store )
            return
         endif
         ! a position that RP_MP cannot hold exactly (wider blocks than in the store) could fall into another cell
         ninexact = 0
         !$omp parallel do reduction(+:ninexact)
         do n = 1, sdnum
            if( valid(n) ) then
               if( real( real( pk(n), RP_MP ), DP ) /= pk(n) .or. real( real( pi(n), RP_MP ), DP ) /= pi(n) &
                   .or. real( real( pj(n), RP_MP ), DP ) /= pj(n) ) ninexact = ninexact + 1
            endif
         enddo
         if( ninexact > 0 ) then
            LOG_ERROR("sdm_restart_read",*) ninexact, ' SD positions are not exact in the blocks of this run ', &
                                            '(blocks of up to 16 cells keep them exact); use narrower blocks (nbx, nby, nbz)'
            call PRC_abort
         endif
         !$omp parallel do
         do n = 1, sdnum
            if( valid(n) ) then
               sd_rk(n) = real( pk(n), RP_MP )
               sd_ri(n) = real( pi(n), RP_MP )
               sd_rj(n) = real( pj(n), RP_MP )
            else
               sd_rk(n) = INVALID
               sd_ri(n) = INVALID
               sd_rj(n) = INVALID
            endif
         enddo
         return
      endif

      blocksize = sdnum

      if( RP_MP==DP ) then
         real_datatype = "REAL8"
      elseif( RP_MP==SP ) then
         real_datatype = "REAL4"
      endif

      call FILE_PARTICLE_open(fid,RESTART_PARTICLE_BASENAME,blocksize,real_datatype)

      name = "AslMw"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslmw)
      name = "AslIon"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslion)
      name = "AslRho"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslrho)

      if( FILE_PARTICLE_PARALLEL_CHUNKS ) then
#ifdef SDM_H5CHUNK
         call restart_read_chunks( fid, RESTART_PARTICLE_BASENAME, sdnum, sd_rk, sd_ri, sd_rj, sd_n, sd_r, &
                                   sd_asl(1:sdnum), SDM_FLAG_tracking, sdtrackid )
#endif
      else
      name = "Z"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_rk)

      name = "X"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_ri)

      name = "Y"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_rj)

      name = "ND"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_n)

      name = "Rad"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_r)

      name = "MAero"
      !call FILE_PARTICLE_read(fid,name,sdnum,sdnumasl,sd_asl)
      call FILE_PARTICLE_read(fid,name,sdnum,sd_asl)

      if( SDM_FLAG_tracking ) then

         name = "ID"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%id)
         name = "IRank"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%irank)
         name = "PRank"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%prank)

      endif

      endif

      if( RP_MP == 4 ) then
         UNDEF = CONST_UNDEF4
      elseif( RP_MP == 8 ) then
         UNDEF = CONST_UNDEF8
      endif

      do n = 1, sdnum
         if(sd_rk(n) == UNDEF) then
            sd_rk(n) = INVALID
            sd_ri(n) = INVALID
            sd_rj(n) = INVALID
         endif
      enddo

      if( .not. FILE_PARTICLE_PARALLEL_CHUNKS ) call FILE_PARTICLE_close(fid)

   end subroutine sdm_restart_read

#ifdef SDM_H5CHUNK
   !> The SD variables of a restart file (sdm_restart_read) after its axes: the file is closed and
   !> the variables are read with HDF5 direct chunk reads, the chunks expanded by several threads
   !> (sdm_h5chunk.c); the values are those FILE_PARTICLE_read gives.
   subroutine restart_read_chunks( fid, basename, sdnum, sd_rk, sd_ri, sd_rj, sd_n, sd_r, sd_asl, tracking, sdtrackid )
      use, intrinsic :: iso_c_binding, only: c_null_char, c_loc, c_int64_t, c_int, c_ptr
      use scale_prc, only: &
         PRC_abort, &
         PRC_myrank
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         tracking_id
      integer,          intent(in) :: fid
      character(len=*), intent(in) :: basename   !< as given to FILE_PARTICLE_open
      integer,          intent(in) :: sdnum
      real(RP_MP),    intent(out), target :: sd_rk(sdnum), sd_ri(sdnum), sd_rj(sdnum), sd_r(sdnum), sd_asl(sdnum)
      integer(IP_ND), intent(out), target :: sd_n(sdnum)
      logical,          intent(in) :: tracking
      type(tracking_id), intent(inout), target :: sdtrackid

      character(len=H_LONG) :: fname
      integer(c_int64_t) :: hid

      ! the file name as in FILE_PARTICLE_open
      call IO_get_fname( fname, trim(basename), rank=PRC_myrank )
      fname = trim(fname) // ".nc"
      call FILE_PARTICLE_close(fid)
      hid = sdm_h5_open( trim(fname)//c_null_char, 0_c_int )
      if( hid < 0 ) then
         LOG_ERROR("restart_read_chunks",*) 'cannot open ', trim(fname), ' with HDF5'
         call PRC_abort
      endif

      call get( "Z",     c_loc(sd_rk), storage_size(sd_rk(1))/8 )
      call get( "X",     c_loc(sd_ri), storage_size(sd_ri(1))/8 )
      call get( "Y",     c_loc(sd_rj), storage_size(sd_rj(1))/8 )
      call get( "ND",    c_loc(sd_n),  storage_size(sd_n(1))/8 )
      call get( "Rad",   c_loc(sd_r),  storage_size(sd_r(1))/8 )
      call get( "MAero", c_loc(sd_asl), storage_size(sd_asl(1))/8 )
      if( tracking ) then
         call get( "ID",    c_loc(sdtrackid%id),    storage_size(sdtrackid%id(1))/8 )
         call get( "IRank", c_loc(sdtrackid%irank), storage_size(sdtrackid%irank(1))/8 )
         call get( "PRank", c_loc(sdtrackid%prank), storage_size(sdtrackid%prank(1))/8 )
      endif

      if( sdm_h5_close(hid) /= 0 ) then
         LOG_ERROR("restart_read_chunks",*) 'cannot close ', trim(fname)
         call PRC_abort
      endif

   contains

      subroutine get( name, ptr, elem )
         character(len=*), intent(in) :: name
         type(c_ptr),      intent(in) :: ptr
         integer,          intent(in) :: elem
         if( sdm_h5_read_var( hid, trim(name)//c_null_char, ptr, int(sdnum,c_int64_t), int(elem,c_int) ) /= 0 ) then
            LOG_ERROR("restart_read_chunks",*) 'cannot read ', trim(name), ' from ', trim(fname), &
                                                ' (FILE_PARTICLE_PARALLEL_CHUNKS = .false. reads it through NetCDF)'
            call PRC_abort
         endif
      end subroutine get

   end subroutine restart_read_chunks
#endif

   subroutine sdm_restart_read_ipos(RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, sd_qk, sd_qi, sd_qj, sd_n, sd_r, sd_asl, &
      SDM_FLAG_tracking, sdtrackid, &
      aslmw, aslion, aslrho, &
      nb, nbx, nby, nbz, dz, dx, dy, sst, sen)
      use iso_c_binding, only: &
         c_loc
      use scale_prc, only: &
         PRC_myrank, &
         PRC_abort
      use scale_file_cartesC, only: &
         FILE_CARTESC_input_zarr
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         INVALID => INVALID_POS, &
         tracking_id
      character(len=H_LONG), intent(in) :: RESTART_PARTICLE_BASENAME
      integer, intent(in) :: sdnum, sdnumasl
      integer(IP_POS), intent(out), target :: sd_qk(sdnum)
      integer(IP_POS), intent(out), target :: sd_qi(sdnum)
      integer(IP_POS), intent(out), target :: sd_qj(sdnum)
      integer(IP_ND), intent(out) :: sd_n(sdnum)
      real(RP_MP), intent(out)    :: sd_r(sdnum)
      real(RP_MP), intent(out)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(inout) :: sdtrackid
      real(RP_MP), intent(out)    :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      integer,  intent(in) :: nb, nbx, nby, nbz         ! the block layout of this run (Zarr store)
      real(RP), intent(in) :: dz, dx, dy
      integer,  intent(in) :: sst(nb), sen(nb)
      character(len=H_LONG) :: ncfile
      logical,     allocatable :: valid(:)
      real(DP),    allocatable :: pk(:), pi(:), pj(:)
      real(DP) :: pos_undef
      integer  :: ninexact
      integer(8) :: nsd_store, nvalid

      integer(IP_POS) :: UNDEF
      integer :: fid
      character(len=H_SHORT) :: name
      integer :: blocksize
      character(len=H_SHORT) :: real_datatype
      integer :: n

      call IO_get_fname( ncfile, trim(RESTART_PARTICLE_BASENAME), rank=PRC_myrank )
      if( FILE_CARTESC_input_zarr( RESTART_PARTICLE_BASENAME, trim(ncfile)//'.nc' ) ) then
         if( IP_POS == 2 ) then
            pos_undef = real( UNDEF_SHORT, DP )
         else
            pos_undef = real( UNDEF_INT, DP )
         endif
         call restart_read_zarr( RESTART_PARTICLE_BASENAME, sdnum, sdnumasl, valid, pk, pi, pj,         &
                                 c_loc(sd_qk), c_loc(sd_qi), c_loc(sd_qj), 0, nsd_store, sd_n, sd_r, sd_asl,     &
                                 SDM_FLAG_tracking, sdtrackid, aslmw, aslion, aslrho,                         &
                                 nb, nbx, nby, nbz, dz, dx, dy, sst, sen, pos_undef, .true. )
         if( .not. allocated( pk ) ) then  ! the same layout: the positions as stored
            nvalid = 0
            !$omp parallel do reduction(+:nvalid)
            do n = 1, sdnum
               if( real( sd_qk(n), DP ) == pos_undef ) then
                  sd_qk(n) = INVALID
                  sd_qi(n) = INVALID
                  sd_qj(n) = INVALID
               else
                  nvalid = nvalid + 1
               endif
            enddo
            call check_nsd( nvalid, nsd_store )
            return
         endif
         ! a position equal to INVALID would mark the SD as missing
         ninexact = 0
         !$omp parallel do reduction(+:ninexact)
         do n = 1, sdnum
            if( valid(n) ) then
               if( max( abs(pk(n)), abs(pi(n)), abs(pj(n)) ) > real( huge(0_IP_POS), DP ) ) then
                  ninexact = ninexact + 1  ! beyond the integer positions
               elseif( nint( pk(n), IP_POS ) == INVALID ) then  ! Z marks a missing SD
                  ninexact = ninexact + 1
               endif
            endif
         enddo
         if( ninexact > 0 ) then
            LOG_ERROR("sdm_restart_read_ipos",*) ninexact, ' SD positions out of range or equal to the missing position in ', &
                                                 'the blocks of this run; use other blocks (nbx, nby, nbz)'
            call PRC_abort
         endif
         !$omp parallel do
         do n = 1, sdnum
            if( valid(n) ) then
               sd_qk(n) = nint( pk(n), IP_POS )
               sd_qi(n) = nint( pi(n), IP_POS )
               sd_qj(n) = nint( pj(n), IP_POS )
            else
               sd_qk(n) = INVALID
               sd_qi(n) = INVALID
               sd_qj(n) = INVALID
            endif
         enddo
         return
      endif

      blocksize = sdnum

      if( RP_MP==DP ) then
         real_datatype = "REAL8"
      elseif( RP_MP==SP ) then
         real_datatype = "REAL4"
      endif

      call FILE_PARTICLE_open(fid,RESTART_PARTICLE_BASENAME,blocksize,real_datatype)

      name = "AslMw"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslmw)
      name = "AslIon"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslion)
      name = "AslRho"
      call FILE_PARTICLE_read_axis(fid,name, sdnumasl, aslrho)

      name = "Z"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_qk)

      name = "X"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_qi)

      name = "Y"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_qj)

      if( IP_POS == 2 ) then
         UNDEF = UNDEF_SHORT
      elseif( IP_POS == 4 ) then
         UNDEF = UNDEF_INT
      endif

      do n = 1, sdnum
         if(sd_qk(n) == UNDEF) then
            sd_qk(n) = INVALID
            sd_qi(n) = INVALID
            sd_qj(n) = INVALID
         endif
      enddo

      name = "ND"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_n)

      name = "Rad"
      call FILE_PARTICLE_read(fid,name,sdnum,sd_r)

      name = "MAero"
      !call FILE_PARTICLE_read(fid,name,sdnum,sdnumasl,sd_asl)
      call FILE_PARTICLE_read(fid,name,sdnum,sd_asl)

      if( SDM_FLAG_tracking ) then

         name = "ID"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%id)
         name = "IRank"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%irank)
         name = "PRank"
         call FILE_PARTICLE_read(fid,name,sdnum,sdtrackid%prank)

      endif

      call FILE_PARTICLE_close(fid)

   end subroutine sdm_restart_read_ipos

   subroutine sdm_history_create(fid, HISTORY_PARTICLE_BASENAME, SDM_HISTORY_REAL_DATATYPE, SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, &
      position_use_int, SDM_FLAG_tracking, sdnum, sdnumasl, aslmw, aslion, aslrho, nb, dz, dx, dy, offset_z, offset_x, offset_y, grids)
      use scale_file_history, only: &
         FILE_HISTORY_ZARR
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         INVALID, &
         SHIFT => SHIFT_BITS, &
         QGRID
      integer, intent(out) :: fid
      character(len=H_LONG), intent(in) :: HISTORY_PARTICLE_BASENAME
      logical, intent(in)               :: SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED
      logical, intent(in)               :: SDM_FLAG_tracking
      integer, intent(in) :: sdnum, sdnumasl
      real(RP_MP), intent(in) :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      character(len=H_SHORT), intent(in) :: SDM_HISTORY_REAL_DATATYPE
      logical, intent(in) :: position_use_int
      integer, intent(in) :: nb
      real(RP), intent(in) :: dz, dx, dy
      real(RP), intent(in) :: offset_z(nb)
      real(RP), intent(in) :: offset_x(nb)
      real(RP), intent(in) :: offset_y(nb)
      integer,  intent(in) :: grids

      character(len=H_LONG) :: basename
      integer :: blocksize, chunksize
      character(len=H_SHORT) :: real_datatype
      character(len=H_SHORT) :: pos_datatype
      character(len=H_SHORT) :: nd_datatype

      character(len=H_SHORT) :: name
      character(len=H_LONG)  :: long_name
      character(len=H_SHORT) :: units
      character(len=H_SHORT) :: standard_name
      integer :: ndims
      character(len=H_SHORT) :: datatype
      integer :: chunk(2), chunk2(3)

      integer :: varid_aslmw
      integer :: varid_aslion
      integer :: varid_aslrho

      integer :: nb_dimid
      integer :: varid_offset_z
      integer :: varid_offset_x
      integer :: varid_offset_y

      if( HISTORY_PARTICLE_BASENAME == "" ) then
         basename = "history_sd"
      else
         basename = HISTORY_PARTICLE_BASENAME
      endif

      ! default setting
      if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then
         chunksize = sdnum/nb
         blocksize = ((grids-1)/chunksize+1)*chunksize
      else
         chunksize = sdnum/nb
         blocksize = chunksize*nb
      endif

      real_datatype = SDM_HISTORY_REAL_DATATYPE

      if( position_use_int ) then
         if( IP_POS == 2 ) then
            !pos_datatype = "SHORT"
         else
            !pos_datatype = "INT"
         endif
      else
         !pos_datatype = real_datatype
         !pos_datatype = "REAL2"
      endif
      pos_datatype = "SHORT"

      if( IP_ND == SP ) then
         nd_datatype = "INT"
      elseif( IP_ND == DP ) then
         nd_datatype = "INT64"
      endif

      call FILE_PARTICLE_create(fid,basename,blocksize,chunksize,real_datatype,zarr=FILE_HISTORY_ZARR)
      call FILE_PARTICLE_write_header(fid)

      call FILE_PARTICLE_reg_axis(fid, 'index', blocksize, index_dimid)
      call HISTORY_PARTICLE_reg_axis(fid, nv_dimid, time_dimid, step_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'numatype', sdnumasl, numasl_dimid)
      call FILE_PARTICLE_reg_axis(fid, 'nb', nb, nb_dimid)

      name = "AslMw"
      long_name = "Molecular mass of chemical material contained as water soluble aerosol"
      units = "g"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslmw,fillvalue=.false.)

      name = "AslIon"
      long_name = "Ion of chemical material contained as water soluble aerosol"
      units = "1"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslion,fillvalue=.false.)

      name = "AslRho"
      long_name = "Density of chemical material contained as water soluble aerosol"
      units = "g/m3"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/numasl_dimid/),datatype, &
         varid_aslrho,fillvalue=.false.)

      name = "Offset_Z"
      long_name = "Offset to convert index in cartesC z-direction to cartesC z coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_z,fillvalue=.false.)

      name = "Offset_X"
      long_name = "Offset to convert index in cartesC x-direction to cartesC x coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_x,fillvalue=.false.)

      name = "Offset_Y"
      long_name = "Offset to convert index in cartesC y-direction to cartesC y coordinate"
      units = "m"
      standard_name = ""
      ndims = 1
      datatype = real_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid/),datatype, &
         varid_offset_y,fillvalue=.false.)

      chunk  = (/ chunksize, 1 /)
      chunk2 = (/ chunksize, 1, 1/)

      name = "NSDB"
      long_name = "Number of SDs in block"
      units = "1"
      standard_name = ""
      ndims = 2
      datatype = "INT"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/nb_dimid,step_dimid/),datatype, &
         varid_nsdb)

      name = "Z"
      long_name = "Super droplet position (index) in cartesC z-direction"
      units = "1"
      standard_name = ""
      ndims = 2
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_z, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_z,"scale_factor",dz)

      name = "X"
      long_name = "Super droplet position (index) in cartesC x-direction"
      units = "1"
      standard_name = ""
      ndims = 2
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_x, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_x,"scale_factor",dx)

      name = "Y"
      long_name = "Super droplet position (index) in cartesC y-direction"
      units = "1"
      standard_name = ""
      ndims = 2
      datatype = pos_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_y, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_y,"scale_factor",dy)

      !call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",QGRID)
      !call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",QGRID)
      !call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",QGRID)
      !call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",shifta(QGRID,2))
      !call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",shifta(QGRID,2))
      !call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",shifta(QGRID,2))
      call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",shifta(QGRID,SHIFT-12))
      call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",shifta(QGRID,SHIFT-12))
      call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",shifta(QGRID,SHIFT-12))
      !call FILE_PARTICLE_reg_attribute(fid,varid_z,"QGRID",shifta(QGRID,38))
      !call FILE_PARTICLE_reg_attribute(fid,varid_x,"QGRID",shifta(QGRID,38))
      !call FILE_PARTICLE_reg_attribute(fid,varid_y,"QGRID",shifta(QGRID,38))

      name = "ND"
      long_name = "Number of droplets"
      units = "1"
      standard_name = "multiplicity"
      ndims = 2
      datatype = nd_datatype
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_nd, chunk=chunk)

      name = "Rad"
      long_name = "Equivalent radius of a super droplet"
      units = "micro m"
      standard_name = ""
      ndims = 2
      datatype = real_datatype
      !datatype = "REAL2"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_rad, chunk=chunk)

      !name = "MAero"
      !long_name = "Mass of aerosol disolved in a super droplet"
      !units = "pg"
      !standard_name = ""
      !ndims = 3
      !datatype = real_datatype
      !call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
      !   ndims,(/index_dimid,numasl_dimid,step_dimid/),datatype, &
      !   varid_maero, chunk=chunk2)
      name = "MAero"
      long_name = "Mass of aerosol disolved in a super droplet"
      units = "pg"
      standard_name = ""
      ndims = 2
      !datatype = real_datatype
      datatype = "REAL2"
      call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
         ndims,(/index_dimid,step_dimid/),datatype, &
         varid_maero, chunk=chunk)
      call FILE_PARTICLE_reg_attribute(fid,varid_maero,"conversion", "log of base 10")

      if( .not. SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then

         name = "Is_Activated"
         long_name = "droplet is activated (1) or not (0)"
         units = "None"
         standard_name = ""
         ndims = 2
         datatype = "BYTE"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid,step_dimid/),datatype, &
            varid_act, chunk=chunk)

      endif

      if( SDM_FLAG_tracking ) then

         name = "ID"
         long_name = "ID of particle labeled at initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 2
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid,step_dimid/),datatype, &
            varid_id, chunk=chunk)

         name = "IRank"
         long_name = "Initial MPI rank"
         units = "1"
         standard_name = ""
         ndims = 2
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid,step_dimid/),datatype, &
            varid_irank, chunk=chunk)

         name = "PRank"
         long_name = "MPI rank at previously outputted time"
         units = "1"
         standard_name = ""
         ndims = 2
         datatype = "INT"
         call FILE_PARTICLE_reg(fid,name,long_name,units,standard_name, &
            ndims,(/index_dimid,step_dimid/),datatype, &
            varid_prank, chunk=chunk)

      endif

      call FILE_PARTICLE_endreg(fid)

      call FILE_PARTICLE_write_axis(fid,varid_aslmw,  sdnumasl, aslmw)
      call FILE_PARTICLE_write_axis(fid,varid_aslion, sdnumasl, aslion)
      call FILE_PARTICLE_write_axis(fid,varid_aslrho, sdnumasl, aslrho)

      call FILE_PARTICLE_write_axis(fid, varid_offset_z,  nb, offset_z)
      call FILE_PARTICLE_write_axis(fid, varid_offset_x,  nb, offset_x)
      call FILE_PARTICLE_write_axis(fid, varid_offset_y,  nb, offset_y)

      ! a Zarr store: the first flush is collective, so it is made here (later ones on the output worker are not)
      if( files(fid)%zarr ) call particle_sync( fid )

   end subroutine sdm_history_create

   !> Aborts if the SD history cannot hold the positions in the blocks of nk x ni x nj (z, x, y) cells. The history
   !> writes a position relative to the cell n/2 of its block (offset_z, offset_x, offset_y) as a 16-bit integer of
   !> shifta(QGRID, SHIFT_BITS-12) units per cell (HISTORY_PARTICLE_write_*toi2, attribute QGRID), and UNDEF_SHORT is
   !> its fill value: a block of n cells needs n/2 cells below and n - n/2 above within -huge .. huge of the 16 bits.
   subroutine sdm_history_check_blocks( nk, ni, nj )
      use scale_prc, only: &
         PRC_abort
      use m_sdm_common, only: &
         SHIFT => SHIFT_BITS, &
         QGRID
      integer, intent(in) :: nk, ni, nj

      integer :: unit, nmax

      unit = shifta(QGRID, SHIFT-12)
      nmax = 1
      do while( fits(nmax+1) )
         nmax = nmax + 1
      enddo
      if( .not. ( fits(nk) .and. fits(ni) .and. fits(nj) ) ) then
         LOG_ERROR("sdm_history_check_blocks",*) 'the SD history (HISTORY_ITEM SD) holds the positions in blocks of', &
            ' at most ', nmax, ' cells in each direction; the blocks have ', nk, ' x ', ni, ' x ', nj, ' (z, x, y)', &
            ' cells: raise nbz, nbx, nby of PARAM_ATMOS_PHY_MP_SDM_performance'
         call PRC_abort
      endif

      return
   contains
      logical function fits( n )
         integer, intent(in) :: n
         fits = int(n/2, DP) * unit <= int(huge(UNDEF_SHORT), DP) &
                .and. int(n - n/2, DP) * unit - 1 <= int(huge(UNDEF_SHORT), DP)
      end function fits
   end subroutine sdm_history_check_blocks

   subroutine sdm_history_write(fid, sdnum, sdnumasl, sd_rk, sd_ri, sd_rj, sd_n, sd_r, sd_asl, SDM_FLAG_tracking, sdtrackid, Is_Activated, &
      SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, nb, sst, sen, time )
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         INVALID, &
         tracking_id, nt=>num_threads
      use scale_prc, only: &
         PRC_myrank
      use scale_time, only: &
         NOWSEC => TIME_NOWDAYSEC
      implicit none
      integer, intent(in)     :: fid
      integer, intent(in)     :: sdnum
      integer, intent(in)     :: sdnumasl
      real(RP_MP), intent(in)    :: sd_rk(sdnum)
      real(RP_MP), intent(in)    :: sd_ri(sdnum)
      real(RP_MP), intent(in)    :: sd_rj(sdnum)
      integer(IP_ND), intent(in) :: sd_n(sdnum)
      real(RP_MP), intent(in)    :: sd_r(sdnum)
      real(RP_MP), intent(in)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(inout) :: sdtrackid
      logical(1), intent(in)     :: Is_Activated(sdnum)
      logical, intent(in)     :: SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED
      integer, intent(in) :: nb
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      real(DP), intent(in), optional :: time  ! time of the output; default: the current time
      integer :: range(2)
      integer, allocatable :: ilist(:)  ! on the heap: the writer may run on the output worker (SD history of the GPU version)
      integer :: num_of_valid_particles
      !integer :: step, step_ti
      integer :: n
      integer :: np(nt), anp(nt+1), t, nst, nen

      allocate( ilist(sdnum) )

      !$omp parallel &
      !$omp private(t,n,nst,nen)
      t=1
      !$ t = omp_get_thread_num()  + 1

      nst = sdnum/nt*(t-1) + 1
      if( t==nt ) then
         nen = sdnum
      else
         nen = sdnum/nt*t
      endif
      np(t) = 0

      if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then

         do n = nst, nen
            if ( sd_rk(n) == INVALID ) cycle
            if ( Is_Activated(n) ) then
               np(t) = np(t) + 1
            end if
         enddo

      else

         do n = nst, nen
            if ( sd_rk(n) == INVALID ) cycle
            np(t) = np(t) + 1
         enddo

      endif

      !$omp end parallel

      anp(1) = 0
      do n = 2, nt+1
         anp(n) = anp(n-1) + np(n-1)
      enddo

      num_of_valid_particles = anp(nt+1)

      if( present(time) ) then
         call HISTORY_PARTICLE_write_steps(fid,time,num_of_valid_particles,range)
      else
         call HISTORY_PARTICLE_write_steps(fid,NOWSEC,num_of_valid_particles,range)
      endif

      if( num_of_valid_particles > 0 ) then

         !$omp parallel &
         !$omp private(t,n,nst,nen)
         t=1
         !$ t = omp_get_thread_num()  + 1

         nst = sdnum/nt*(t-1) + 1
         if( t==nt ) then
            nen = sdnum
         else
            nen = sdnum/nt*t
         endif
         np(t) = 0

         if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then

            do n=nst, nen
               if ( sd_rk(n) == INVALID) cycle
               if ( Is_Activated(n) ) then
                  np(t) = np(t) + 1
                  ilist(anp(t) + np(t)) = n
               end if
            enddo

         else

            do n=nst, nen
               if ( sd_rk(n) == INVALID) cycle
               np(t) = np(t) + 1
               ilist(anp(t) + np(t)) = n
            enddo

         endif

         !$omp end parallel

         call HISTORY_PARTICLE_write_npb(fid,varid_nsdb,num_of_valid_particles,ilist,range,nb,sst,sen)

         !call HISTORY_PARTICLE_write(fid,varid_z,num_of_valid_particles,ilist,range,sd_rk,rounding="down")
         !call HISTORY_PARTICLE_write(fid,varid_x,num_of_valid_particles,ilist,range,sd_ri,rounding="down")
         !call HISTORY_PARTICLE_write(fid,varid_y,num_of_valid_particles,ilist,range,sd_rj,rounding="down")
         call HISTORY_PARTICLE_write_rptoi2(fid,varid_z,num_of_valid_particles,ilist,range,sd_rk)
         call HISTORY_PARTICLE_write_rptoi2(fid,varid_x,num_of_valid_particles,ilist,range,sd_ri)
         call HISTORY_PARTICLE_write_rptoi2(fid,varid_y,num_of_valid_particles,ilist,range,sd_rj)

         call HISTORY_PARTICLE_write(fid,varid_nd,num_of_valid_particles,ilist,range,sd_n)
         call HISTORY_PARTICLE_write(fid,varid_rad,num_of_valid_particles,ilist,range,sd_R)
         !call HISTORY_PARTICLE_write(fid,varid_maero,num_of_valid_particles,ilist,range,sd_asl)
         call HISTORY_PARTICLE_write_rp_log10(fid,varid_maero,num_of_valid_particles,ilist,range,sd_asl)

         if( .not. SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then
            call HISTORY_PARTICLE_write(fid,varid_act,num_of_valid_particles,ilist,range,Is_Activated)
         endif

         if( SDM_FLAG_tracking ) then
            call HISTORY_PARTICLE_write(fid,varid_id,num_of_valid_particles,ilist,range,sdtrackid%id)
            call HISTORY_PARTICLE_write(fid,varid_irank,num_of_valid_particles,ilist,range,sdtrackid%irank)
            call HISTORY_PARTICLE_write(fid,varid_prank,num_of_valid_particles,ilist,range,sdtrackid%prank)
         endif

      endif

      if( SDM_FLAG_tracking ) then
         !$omp parallel do private(n)
         do n = 1, sdnum
            sdtrackid%prank(n) = PRC_myrank
         enddo
      endif

   end subroutine sdm_history_write

   subroutine sdm_history_write_ipos(fid, sdnum, sdnumasl, sd_qk, sd_qi, sd_qj, sd_n, sd_r, sd_asl, &
      SDM_FLAG_tracking, sdtrackid, Is_Activated, &
      SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED, nb, sst, sen )
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         INVALID => INVALID_POS, &
         tracking_id, nt=>num_threads
      use scale_prc, only: &
         PRC_myrank
      use scale_time, only: &
         NOWSEC => TIME_NOWDAYSEC
      implicit none
      integer, intent(in)     :: fid
      integer, intent(in)     :: sdnum
      integer, intent(in)     :: sdnumasl
      integer(IP_POS), intent(in)    :: sd_qk(sdnum)
      integer(IP_POS), intent(in)    :: sd_qi(sdnum)
      integer(IP_POS), intent(in)    :: sd_qj(sdnum)
      integer(IP_ND), intent(in) :: sd_n(sdnum)
      real(RP_MP), intent(in)    :: sd_r(sdnum)
      real(RP_MP), intent(in)    :: sd_asl(sdnum*sdnumasl)
      logical, intent(in) :: SDM_FLAG_tracking
      type(tracking_id), intent(inout) :: sdtrackid
      logical(1), intent(in)     :: Is_Activated(sdnum)
      logical, intent(in)     :: SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED
      integer, intent(in) :: nb
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      integer :: range(2)
      integer :: ilist(sdnum)
      integer :: num_of_valid_particles
      !integer :: step, step_ti
      integer :: n
      integer :: np(nt), anp(nt+1), t, nst, nen

      !$omp parallel &
      !$omp private(t,n,nst,nen)
      t=1
      !$ t = omp_get_thread_num()  + 1

      nst = sdnum/nt*(t-1) + 1
      if( t==nt ) then
         nen = sdnum
      else
         nen = sdnum/nt*t
      endif
      np(t) = 0

      if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then

         do n = nst, nen
            if ( sd_qk(n) == INVALID ) cycle
            if ( Is_Activated(n) ) then
               np(t) = np(t) + 1
            end if
         enddo

      else

         do n = nst, nen
            if ( sd_qk(n) == INVALID ) cycle
            np(t) = np(t) + 1
         enddo

      endif

      !$omp end parallel

      anp(1) = 0
      do n = 2, nt+1
         anp(n) = anp(n-1) + np(n-1)
      enddo

      num_of_valid_particles = anp(nt+1)

      call HISTORY_PARTICLE_write_steps(fid,NOWSEC,num_of_valid_particles,range)

      if( num_of_valid_particles > 0 ) then

         !$omp parallel &
         !$omp private(t,n,nst,nen)
         t=1
         !$ t = omp_get_thread_num()  + 1

         nst = sdnum/nt*(t-1) + 1
         if( t==nt ) then
            nen = sdnum
         else
            nen = sdnum/nt*t
         endif
         np(t) = 0

         if( SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then

            do n=nst, nen
               if ( sd_qk(n) == INVALID) cycle
               if ( Is_Activated(n) ) then
                  np(t) = np(t) + 1
                  ilist(anp(t) + np(t)) = n
               end if
            enddo

         else

            do n=nst, nen
               if ( sd_qk(n) == INVALID) cycle
               np(t) = np(t) + 1
               ilist(anp(t) + np(t)) = n
            enddo

         endif

         !$omp end parallel

         call HISTORY_PARTICLE_write_npb(fid,varid_nsdb,num_of_valid_particles,ilist,range,nb,sst,sen)

         !call HISTORY_PARTICLE_write(fid,varid_z,num_of_valid_particles,ilist,range,sd_qk)
         !call HISTORY_PARTICLE_write(fid,varid_x,num_of_valid_particles,ilist,range,sd_qi)
         !call HISTORY_PARTICLE_write(fid,varid_y,num_of_valid_particles,ilist,range,sd_qj)
         call HISTORY_PARTICLE_write_iptoi2(fid,varid_z,num_of_valid_particles,ilist,range,sd_qk)
         call HISTORY_PARTICLE_write_iptoi2(fid,varid_x,num_of_valid_particles,ilist,range,sd_qi)
         call HISTORY_PARTICLE_write_iptoi2(fid,varid_y,num_of_valid_particles,ilist,range,sd_qj)
         !call HISTORY_PARTICLE_write_i2_lr(fid,varid_z,num_of_valid_particles,ilist,range,sd_qk)
         !call HISTORY_PARTICLE_write_i2_lr(fid,varid_x,num_of_valid_particles,ilist,range,sd_qi)
         !call HISTORY_PARTICLE_write_i2_lr(fid,varid_y,num_of_valid_particles,ilist,range,sd_qj)
         call HISTORY_PARTICLE_write(fid,varid_nd,num_of_valid_particles,ilist,range,sd_n)
         call HISTORY_PARTICLE_write(fid,varid_rad,num_of_valid_particles,ilist,range,sd_R)
         !call HISTORY_PARTICLE_write(fid,varid_maero,num_of_valid_particles,ilist,range,sd_asl)
         !call HISTORY_PARTICLE_write_rsp_log10(fid,varid_maero,num_of_valid_particles,ilist,range,sd_asl)

         if( .not. SDM_HISTORY_FLAG_OUTPUT_ONLY_ACTIVATED ) then
            call HISTORY_PARTICLE_write(fid,varid_act,num_of_valid_particles,ilist,range,Is_Activated)
         endif

         if( SDM_FLAG_tracking ) then
            call HISTORY_PARTICLE_write(fid,varid_id,num_of_valid_particles,ilist,range,sdtrackid%id)
            call HISTORY_PARTICLE_write(fid,varid_irank,num_of_valid_particles,ilist,range,sdtrackid%irank)
            call HISTORY_PARTICLE_write(fid,varid_prank,num_of_valid_particles,ilist,range,sdtrackid%prank)
         endif

      endif

      if( SDM_FLAG_tracking ) then
         !$omp parallel do private(n)
         do n = 1, sdnum
            sdtrackid%prank(n) = PRC_myrank
         enddo
      endif

   end subroutine sdm_history_write_ipos

   subroutine sdm_history_close(fid)
      integer, intent(in) :: fid

      call FILE_PARTICLE_close(fid)

   end subroutine sdm_history_close

   !-----------------------------------------------------------------------------
   ! Zarr store of the SD restart (FILE_CARTESC_FORMAT = 'ZARR'): the arrays of each process as in its
   ! NetCDF file, with the process as the last dimension, written whole (one shard), and the block
   ! layout of each process: Block_start (first slot of each block), Offset_*, NSDB, and the global
   ! attributes sdm_nbx, sdm_nby, sdm_nbz.

   subroutine restart_put_zarr_r4( fid, id, valid, a )
      integer,  intent(in) :: fid, id
      logical,  intent(in) :: valid(:)
      real(SP), intent(in) :: a(:)
      real(SP), allocatable :: w(:)
      integer :: n
      allocate( w(size(valid)) )
      !$omp parallel do
      do n = 1, size(valid)
         w(n) = merge( a(n), CONST_UNDEF4, valid(n) )
      enddo
      call particle_put( fid, files(fid)%vars_info(id)%varid, w, (/1/), (/size(w)/) )
   end subroutine restart_put_zarr_r4

   subroutine restart_put_zarr_r8( fid, id, valid, a )
      integer,  intent(in) :: fid, id
      logical,  intent(in) :: valid(:)
      real(DP), intent(in) :: a(:)
      real(DP), allocatable :: w(:)
      integer :: n
      allocate( w(size(valid)) )
      !$omp parallel do
      do n = 1, size(valid)
         w(n) = merge( a(n), CONST_UNDEF8, valid(n) )
      enddo
      call particle_put( fid, files(fid)%vars_info(id)%varid, w, (/1/), (/size(w)/) )
   end subroutine restart_put_zarr_r8

   subroutine restart_put_zarr_i2( fid, id, valid, a )
      integer,    intent(in) :: fid, id
      logical,    intent(in) :: valid(:)
      integer(2), intent(in) :: a(:)
      integer(2), allocatable :: w(:)
      integer :: n
      allocate( w(size(valid)) )
      !$omp parallel do
      do n = 1, size(valid)
         w(n) = merge( a(n), UNDEF_SHORT, valid(n) )
      enddo
      call particle_put( fid, files(fid)%vars_info(id)%varid, w, (/1/), (/size(w)/) )
   end subroutine restart_put_zarr_i2

   subroutine restart_put_zarr_i4( fid, id, valid, a )
      integer,     intent(in) :: fid, id
      logical,     intent(in) :: valid(:)
      integer(SP), intent(in) :: a(:)
      integer(SP), allocatable :: w(:)
      integer :: n
      allocate( w(size(valid)) )
      !$omp parallel do
      do n = 1, size(valid)
         w(n) = merge( a(n), UNDEF_INT, valid(n) )
      enddo
      call particle_put( fid, files(fid)%vars_info(id)%varid, w, (/1/), (/size(w)/) )
   end subroutine restart_put_zarr_i4

   subroutine restart_put_zarr_i8( fid, id, valid, a )
      integer,     intent(in) :: fid, id
      logical,     intent(in) :: valid(:)
      integer(DP), intent(in) :: a(:)
      integer(DP), allocatable :: w(:)
      integer :: n
      allocate( w(size(valid)) )
      !$omp parallel do
      do n = 1, size(valid)
         w(n) = merge( a(n), UNDEF_INT64, valid(n) )
      enddo
      call particle_put( fid, files(fid)%vars_info(id)%varid, w, (/1/), (/size(w)/) )
   end subroutine restart_put_zarr_i8

   !> the layout of this run in the store (before FILE_PARTICLE_endreg); returns the id of Block_start
   subroutine restart_layout_zarr( fid, nb_dimid, nbx, nby, nbz, varid_bst, sdnum )
      use mpi
      use scale_prc, only: &
         PRC_abort, &
         PRC_LOCAL_COMM_WORLD
      use scale_file, only: &
         FILE_set_attribute
      integer, intent(in)  :: fid, nb_dimid, nbx, nby, nbz
      integer, intent(out) :: varid_bst
      integer, intent(in)  :: sdnum
      integer :: smin, smax, ierr
      ! the arrays of all processes have the length of process 0 in the store
      call MPI_Allreduce( sdnum, smin, 1, MPI_INTEGER, MPI_MIN, PRC_LOCAL_COMM_WORLD, ierr )
      call MPI_Allreduce( sdnum, smax, 1, MPI_INTEGER, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )
      if( smin /= smax ) then
         LOG_ERROR("restart_layout_zarr",*) 'the SD restart in a Zarr store needs the same SD slots on all processes: ', &
                                            smin, smax, ' (subdomains of the same size)'
         call PRC_abort
      endif
      call FILE_set_attribute( files(fid)%zfid, "global", "sdm_nbx", (/nbx/) )
      call FILE_set_attribute( files(fid)%zfid, "global", "sdm_nby", (/nby/) )
      call FILE_set_attribute( files(fid)%zfid, "global", "sdm_nbz", (/nbz/) )
      call FILE_PARTICLE_reg( fid, "Block_start", "Index of the first slot of the SDs of the block", "1", "", &
                              1, (/nb_dimid/), "INT", varid_bst, fillvalue=.false. )
   end subroutine restart_layout_zarr

   !-----------------------------------------------------------------------------
   !> read the SD restart from a Zarr store. With the same processes and block layout as the store,
   !> this process reads its own arrays (as from its NetCDF file). Otherwise each process reads the
   !> arrays of the processes of the store whose subdomains overlap its own, takes the SDs inside its
   !> subdomain and puts them, in the order of the store, into the slots of its blocks; the positions
   !> (from the block centre, in 1/QGRID of a cell) are shifted by the whole cells between the block
   !> centres of the store and of this run (from the block numbers, in cells), so that they stay exact.
   !> The SDs are counted against NSDB of the store, so that none is lost.
   !> Positions are returned as integers (pk, pi, pj) with valid; pos_undef: the missing position.
   subroutine restart_read_zarr( basename, sdnum, sdnumasl, valid, pk, pi, pj, qk, qi, qj, qprec, nsd_store, &
                                 sd_n, sd_r, sd_asl,                                                     &
                                 tracking, sdtrackid, aslmw, aslion, aslrho,                             &
                                 nb, nbx, nby, nbz, dz, dx, dy, sst, sen, pos_undef, int_pos             )
      use iso_c_binding, only: &
         c_loc, &
         c_ptr
      use mpi
      use scale_prc, only: &
         PRC_abort,  &
         PRC_myrank, &
         PRC_nprocs, &
         PRC_LOCAL_COMM_WORLD
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y, &
         PRC_2Drank
      use scale_atmos_grid_cartesC_index, only: &
         KMAX,  &
         IMAX,  &
         JMAX,  &
         IMAXG, &
         JMAXG
      use scale_file_h, only: &
         FILE_REAL4,    &
         FILE_REAL8,    &
         FILE_INTEGER2, &
         FILE_INTEGER4, &
         FILE_INTEGER8
      use scale_file, only: &
         FILE_open,         &
         FILE_close,        &
         FILE_zarr_read,    &
         FILE_zarr_inq_var, &
         FILE_get_attribute
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         QGRID, &
         tracking_id
      character(len=*),  intent(in)  :: basename
      integer,           intent(in)  :: sdnum, sdnumasl
      ! another layout: valid(sdnum) and the positions pk, pi, pj(sdnum) as stored (from the block centre), allocated
      ! here; the same layout: they stay unallocated, the positions as stored are read into qk, qi, qj (oprec qprec of
      ! FILE_zarr_read), and nsd_store is the number of SDs of this process in the store
      logical,  allocatable, intent(inout) :: valid(:)
      real(DP), allocatable, intent(inout) :: pk(:), pi(:), pj(:)
      type(c_ptr),       intent(in)  :: qk, qi, qj
      integer,           intent(in)  :: qprec
      integer(8),        intent(out) :: nsd_store
      integer(IP_ND),    intent(out), target :: sd_n(sdnum)
      real(RP_MP),       intent(out), target :: sd_r(sdnum), sd_asl(sdnum*sdnumasl)
      logical,           intent(in)  :: tracking
      type(tracking_id), intent(inout), target :: sdtrackid
      real(RP_MP),       intent(out), target :: aslmw(sdnumasl), aslion(sdnumasl), aslrho(sdnumasl)
      integer,           intent(in)  :: nb, nbx, nby, nbz
      real(RP),          intent(in)  :: dz, dx, dy
      integer,           intent(in)  :: sst(nb), sen(nb)
      real(DP),          intent(in)  :: pos_undef
      logical,           intent(in)  :: int_pos    ! integer positions (SDM_movement_use_int)

      integer :: zfid, dtype, nd, shp(2), ibuf(1), ierr
      real(DP) :: rbuf(1)
      logical :: found, same, same_all
      integer :: np_o, nb_o, sdnum_o, npx_o, npy_o, nbx_o, nby_o, nbz_o, imax_o, jmax_o
      integer :: ivx_o, ivy_o, ivz_o
      integer, allocatable, target :: bst_o(:), nsdb_o(:)
      real(DP), allocatable, target :: rq(:), zq(:), xq(:), yq(:)
      integer(IP_ND), allocatable, target :: nq(:)
      real(RP_MP), allocatable, target :: radq(:), aslq(:)
      integer(SP), allocatable, target :: idq(:), irq(:), prq(:)
      integer(8) :: cnx(nb), cny(nb), cnz(nb), cox, coy, coz, gi, gj, gk, w
      real(DP) :: gx, gy, gz, qd
      integer(8) :: nstore, nmine, nsum
      integer :: cnt(nb), nover, nout
      integer :: ix0, jy0, ivx, ivy, ivz, q, qx, qy, b, s, s0, s1, n, m, bx, by, bz
      character(len=8) :: names(3) = (/ 'Z', 'X', 'Y' /)
      character(len=8) :: tnames(3) = (/ 'ID   ', 'IRank', 'PRank' /)
      !---------------------------------------------------------------------------

      call FILE_open( basename, zfid, zarr=.true. )
      LOG_INFO("restart_read_zarr",*) 'SD restart from the Zarr store ', trim(basename), '.zarr'

      ! the store and its layout
      call FILE_zarr_inq_var( zfid, 'Z', dtype, nd, shp, found )
      if( .not. found .or. nd /= 2 ) call fail( 'no array Z (index, process)' )
      if( int_pos .neqv. ( dtype /= FILE_REAL4 .and. dtype /= FILE_REAL8 ) ) &
         call fail( 'positions of another type (SDM_movement_use_int)' )
      sdnum_o = shp(1)
      np_o    = shp(2)
      call FILE_zarr_inq_var( zfid, 'Block_start', dtype, nd, shp, found )
      if( .not. found .or. nd /= 2 .or. dtype /= FILE_INTEGER4 ) call fail( 'no array Block_start (nb, process)' )
      nb_o = shp(1)
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_prc_num_x', ibuf ); npx_o = ibuf(1)
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_prc_num_y', ibuf ); npy_o = ibuf(1)
      call FILE_get_attribute( zfid, 'global', 'sdm_nbx', ibuf ); nbx_o = ibuf(1)
      call FILE_get_attribute( zfid, 'global', 'sdm_nby', ibuf ); nby_o = ibuf(1)
      call FILE_get_attribute( zfid, 'global', 'sdm_nbz', ibuf ); nbz_o = ibuf(1)
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_index_imaxg', ibuf )
      if( ibuf(1) /= IMAXG ) call fail( 'another IMAXG' )
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_index_jmaxg', ibuf )
      if( ibuf(1) /= JMAXG ) call fail( 'another JMAXG' )
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_index_kmaxg', ibuf )
      if( ibuf(1) /= KMAX ) call fail( 'another KMAX' )
      ! another grid spacing (the positions are in cells; the spacing of process 0 in the store and of this
      ! process differ by the rounding of the face coordinates, much more than 1e-6 in single precision)
      call FILE_get_attribute( zfid, 'X', 'scale_factor', rbuf )
      if( abs( rbuf(1) - dx ) > 1.E-3_DP * dx ) call fail( 'another DX' )
      call FILE_get_attribute( zfid, 'Y', 'scale_factor', rbuf )
      if( abs( rbuf(1) - dy ) > 1.E-3_DP * dy ) call fail( 'another DY' )
      call FILE_get_attribute( zfid, 'Z', 'scale_factor', rbuf )
      if( abs( rbuf(1) - dz ) > 1.E-3_DP * dz ) call fail( 'another DZ' )
      call FILE_get_attribute( zfid, 'X', 'QGRID', ibuf )
      if( ibuf(1) /= QGRID ) call fail( 'another QGRID' )
      if( np_o /= npx_o * npy_o ) call fail( 'process dimension and scale_cartesC_prc_num_x/y differ' )
      call FILE_zarr_inq_var( zfid, 'ND', dtype, nd, shp, found )
      if( .not. found .or. dtype /= merge( FILE_INTEGER8, FILE_INTEGER4, IP_ND == DP ) ) call fail( 'ND of another type' )
      call FILE_zarr_inq_var( zfid, 'NSDB', dtype, nd, shp, found )
      if( .not. found .or. dtype /= FILE_INTEGER4 ) call fail( 'NSDB of another type' )
      if( tracking ) then
         do n = 1, 3
            call FILE_zarr_inq_var( zfid, trim(tnames(n)), dtype, nd, shp, found )
            if( .not. found .or. dtype /= FILE_INTEGER4 ) call fail( trim(tnames(n))//' missing or of another type' )
         enddo
      endif
      call FILE_zarr_read( zfid, 'AslMw',  c_loc(aslmw),  RP_MP, (/1/), (/sdnumasl/) )
      call FILE_zarr_read( zfid, 'AslIon', c_loc(aslion), RP_MP, (/1/), (/sdnumasl/) )
      call FILE_zarr_read( zfid, 'AslRho', c_loc(aslrho), RP_MP, (/1/), (/sdnumasl/) )

      ! the same processes and blocks: the block starts of this process in the store
      allocate( bst_o(nb_o), nsdb_o(nb_o) )
      same = np_o == PRC_nprocs .and. npx_o == PRC_NUM_X .and. npy_o == PRC_NUM_Y .and. sdnum_o == sdnum &
             .and. nb_o == nb .and. nbx_o == nbx .and. nby_o == nby .and. nbz_o == nbz
      ! the positions are read as stored into qk, qi, qj: only of the type of this run
      do n = 1, 3
         call FILE_zarr_inq_var( zfid, names(n), dtype, nd, shp, found )
         if( qprec == 0 ) then
            same = same .and. found .and. dtype == merge( FILE_INTEGER2, FILE_INTEGER4, IP_POS == 2 )
         else
            same = same .and. found .and. dtype == merge( FILE_REAL4, FILE_REAL8, qprec == 4 )
         endif
      enddo
      if( same ) then
         call FILE_zarr_read( zfid, 'Block_start', c_loc(bst_o), 0, (/1,PRC_myrank+1/), (/nb_o,1/) )
         same = all( bst_o(:) == sst(:) )
      endif
      call MPI_Allreduce( same, same_all, 1, MPI_LOGICAL, MPI_LAND, PRC_LOCAL_COMM_WORLD, ierr )

      nsd_store = 0
      if( same_all ) then
         LOG_INFO("restart_read_zarr",*) 'the same processes and blocks: the arrays of this process'
         q = PRC_myrank + 1
         call FILE_zarr_read( zfid, names(1), qk, qprec, (/1,q/), (/sdnum,1/) )
         call FILE_zarr_read( zfid, names(2), qi, qprec, (/1,q/), (/sdnum,1/) )
         call FILE_zarr_read( zfid, names(3), qj, qprec, (/1,q/), (/sdnum,1/) )
         call FILE_zarr_read( zfid, 'ND',    c_loc(sd_n),   0,     (/1,q/), (/sdnum,1/) )
         call FILE_zarr_read( zfid, 'Rad',   c_loc(sd_r),   RP_MP, (/1,q/), (/sdnum,1/) )
         call FILE_zarr_read( zfid, 'MAero', c_loc(sd_asl), RP_MP, (/1,q/), (/sdnum,1/) )
         if( tracking ) then
            call FILE_zarr_read( zfid, 'ID',    c_loc(sdtrackid%id),    0, (/1,q/), (/sdnum,1/) )
            call FILE_zarr_read( zfid, 'IRank', c_loc(sdtrackid%irank), 0, (/1,q/), (/sdnum,1/) )
            call FILE_zarr_read( zfid, 'PRank', c_loc(sdtrackid%prank), 0, (/1,q/), (/sdnum,1/) )
         endif
         ! the SDs of the blocks of this process in the store
         call FILE_zarr_read( zfid, 'NSDB', c_loc(nsdb_o), 0, (/1,q/), (/nb_o,1/) )
         call FILE_close( zfid )
         nsd_store = sum( int( nsdb_o, 8 ) )
         return
      endif
      allocate( valid(sdnum), pk(sdnum), pi(sdnum), pj(sdnum) )
      allocate( rq(sdnum_o) )

      LOG_INFO("restart_read_zarr",'(1x,A,I0,A,I0,A,3(I0,1x),A,I0)') 'another layout: processes ', &
         npx_o, ' x ', npy_o, ', blocks ', nbx_o, nby_o, nbz_o, '(x y z), slots ', sdnum_o
      LOG_INFO_CONT('(1x,A,I0,A,I0,A,3(I0,1x),A,I0)') 'this run: processes ', PRC_NUM_X, ' x ', PRC_NUM_Y, &
         ', blocks ', nbx, nby, nbz, '(x y z), slots ', sdnum

      ! the blocks of this run: their centres in cells of the whole domain, as OFFSET_* of the model
      ! (the first cell of the block and half of its width)
      ix0 = PRC_2Drank(PRC_myrank,1) * IMAX
      jy0 = PRC_2Drank(PRC_myrank,2) * JMAX
      ivx = IMAX / nbx
      ivy = JMAX / nby
      ivz = KMAX / nbz
      if( ivx * nbx /= IMAX .or. ivy * nby /= JMAX .or. ivz * nbz /= KMAX ) &
         call fail( 'the blocks of this run (nbx, nby, nbz) do not divide IMAX, JMAX, KMAX' )
      do b = 1, nb
         cnx(b) = ix0 + mod( b-1, nbx ) * ivx + ivx / 2
         cny(b) = jy0 + mod( (b-1) / nbx, nby ) * ivy + ivy / 2
         cnz(b) = ( (b-1) / (nbx*nby) ) * ivz + ivz / 2
      enddo
      imax_o = IMAXG / npx_o
      jmax_o = JMAXG / npy_o
      ivx_o = imax_o / nbx_o
      ivy_o = jmax_o / nby_o
      ivz_o = KMAX / nbz_o
      if( imax_o * npx_o /= IMAXG .or. jmax_o * npy_o /= JMAXG .or. ivx_o * nbx_o /= imax_o .or. ivy_o * nby_o /= jmax_o &
          .or. ivz_o * nbz_o /= KMAX ) call fail( 'its blocks do not divide the subdomains' )
      qd = real( QGRID, DP )

      valid(:) = .false.
      pk(:) = 0.0_DP
      pi(:) = 0.0_DP
      pj(:) = 0.0_DP
      sd_n(:) = merge( UNDEF_INT64, int(UNDEF_INT,8), IP_ND == DP )
      sd_r(:) = real( CONST_UNDEF4, RP_MP )
      sd_asl(:) = real( CONST_UNDEF4, RP_MP )
      if( tracking ) then
         sdtrackid%id(:) = UNDEF_INT
         sdtrackid%irank(:) = UNDEF_INT
         sdtrackid%prank(:) = UNDEF_INT
      endif
      allocate( zq(sdnum_o), xq(sdnum_o), yq(sdnum_o), nq(sdnum_o), radq(sdnum_o), aslq(sdnum_o) )
      if( tracking ) allocate( idq(sdnum_o), irq(sdnum_o), prq(sdnum_o) )
      cnt(:) = 0
      nover = 0
      nout = 0

      do q = 0, np_o - 1
         qx = mod( q, npx_o )
         qy = q / npx_o
         if( qx * imax_o >= ix0 + IMAX .or. (qx+1) * imax_o <= ix0 ) cycle
         if( qy * jmax_o >= jy0 + JMAX .or. (qy+1) * jmax_o <= jy0 ) cycle
         call FILE_zarr_read( zfid, 'Block_start', c_loc(bst_o), 0, (/1,q+1/), (/nb_o,1/) )
         ! the slots of the blocks: increasing (equal for empty blocks) within the arrays
         if( bst_o(1) < 1 .or. bst_o(nb_o) > sdnum_o + 1 ) call fail( 'Block_start out of the arrays' )
         if( any( bst_o(2:nb_o) < bst_o(1:nb_o-1) ) ) call fail( 'Block_start not increasing' )
         call FILE_zarr_read( zfid, 'Z',     c_loc(zq),   8,     (/1,q+1/), (/sdnum_o,1/) )
         call FILE_zarr_read( zfid, 'X',     c_loc(xq),   8,     (/1,q+1/), (/sdnum_o,1/) )
         call FILE_zarr_read( zfid, 'Y',     c_loc(yq),   8,     (/1,q+1/), (/sdnum_o,1/) )
         call FILE_zarr_read( zfid, 'ND',    c_loc(nq),   0,     (/1,q+1/), (/sdnum_o,1/) )
         call FILE_zarr_read( zfid, 'Rad',   c_loc(radq), RP_MP, (/1,q+1/), (/sdnum_o,1/) )
         call FILE_zarr_read( zfid, 'MAero', c_loc(aslq), RP_MP, (/1,q+1/), (/sdnum_o,1/) )
         if( tracking ) then
            call FILE_zarr_read( zfid, 'ID',    c_loc(idq), 0, (/1,q+1/), (/sdnum_o,1/) )
            call FILE_zarr_read( zfid, 'IRank', c_loc(irq), 0, (/1,q+1/), (/sdnum_o,1/) )
            call FILE_zarr_read( zfid, 'PRank', c_loc(prq), 0, (/1,q+1/), (/sdnum_o,1/) )
         endif
         do b = 1, nb_o
            s0 = bst_o(b)
            s1 = sdnum_o
            if( b < nb_o ) s1 = bst_o(b+1) - 1
            ! the centre of the block in cells of the whole domain
            cox = qx * imax_o + mod( b-1, nbx_o ) * ivx_o + ivx_o / 2
            coy = qy * jmax_o + mod( (b-1) / nbx_o, nby_o ) * ivy_o + ivy_o / 2
            coz = ( (b-1) / (nbx_o*nby_o) ) * ivz_o + ivz_o / 2
            do s = s0, s1
               if( zq(s) == pos_undef ) cycle
               ! the position from the lower end of the whole (periodic) domain [1/QGRID cell] (exact in
               ! double precision: the stored values have at most 32 significant bits) and its cell
               gx = real( cox, DP ) * qd + xq(s)
               gy = real( coy, DP ) * qd + yq(s)
               gz = real( coz, DP ) * qd + zq(s)
               gi = floor( gx / qd, 8 )
               gj = floor( gy / qd, 8 )
               gk = floor( gz / qd, 8 )
               w = modulo( gi, int(IMAXG,8) )
               gx = gx + real( w - gi, DP ) * qd
               gi = w
               w = modulo( gj, int(JMAXG,8) )
               gy = gy + real( w - gj, DP ) * qd
               gj = w
               if( gi < ix0 .or. gi >= ix0 + IMAX .or. gj < jy0 .or. gj >= jy0 + JMAX ) cycle
               if( gk < 0 .or. gk >= KMAX ) then
                  nout = nout + 1
                  cycle
               endif
               bx = min( int( gi - ix0 ) / ivx, nbx - 1 )
               by = min( int( gj - jy0 ) / ivy, nby - 1 )
               bz = min( int( gk ) / ivz, nbz - 1 )
               n = 1 + bx + by * nbx + bz * nbx * nby
               if( sst(n) + cnt(n) > sen(n) ) then
                  nover = nover + 1
                  cycle
               endif
               m = sst(n) + cnt(n)
               cnt(n) = cnt(n) + 1
               valid(m) = .true.
               pi(m) = gx - real( cnx(n), DP ) * qd
               pj(m) = gy - real( cny(n), DP ) * qd
               pk(m) = gz - real( cnz(n), DP ) * qd
               sd_n(m)   = nq(s)
               sd_r(m)   = radq(s)
               sd_asl(m) = aslq(s)
               if( tracking ) then
                  sdtrackid%id(m)    = idq(s)
                  sdtrackid%irank(m) = irq(s)
                  sdtrackid%prank(m) = prq(s)
               endif
            enddo
         enddo
      enddo

      ! the SDs of the store: the processes of the store shared among the processes of this run
      nstore = 0
      do q = PRC_myrank, np_o - 1, PRC_nprocs
         call FILE_zarr_read( zfid, 'NSDB', c_loc(nsdb_o), 0, (/1,q+1/), (/nb_o,1/) )
         nstore = nstore + sum( int( nsdb_o, 8 ) )
      enddo
      call FILE_close( zfid )

      if( nover > 0 .or. nout > 0 ) then
         LOG_ERROR("restart_read_zarr",*) 'SDs beyond the slots of their blocks: ', nover, ', beyond the vertical domain: ', nout
         LOG_ERROR_CONT(*) 'the blocks of this run hold fewer SDs (sdm_extbuf, sdm_inisdnc, nbx, nby, nbz)'
         call PRC_abort
      endif
      nmine = sum( int( cnt, 8 ) )
      call MPI_Allreduce( MPI_IN_PLACE, nstore, 1, MPI_INTEGER8, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
      call MPI_Allreduce( nmine, nsum, 1, MPI_INTEGER8, MPI_SUM, PRC_LOCAL_COMM_WORLD, ierr )
      LOG_INFO("restart_read_zarr",'(1x,A,I0,A,I0,A,I0)') 'SDs: this process ', nmine, ', all processes ', nsum, &
                                                         ', the store ', nstore
      if( nsum /= nstore ) then
         LOG_ERROR("restart_read_zarr",*) 'the SDs of all processes differ from those of the store: ', nsum, nstore
         call PRC_abort
      endif

   contains

      subroutine fail( msg )
         character(len=*), intent(in) :: msg
         LOG_ERROR("restart_read_zarr",*) trim(basename), '.zarr: ', msg
         call PRC_abort
      end subroutine fail

   end subroutine restart_read_zarr

   !> the SDs read in the same layout against NSDB of the store
   subroutine check_nsd( nvalid, nsd_store )
      use scale_prc, only: &
         PRC_abort
      integer(8), intent(in) :: nvalid, nsd_store
      if( nvalid /= nsd_store ) then
         LOG_ERROR("restart_read_zarr",*) nvalid, ' SDs of this process in the store, NSDB ', nsd_store
         call PRC_abort
      endif
   end subroutine check_nsd

  !-----------------------------------------------------------------------------
   !-----------------------------------------------------------------------------
   ! Zarr store of the SD history: the NetCDF layout of each process with the process as the last
   ! dimension. A variable with the dimensions (index, step) becomes (index, step, process), chunks
   ! of (chunksize, 1, 1) filled with the fill value, written by their process. The steps grow with
   ! the writes of each process (the longest at the close). Time-dependent variables (NSD, range)
   ! have the records of the store instead of the time index, and the time coordinate comes with them.
   ! Variables of the dimension numatype alone (the aerosol constants) are written by process 0.

   subroutine particle_def_dim_zarr( fid, name, dim, dimid )
      use scale_file, only: &
         FILE_zarr_def_dim, &
         FILE_set_zarr_chunk
      integer, intent(in) :: fid
      character(len=*), intent(in) :: name
      integer, intent(in) :: dim     ! 0: grows with the writes; < 0: the time dimension (records)
      integer, intent(out) :: dimid

      files(fid)%nzdims = files(fid)%nzdims + 1
      dimid = files(fid)%nzdims
      files(fid)%zdims(dimid) = name
      if( name == "numatype" ) call FILE_set_zarr_chunk( 'numatype', 1, shard=dim )  ! one shard for all types
      if( dim >= 0 ) call FILE_zarr_def_dim( files(fid)%zfid, name, dim )

   end subroutine particle_def_dim_zarr

   subroutine particle_reg_zarr( fid, id, fillvalue )
      use scale_prc, only: &
         PRC_abort
      use scale_file_h, only: &
         FILE_REAL4, FILE_REAL8, FILE_INTEGER1, FILE_INTEGER2, FILE_INTEGER4, FILE_INTEGER8
      use scale_file, only: &
         FILE_zarr_def_var, &
         FILE_set_attribute
      integer, intent(in) :: fid
      integer, intent(in) :: id
      logical, intent(in) :: fillvalue
      character(len=H_SHORT) :: dnames(10), dn
      integer :: nd, n, dtype, vid
      real(DP) :: fill, tint
      logical :: ztime, zproc

      associate( v => files(fid)%vars_info(id) )
      if( v%name == "time" ) then  ! the time coordinate comes with the records
         v%varid = -1
         return
      endif
      nd = 0
      ztime = .false.
      zproc = .false.
      do n = 1, v%ndims
         dn = files(fid)%zdims(v%dimids(n))
         if( dn == "time" ) then
            ztime = .true.
            cycle
         endif
         if( dn /= "numatype" ) zproc = .true.
         nd = nd + 1
         dnames(nd) = dn
      enddo
      zproc = zproc .or. ztime
      if( zproc ) then
         nd = nd + 1
         dnames(nd) = "process"
      endif

      select case( v%nf90_datatype )
      case( NF90_REAL )  ! also REAL2: float32 on disk, as in the NetCDF file
         dtype = FILE_REAL4
         fill = merge( real(CONST_UNDEF4,DP), real(NF90_FILL_FLOAT,DP), fillvalue )
      case( NF90_REAL8 )
         dtype = FILE_REAL8
         fill = merge( real(CONST_UNDEF8,DP), real(NF90_FILL_DOUBLE,DP), fillvalue )
      case( NF90_BYTE )
         dtype = FILE_INTEGER1
         fill = merge( real(UNDEF_BYTE,DP), real(NF90_FILL_BYTE,DP), fillvalue )
      case( NF90_SHORT )
         dtype = FILE_INTEGER2
         fill = merge( real(UNDEF_SHORT,DP), real(NF90_FILL_SHORT,DP), fillvalue )
      case( NF90_INT )
         dtype = FILE_INTEGER4
         fill = merge( real(UNDEF_INT,DP), real(NF90_FILL_INT,DP), fillvalue )
      case( NF90_INT64 )
         dtype = FILE_INTEGER8
         fill = real(UNDEF_INT64,DP)  ! -2**63, exact as a double
      case default
         LOG_ERROR("particle_reg_zarr",*) 'unsupported type of ', trim(v%name)
         call PRC_abort
      end select
      tint = 0.0_DP
      if( ztime ) tint = 1.0_DP
      call FILE_zarr_def_var( files(fid)%zfid, v%name, dtype, dnames(1:nd), tint, fill, fillvalue, vid )
      call FILE_set_attribute( files(fid)%zfid, v%name, "long_name", v%long_name )
      call FILE_set_attribute( files(fid)%zfid, v%name, "units", v%units )
      if( v%standard_name /= "" ) call FILE_set_attribute( files(fid)%zfid, v%name, "standard_name", v%standard_name )
      if( v%nf90_datatype == NF90_REAL .and. files(fid)%real_datatype == "REAL2" ) then
         call FILE_set_attribute( files(fid)%zfid, v%name, "real_precision", "half" )  ! as in the NetCDF file
      endif
      v%varid = vid
      v%ztime = ztime
      v%zproc = zproc
      v%zpad  = 0
      if( nd > 0 ) then
         if( dnames(1) == "index" ) v%zpad = files(fid)%chunksize
      endif
      end associate

   end subroutine particle_reg_zarr

   ! a write to the Zarr store; may run on the output worker (no MPI, no stop there)
   subroutine particle_put_zarr( fid, varid, ptr, sprec, start, count, time )
      use iso_c_binding, only: &
         c_ptr
      use scale_prc, only: &
         PRC_myrank
      use scale_file, only: &
         FILE_zarr_write
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      type(c_ptr), intent(in) :: ptr
      integer, intent(in) :: sprec  ! 4: real(SP), 8: real(DP), 0: the type of the variable (integers)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      integer :: s(size(start)+1), c(size(count)+1)
      integer :: id, n, nd
      real(DP) :: t

      id = 0
      do n = 1, files(fid)%nvars
         if( files(fid)%vars_info(n)%varid == varid ) then
            id = n
            exit
         endif
      enddo
      if( id == 0 ) then
         call zcheck( -1 )
         return
      endif
      associate( v => files(fid)%vars_info(id) )
      if( .not. v%zproc .and. PRC_myrank /= 0 ) return  ! the same values on every process
      nd = size(start)
      if( v%ztime ) nd = nd - 1  ! the record index is the time of the store
      s(1:nd) = start(1:nd)
      c(1:nd) = count(1:nd)
      if( v%zproc ) then
         nd = nd + 1
         s(nd) = PRC_myrank + 1
         c(nd) = 1
      endif
      t = 0.0_DP
      if( present(time) ) t = time
      call zcheck( FILE_zarr_write( files(fid)%zfid, varid, ptr, sprec, t, t, s(1:nd), c(1:nd), v%zpad ) )
      end associate

   end subroutine particle_put_zarr

   subroutine particle_sync( fid )
      use scale_file, only: &
         FILE_zarr_flush
      integer, intent(in) :: fid
      if( files(fid)%zarr ) then
         call zcheck( FILE_zarr_flush( files(fid)%zfid ) )
      else
         call check( nf90_sync(files(fid)%fid) )
      endif
   end subroutine particle_sync

   subroutine zcheck( error )
      use scale_prc, only: &
         PRC_abort
      integer, intent(in) :: error
      if( error == 0 ) return
      write(*,*) 'Error in the Zarr store of the SD history: ', error
      if( sdm_file_in_worker ) then
         ! the first error stops the model on the main thread (ZARR_JOB_ERROR of scale_file_zarr.h)
         if( sdm_file_worker_status == NF90_NOERR ) sdm_file_worker_status = -1000
         return
      endif
      call PRC_abort
   end subroutine zcheck

   subroutine particle_put_i1( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      integer(1), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 0, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_i1

   subroutine particle_put_i2( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      integer(2), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 0, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_i2

   subroutine particle_put_i4( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      integer(SP), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 0, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_i4

   subroutine particle_put_i8( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      integer(DP), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 0, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_i8

   subroutine particle_put_r4( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      real(SP), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 4, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_r4

   subroutine particle_put_r8( fid, varid, val, start, count, time )
      use iso_c_binding, only: &
         c_loc
      integer, intent(in) :: fid
      integer, intent(in) :: varid
      real(DP), intent(in), target, contiguous :: val(:)
      integer, intent(in) :: start(:), count(:)
      real(DP), intent(in), optional :: time
      if( files(fid)%zarr ) then
         call particle_put_zarr( fid, varid, c_loc(val), 8, start, count, time )
      else
         call check( nf90_put_var(files(fid)%fid, varid, val, start = start, count = count) )
      endif
   end subroutine particle_put_r8

   subroutine check( status )
      use scale_prc, only: &
         PRC_abort
    implicit none
    integer, intent(in) :: status

    if( status == NF90_NOERR ) return

    write(*,*) 'Netcdf error number = ', status
    write(*,*) 'Error Message: ', trim( NF90_STRERROR(status) )
    if( sdm_file_in_worker ) then
       ! the first error stops the model on the main thread
       if( sdm_file_worker_status == NF90_NOERR ) sdm_file_worker_status = status
       return
    endif
    call PRC_abort
  end subroutine check

end module m_sdm_file
