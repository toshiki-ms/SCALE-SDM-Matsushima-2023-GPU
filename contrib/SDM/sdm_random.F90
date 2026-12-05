!-------------------------------------------------------------------------------
!> module RANDOM
!!
!! @par Description
!!          random number generation module
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module m_sdm_random_mt
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  !$ use omp_lib
  use scale_precision
  use scale_io
  implicit none
  private

  public :: RANDOM_setup
  public :: RANDOM_restart_read
  public :: RANDOM_restart_write
  public :: RANDOM_uniform
  public :: RANDOM_normal
  public :: RANDOM_finalize

  interface RANDOM_uniform
     module procedure RANDOM_uniform_3D_SP
     module procedure RANDOM_uniform_3D_DP
     module procedure RANDOM_uniform_2D_SP
     module procedure RANDOM_uniform_2D_DP
     module procedure RANDOM_uniform_1D_SP
     module procedure RANDOM_uniform_1D_DP
     module procedure RANDOM_uniform_1D_DP_threadsafe
     module procedure RANDOM_uniform_1D_SP_threadsafe
  end interface RANDOM_uniform

  interface RANDOM_normal
     module procedure RANDOM_normal_3D_SP
     module procedure RANDOM_normal_3D_DP
     module procedure RANDOM_normal_2D_SP
     module procedure RANDOM_normal_2D_DP
     module procedure RANDOM_normal_1D_SP
     module procedure RANDOM_normal_1D_DP
     module procedure RANDOM_normal_1D_DP_threadsafe
     module procedure RANDOM_normal_1D_SP_threadsafe
  end interface RANDOM_normal

  private :: RANDOM_set_seed
  private :: random_write_zarr
  private :: random_read_zarr
  private :: RANDOM_uniform_SP_private
  private :: RANDOM_uniform_DP_private
  private :: RANDOM_normal_SP_private
  private :: RANDOM_normal_DP_private

  type :: rand
     character, pointer :: dsfmt(:)
     character, pointer :: sfmt(:)
  end type rand

  integer, public  :: MINSIZE_RANDOM_DP
  integer, public  :: MINSIZE_RANDOM_SP

  type(rand), private, save, allocatable :: rng(:)       ! random number generator

  logical, private      :: RANDOM_FIX = .false.
  character(len=H_LONG), private :: RANDOM_IN_BASENAME = '' ! name of randon number
  character(len=H_LONG), private :: RANDOM_OUT_BASENAME = '' ! name of randon number

  integer, private :: minsize_dsfmt ! minimum array size for dsfmt
  integer, private :: minsize_sfmt  ! minimum array size for sfmt
  integer, private :: size_dsfmt ! object size of dsfmt
  integer, private :: size_sfmt  ! object size of sfmt

  integer, private, save :: nt

contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine RANDOM_setup
    use scale_prc, only: &
       PRC_abort
    implicit none

     character(len=H_LONG) :: basename = ''
     integer :: n
     integer :: ierr

     namelist / PARAM_RANDOM_MT / &
        RANDOM_IN_BASENAME, &
        RANDOM_OUT_BASENAME, &
        RANDOM_FIX

     LOG_NEWLINE
     LOG_INFO("RANDOM_setup",*) 'Setup'

     !--- read namelist
     rewind(IO_FID_CONF)
     read(IO_FID_CONF,nml=PARAM_RANDOM_MT,iostat=ierr)
     if( ierr < 0 ) then !--- missing
        LOG_INFO("RANDOM_setup",*) 'Not found namelist. Default used.'
     elseif( ierr > 0 ) then !--- fatal error
        LOG_ERROR("RANDOM_setup",*) 'Not appropriate names in namelist PARAM_RANDOM. Check!'
        call PRC_abort
     endif
     LOG_NML(PARAM_RANDOM_MT)

    call size_of_dsfmt_t(size_dsfmt)
    call size_of_sfmt_t(size_sfmt)

    nt=1
    !$ nt=omp_get_max_threads()
    allocate( rng(nt) )

    do n = 1, nt
       allocate( rng(n)%dsfmt(size_dsfmt) )
       allocate( rng(n)%sfmt(size_sfmt) )
    enddo

    if( RANDOM_IN_BASENAME == '' ) then
       call RANDOM_set_seed
    else
       call RANDOM_restart_read
    endif

 end subroutine RANDOM_setup

  subroutine RANDOM_finalize
    use scale_prc, only: &
       PRC_abort
    implicit none
    integer :: n

    do n = 1, nt
       deallocate( rng(n)%dsfmt )
       deallocate( rng(n)%sfmt )
    enddo

    deallocate( rng )

 end subroutine RANDOM_finalize

   subroutine RANDOM_set_seed
     use scale_prc, only: &
        PRC_myrank
     integer  :: time1(8) ! date and time information
     real(RP) :: time2    ! CPU time
     integer :: n
     integer :: seed

     if ( RANDOM_FIX ) then
        ! birthday of SCALE
        time1(1) = 2011 ! The year
        time1(2) = 12   ! The month
        time1(3) = 5    ! The day of the month
        time1(4) = 9    ! Time difference with UTC in minutes
        time1(5) = 10   ! The hour of the day
        time1(6) = 20   ! The minutes of the hour
        time1(7) = 41   ! The seconds of the minute
        time1(8) = 0    ! The milliseconds of the second
        time2    = 0.0_RP
     else
        call date_and_time(values=time1)
        call cpu_time(time2)
     endif

     nt=1
     !$ nt=omp_get_max_threads()

     do n = 1, nt
        seed = PRC_myrank * nt * 2 + n - 1 &
           + ( time1(1) - 1970 ) * 32140800 &
           + time1(2) * 2678400             &
           + time1(3) * 86400               &
           + time1(5) * 60                  &
           + time1(6) * 3600                &
           + time1(7) * 60                  &
           + time1(8)                       &
           + int(time2*1.E6_RP)

        call dsfmt_init_gen_rand( rng(n)%dsfmt, seed )
     enddo

     do n = 1, nt
        seed = PRC_myrank * nt * 2 + nt + n - 1 &
           + ( time1(1) - 1970 ) * 32140800 &
           + time1(2) * 2678400             &
           + time1(3) * 86400               &
           + time1(5) * 60                  &
           + time1(6) * 3600                &
           + time1(7) * 60                  &
           + time1(8)                       &
           + int(time2*1.E6_RP)

        call sfmt_init_gen_rand( rng(n)%sfmt, seed )
     enddo

    n = 1
    call dsfmt_get_min_array_size(minsize_dsfmt)
    call sfmt_get_min_array_size32(rng(n)%sfmt, minsize_sfmt)
    minsize_random_dp = minsize_dsfmt
    minsize_random_sp = minsize_sfmt

   end subroutine RANDOM_set_seed

   subroutine RANDOM_restart_read
     use scale_prc, only: &
        PRC_myrank
     use scale_file_cartesC, only: &
        FILE_CARTESC_input_zarr
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y, &
         PRC_NUM_Z, &
         PRC_2Drank
     character(len=H_LONG) :: basename
     integer :: fid
     integer :: n
     character, allocatable, target :: buf(:)
     logical :: restored
     character(len=19) :: timelabel
     integer :: rankx, ranky, rank

     !rankx = PRC_2Drank(PRC_myrank,1)
     !ranky = PRC_2Drank(PRC_myrank,2)
     !if( rankx>=PRC_NUM_X/2 .or. ranky>=PRC_NUM_Y/2 ) then
     !   call RANDOM_set_seed
     !   return
     !endif
     !rankx = PRC_2Drank(PRC_myrank,1)
     !if( rankx>=PRC_NUM_X/2 ) then
     !   rankx = rankx - PRC_NUM_X/2
     !endif
     !ranky = PRC_2Drank(PRC_myrank,2)
     !if( ranky>=PRC_NUM_Y/2 ) then
     !   ranky = ranky - PRC_NUM_Y/2
     !endif
     !rank = PRC_2Drank(PRC_myrank,3) + rankx*PRC_NUM_Z + ranky*PRC_NUM_Z*PRC_NUM_X

     call IO_get_fname( basename, trim(RANDOM_IN_BASENAME), rank=PRC_myrank )
     if( FILE_CARTESC_input_zarr( RANDOM_IN_BASENAME, basename ) ) then
        allocate( buf((size_dsfmt+size_sfmt)*nt) )
        call random_read_zarr( RANDOM_IN_BASENAME, buf, restored )
        if( .not. restored ) then
           call RANDOM_set_seed
           return
        endif
        do n = 1, nt
           rng(n)%dsfmt(1:size_dsfmt) = buf(size_dsfmt*(n-1)+1:size_dsfmt*n)
        enddo
        do n = 1, nt
           rng(n)%sfmt(1:size_sfmt) = buf(size_dsfmt*nt+size_sfmt*(n-1)+1:size_dsfmt*nt+size_sfmt*n)
        enddo
        deallocate( buf )
        n = 1
        call dsfmt_get_min_array_size(minsize_dsfmt)
        call sfmt_get_min_array_size32(rng(n)%sfmt, minsize_sfmt)
        minsize_random_dp = minsize_dsfmt
        minsize_random_sp = minsize_sfmt
        return
     endif

     call IO_get_fname( &
        basename, &
        trim(RANDOM_IN_BASENAME),  &
        rank=PRC_myrank )

      do n = 1, nt
         call dsfmt_init_gen_rand( rng(n)%dsfmt, n )
      enddo
      do n = 1, nt
         call sfmt_init_gen_rand( rng(n)%sfmt, n )
      enddo

      allocate( buf((size_dsfmt+size_sfmt)*nt) )

      fid = IO_get_available_fid()

      open(fid, file = basename, &
         form   = 'unformatted', &
         access = 'direct',      &
         status = 'old',     &
         recl   = (size_dsfmt+size_sfmt)*nt)

      read(fid,rec=1) buf(1:(size_dsfmt+size_sfmt)*nt)
      close(fid)

      do n = 1, nt
         rng(n)%dsfmt(1:size_dsfmt) = buf(size_dsfmt*(n-1)+1:size_dsfmt*n)
      enddo
      do n = 1, nt
         rng(n)%sfmt(1:size_sfmt) = buf(size_dsfmt*nt+size_sfmt*(n-1)+1:size_dsfmt*nt+size_sfmt*n)
      enddo

      deallocate( buf )

      n = 1
      call dsfmt_get_min_array_size(minsize_dsfmt)
      call sfmt_get_min_array_size32(rng(n)%sfmt, minsize_sfmt)
      minsize_random_dp = minsize_dsfmt
      minsize_random_sp = minsize_sfmt

   end subroutine RANDOM_restart_read

   subroutine RANDOM_restart_write
     use scale_prc, only: &
        PRC_myrank
      use scale_file_cartesC, only: &
         FILE_CARTESC_zarr
      use scale_time, only: &
         TIME_gettimelabel
      character(len=H_LONG) :: basename
      integer :: fid
      integer :: n
      character, allocatable, target :: buf(:)
      character(len=19) :: timelabel

      call TIME_gettimelabel(timelabel)
     call IO_get_fname( &
        basename, &
        trim(RANDOM_OUT_BASENAME) // "_" // trim(timelabel),  &
        rank=PRC_myrank )

      allocate( buf((size_dsfmt+size_sfmt)*nt) )

      do n = 1, nt
         buf(size_dsfmt*(n-1)+1:size_dsfmt*n) = rng(n)%dsfmt(1:size_dsfmt)
      enddo
      do n = 1, nt
         buf(size_dsfmt*nt+size_sfmt*(n-1)+1:size_dsfmt*nt+size_sfmt*n) = rng(n)%sfmt(1:size_sfmt)
      enddo

      if( FILE_CARTESC_zarr() ) then
         call random_write_zarr( trim(RANDOM_OUT_BASENAME) // "_" // trim(timelabel), buf )
      else
         fid = IO_get_available_fid()
         open(fid, file = basename, &
            form   = 'unformatted', &
            access = 'direct',      &
            status = 'replace',     &
            recl   = (size_dsfmt+size_sfmt)*nt)
         write(fid,rec=1) buf(1:(size_dsfmt+size_sfmt)*nt)
         close(fid)
      endif

      deallocate( buf )

   end subroutine RANDOM_restart_write

   !-----------------------------------------------------------------------------
   !> the states of the generators of all processes in one Zarr store (FILE_CARTESC_FORMAT = 'ZARR'):
   !> the array state (byte, process) and the number of threads of each process (attribute threads)
   subroutine random_write_zarr( basename, buf )
      use iso_c_binding, only: &
         c_loc
      use mpi
      use scale_prc, only: &
         PRC_abort,  &
         PRC_myrank, &
         PRC_nprocs, &
         PRC_LOCAL_COMM_WORLD
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y
      use scale_file_h, only: &
         FILE_INTEGER1
      use scale_file, only: &
         FILE_create,         &
         FILE_close,          &
         FILE_set_attribute,  &
         FILE_set_zarr_chunk, &
         FILE_zarr_def_dim,   &
         FILE_zarr_def_var,   &
         FILE_zarr_write
      character(len=*), intent(in) :: basename
      character, intent(in), target, contiguous :: buf(:)
      integer :: zfid, vid, ntmin, ntmax, ierr
      logical :: existed

      ! one state length for all processes
      call MPI_Allreduce( nt, ntmin, 1, MPI_INTEGER, MPI_MIN, PRC_LOCAL_COMM_WORLD, ierr )
      call MPI_Allreduce( nt, ntmax, 1, MPI_INTEGER, MPI_MAX, PRC_LOCAL_COMM_WORLD, ierr )
      if( ntmin /= ntmax ) then
         LOG_ERROR("random_write_zarr",*) 'the random numbers in a Zarr store need the same OpenMP threads ', &
                                          'on all processes: ', ntmin, ntmax
         call PRC_abort
      endif

      call FILE_create( basename, 'SDM random numbers', H_SOURCE, H_INSTITUTE, zfid, existed, &
                        aggregate=.true., zarr=.true. )
      call FILE_set_attribute( zfid, 'global', 'threads', (/nt/) )
      call FILE_set_attribute( zfid, 'global', 'scale_cartesC_prc_num_x', (/PRC_NUM_X/) )
      call FILE_set_attribute( zfid, 'global', 'scale_cartesC_prc_num_y', (/PRC_NUM_Y/) )
      call FILE_set_zarr_chunk( 'process', 1 )
      call FILE_zarr_def_dim( zfid, 'byte', size(buf) )
      call FILE_zarr_def_dim( zfid, 'process', PRC_nprocs )
      call FILE_zarr_def_var( zfid, 'state', FILE_INTEGER1, (/ 'byte   ', 'process' /), 0.0_DP, 0.0_DP, .false., vid )
      if( FILE_zarr_write( zfid, vid, c_loc(buf), 0, 0.0_DP, 0.0_DP, (/ 1, PRC_myrank+1 /), (/ size(buf), 1 /), 0 ) /= 0 ) then
         LOG_ERROR("random_write_zarr",*) 'failed to write the random numbers to ', trim(basename), '.zarr'
         call PRC_abort
      endif
      call FILE_close( zfid )

   end subroutine random_write_zarr

   !> the state of this process from a Zarr store; with other processes or threads, restored is
   !> .false. and the generators start from the seed
   subroutine random_read_zarr( basename, buf, restored )
      use iso_c_binding, only: &
         c_loc
      use scale_prc, only: &
         PRC_abort,  &
         PRC_myrank, &
         PRC_nprocs
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y
      use scale_file_h, only: &
         FILE_INTEGER1
      use scale_file, only: &
         FILE_open,          &
         FILE_close,         &
         FILE_get_attribute, &
         FILE_zarr_inq_var,  &
         FILE_zarr_read
      character(len=*), intent(in) :: basename
      character, intent(out), target, contiguous :: buf(:)
      logical, intent(out) :: restored
      integer :: zfid, dtype, nd, shp(2), threads(1), npx(1), npy(1)
      logical :: found

      call FILE_open( basename, zfid, zarr=.true. )
      call FILE_get_attribute( zfid, 'global', 'threads', threads )
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_prc_num_x', npx )
      call FILE_get_attribute( zfid, 'global', 'scale_cartesC_prc_num_y', npy )
      call FILE_zarr_inq_var( zfid, 'state', dtype, nd, shp, found )
      if( .not. found .or. dtype /= FILE_INTEGER1 .or. nd /= 2 ) then
         LOG_ERROR("random_read_zarr",*) trim(basename), '.zarr: no array state (byte, process) of bytes (an incomplete store?)'
         call PRC_abort
      endif
      ! another process grid or other threads: the generators start from the seed
      restored = shp(2) == PRC_nprocs .and. threads(1) == nt .and. npx(1) == PRC_NUM_X .and. npy(1) == PRC_NUM_Y
      if( restored .and. shp(1) /= size(buf) ) then
         LOG_ERROR("random_read_zarr",*) trim(basename), '.zarr: states of ', shp(1), ' bytes, this run ', size(buf)
         call PRC_abort
      endif
      if( restored ) then
         call FILE_zarr_read( zfid, 'state', c_loc(buf), 0, (/ 1, PRC_myrank+1 /), (/ size(buf), 1 /) )
         LOG_INFO("random_read_zarr",*) 'random numbers restored from ', trim(basename), '.zarr'
      else
         LOG_INFO("random_read_zarr",'(1x,4A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'random numbers of ', trim(basename), &
            '.zarr not restored (', 'processes ', npx(1), ' x ', npy(1), ', threads ', threads(1), '; this run ', &
            PRC_NUM_X, ' x ', PRC_NUM_Y, ', ', nt, '): the generators start from the seed'
      endif
      call FILE_close( zfid )

   end subroutine random_read_zarr

   subroutine RANDOM_uniform_3D_SP(rand)
      real(SP), intent(out) :: rand(:,:,:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_SP_private(n,rand)

   end subroutine RANDOM_uniform_3D_SP

   subroutine RANDOM_uniform_3D_DP(rand)
      real(DP), intent(out) :: rand(:,:,:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_DP_private(n,rand)

   end subroutine RANDOM_uniform_3D_DP

   subroutine RANDOM_uniform_2D_SP(rand)
      real(SP), intent(out) :: rand(:,:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_SP_private(n,rand)

   end subroutine RANDOM_uniform_2D_SP

   subroutine RANDOM_uniform_2D_DP(rand)
      real(DP), intent(out) :: rand(:,:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_DP_private(n,rand)

   end subroutine RANDOM_uniform_2D_DP

   subroutine RANDOM_uniform_1D_SP(rand)
      real(SP), intent(out) :: rand(:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_SP_private(n,rand)

   end subroutine RANDOM_uniform_1D_SP

   subroutine RANDOM_uniform_1D_DP(rand)
      real(DP), intent(out) :: rand(:)
      integer :: n

      n = size(rand)
      call RANDOM_uniform_DP_private(n,rand)

   end subroutine RANDOM_uniform_1D_DP

   subroutine RANDOM_uniform_SP_private(nn,rand)
      integer, intent(in) :: nn
      real(SP), intent(out) :: rand(nn)
      real(SP), allocatable :: work(:)
      integer :: size
      integer :: t

      if( nn >= minsize_sfmt .and. mod(nn,4) == 0 ) then
         ! nn should be multiple of 4 and larger than or equal to minsize_sfmt
         t = 1
         call sfmt_fill_array_close_open(rng(t)%sfmt, rand(1:nn), nn)
      else
         size = max( ceiling(nn/4.0)*4, minsize_sfmt )
         allocate( work( size ) )
         t = 1
         call sfmt_fill_array_close_open(rng(t)%sfmt, work(1:size), size)
         rand(1:nn) = work(1:nn)
         deallocate( work )
      endif

   end subroutine RANDOM_uniform_SP_private

   subroutine RANDOM_uniform_DP_private(nn,rand)
      integer, intent(in) :: nn
      real(DP), intent(out) :: rand(nn)
      real(DP), allocatable :: work(:)
      integer :: size
      integer :: t

      if( nn >= minsize_dsfmt .and. mod(nn,2) == 0 ) then
         ! nn should be multiple of 2 and larger than or equal to minsize_dsfmt
         t = 1
         call dsfmt_fill_array_close_open(rng(t)%dsfmt, rand(1:nn), nn)
      else
         size = max( ceiling(nn/2.0)*2, minsize_dsfmt )
         allocate( work( size ) )
         t = 1
         call dsfmt_fill_array_close_open(rng(t)%dsfmt, rand(1:size), size)
         rand(1:nn) = work(1:nn)
         deallocate( work )
      endif

   end subroutine RANDOM_uniform_DP_private

   subroutine RANDOM_uniform_1D_DP_threadsafe(rand,it)
      real(DP), intent(out) :: rand(:)
      integer, intent(in) :: it
      integer :: nn

      nn = size(rand,1)
      ! nn should be multiple of 2 and larger than or equal to minsize_dsfmt
      call dsfmt_fill_array_close_open(rng(it)%dsfmt, rand(1:nn), nn)

   end subroutine RANDOM_uniform_1D_DP_threadsafe

   subroutine RANDOM_uniform_1D_SP_threadsafe(rand,it)
      real(SP), intent(out) :: rand(:)
      integer, intent(in) :: it
      integer :: nn

      nn = size(rand,1)
      ! nn should be multiple of 4 and larger than or equal to minsize_sfmt
      call sfmt_fill_array_close_open(rng(it)%sfmt, rand(1:nn), nn)

   end subroutine RANDOM_uniform_1D_SP_threadsafe

   subroutine RANDOM_normal_3D_SP(rand)
      real(SP), intent(out) :: rand(:,:,:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_SP_private(n,rand)

   end subroutine RANDOM_normal_3D_SP

   subroutine RANDOM_normal_3D_DP(rand)
      real(DP), intent(out) :: rand(:,:,:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_DP_private(n,rand)

   end subroutine RANDOM_normal_3D_DP

   subroutine RANDOM_normal_2D_SP(rand)
      real(SP), intent(out) :: rand(:,:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_SP_private(n,rand)

   end subroutine RANDOM_normal_2D_SP

   subroutine RANDOM_normal_2D_DP(rand)
      real(DP), intent(out) :: rand(:,:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_DP_private(n,rand)

   end subroutine RANDOM_normal_2D_DP

   subroutine RANDOM_normal_1D_SP(rand)
      real(SP), intent(out) :: rand(:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_SP_private(n,rand)

   end subroutine RANDOM_normal_1D_SP

   subroutine RANDOM_normal_1D_DP(rand)
      real(DP), intent(out) :: rand(:)
      integer :: n

      n = size(rand)
      call RANDOM_normal_DP_private(n,rand)

   end subroutine RANDOM_normal_1D_DP

  subroutine RANDOM_normal_DP_private( nn, var )
    use scale_const, only: &
       PI => CONST_PI
    implicit none
    integer, intent(in) :: nn
    real(DP), intent(out) :: var(nn)

    real(DP) :: rand(nn)
    real(DP) :: fact
    real(DP) :: theta
    integer :: i
    !---------------------------------------------------------------------------

    call RANDOM_uniform_DP_private(nn,rand)

    !$omp parallel do &
    !$omp private(fact,theta)
    do i = 1, nn/2
       fact = sqrt(-2.0_RP * log( 1.0_RP - rand(i*2-1) ) ) ! 0 <= rand < 1
       theta = 2.0_RP * PI * rand(i*2)
       var(i*2-1) = fact * cos(theta)
       var(i*2  ) = fact * sin(theta)
    end do

    return
 end subroutine RANDOM_normal_DP_private

  subroutine RANDOM_normal_SP_private( nn, var )
    use scale_const, only: &
       PI => CONST_PI
    implicit none
    integer, intent(in) :: nn
    real(SP), intent(out) :: var(nn)

    real(SP) :: rand(nn)
    real(SP) :: fact
    real(SP) :: theta
    integer :: i
    !---------------------------------------------------------------------------

    call RANDOM_uniform_SP_private(nn,rand)

    !$omp parallel do &
    !$omp private(fact,theta)
    do i = 1, nn/2
       fact = sqrt(-2.0_RP * log( 1.0_RP - rand(i*2-1) ) ) ! 0 <= rand < 1
       theta = 2.0_RP * PI * rand(i*2)
       var(i*2-1) = fact * cos(theta)
       var(i*2  ) = fact * sin(theta)
    end do

    return
 end subroutine RANDOM_normal_SP_private

!OCL SERIAL
  subroutine RANDOM_normal_1D_DP_threadsafe( var, it )
    use scale_const, only: &
       PI => CONST_PI
    implicit none
    real(DP), intent(out) :: var(:)
    integer, intent(in) :: it
    integer :: nn
    real(DP) :: rand(size(var))
    real(DP) :: fact
    real(DP) :: theta
    integer :: i
    !---------------------------------------------------------------------------

    nn = size(var)

    call RANDOM_uniform_1D_DP_threadsafe(rand, it)

    do i = 1, nn/2
       fact = sqrt(-2.0_RP * log( 1.0_RP - rand(i*2-1) ) ) ! 0 <= rand < 1
       theta = 2.0_RP * PI * rand(i*2)
       var(i*2-1) = fact * cos(theta)
       var(i*2  ) = fact * sin(theta)
    end do

    return
 end subroutine RANDOM_normal_1D_DP_threadsafe

!OCL SERIAL
  subroutine RANDOM_normal_1D_SP_threadsafe( var, it )
    use scale_const, only: &
       PI => CONST_PI
    implicit none
    real(SP), intent(out) :: var(:)
    integer, intent(in) :: it
    integer :: nn
    real(SP) :: rand(size(var))
    real(SP) :: fact
    real(SP) :: theta
    integer :: i
    !---------------------------------------------------------------------------

    nn = size(var)

    call RANDOM_uniform_1D_SP_threadsafe(rand, it)

    do i = 1, nn/2
       fact = sqrt(-2.0_RP * log( 1.0_RP - rand(i*2-1) ) ) ! 0 <= rand < 1
       theta = 2.0_RP * PI * rand(i*2)
       var(i*2-1) = fact * cos(theta)
       var(i*2  ) = fact * sin(theta)
    end do

    return
 end subroutine RANDOM_normal_1D_SP_threadsafe

end module m_sdm_random_mt
