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
      use scale_prc_cartesC, only: &
         PRC_NUM_X, &
         PRC_NUM_Y, &
         PRC_NUM_Z, &
         PRC_2Drank
     character(len=H_LONG) :: basename
     integer :: fid
     integer :: n
     character, allocatable :: buf(:)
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
      use scale_time, only: &
         TIME_gettimelabel
      character(len=H_LONG) :: basename
      integer :: fid
      integer :: n
      character, allocatable :: buf(:)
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

      fid = IO_get_available_fid()

      open(fid, file = basename, &
         form   = 'unformatted', &
         access = 'direct',      &
         status = 'replace',     &
         recl   = (size_dsfmt+size_sfmt)*nt)

      write(fid,rec=1) buf(1:(size_dsfmt+size_sfmt)*nt)
      close(fid)

      deallocate( buf )

   end subroutine RANDOM_restart_write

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
