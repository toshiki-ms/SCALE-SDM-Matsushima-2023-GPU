#include "scalelib.h"
#include "scale_openmp.h"
module m_sdm_boundary
   use, intrinsic :: ieee_arithmetic
   !$ use omp_lib
   use mpi
   use scale_precision
   use scale_io
   use scale_prof

   implicit none
   !private
   public

   public :: sdm_boundary_setup, sdm_boundary, sdm_boundary_finalize

   public :: PARTICLE_TYPE_regist
   public :: PARTICLE_TYPE_finalize
   public :: PARTICLE_ATTRIBUTE_regist
   public :: PARTICLE_ATTRIBUTE_endreg

   public :: COMM_particle_setup
   public :: COMM_particle_packed_list
   public :: COMM_particle_pack
   public :: COMM_particle_accepted_list
   public :: COMM_particle_unpack
   public :: COMM_particle_query_num
   public :: COMM_particle

   interface COMM_particle_packed_list_dim
      module procedure COMM_particle_packed_list_dim_rsp
      module procedure COMM_particle_packed_list_dim_rdp
      module procedure COMM_particle_packed_list_dim_i2
      module procedure COMM_particle_packed_list_dim_isp
      module procedure COMM_particle_packed_list_dim_idp
   end interface COMM_particle_packed_list_dim

   interface COMM_particle_packed_list
      module procedure COMM_particle_packed_list_rsp
      module procedure COMM_particle_packed_list_rdp
      module procedure COMM_particle_packed_list_i2
      module procedure COMM_particle_packed_list_isp
      module procedure COMM_particle_packed_list_idp
   end interface COMM_particle_packed_list

   interface COMM_particle_accepted_list
      module procedure COMM_particle_accepted_list_rsp
      module procedure COMM_particle_accepted_list_rdp
      module procedure COMM_particle_accepted_list_i2
      module procedure COMM_particle_accepted_list_isp
      module procedure COMM_particle_accepted_list_idp
   end interface COMM_particle_accepted_list

   interface COMM_particle_pack
      module procedure COMM_particle_pack_rsp
      module procedure COMM_particle_pack_rdp
      module procedure COMM_particle_pack_i2
      module procedure COMM_particle_pack_isp
      module procedure COMM_particle_pack_idp
      module procedure COMM_particle_pack_offset_rsp
      module procedure COMM_particle_pack_offset_rdp
      module procedure COMM_particle_pack_offset_i2
      module procedure COMM_particle_pack_offset_isp
      module procedure COMM_particle_pack_offset_idp
   end interface COMM_particle_pack

   interface COMM_particle_unpack
      module procedure COMM_particle_unpack_rsp
      module procedure COMM_particle_unpack_rdp
      module procedure COMM_particle_unpack_i2
      module procedure COMM_particle_unpack_isp
      module procedure COMM_particle_unpack_idp
      module procedure COMM_particle_unpack_offset_rsp
      module procedure COMM_particle_unpack_offset_rdp
      module procedure COMM_particle_unpack_offset_i2
      module procedure COMM_particle_unpack_offset_isp
      module procedure COMM_particle_unpack_offset_idp
   end interface COMM_particle_unpack

   interface sdm_upper_boundary
      module procedure sdm_upper_boundary_rp
      module procedure sdm_upper_boundary_qpos
   end interface sdm_upper_boundary

   interface sdm_lower_boundary
      module procedure sdm_lower_boundary_rp
      module procedure sdm_lower_boundary_qpos
   end interface sdm_lower_boundary

   interface sdm_boundary
      module procedure sdm_boundary_rp
      module procedure sdm_boundary_qpos
   end interface sdm_boundary

   integer :: COMM_world

   integer,save :: pid_= 0

   integer,parameter :: nattr_max = 20
   integer,parameter :: particle_max = 5

   integer,save :: nt
   integer :: nreq_max = 20

   type particle_info
      integer :: pid
      character(len=H_LONG)  :: name
      !character(len=H_SHORT) :: type

      !integer :: attr_id(nattr_max)

      integer :: buffer_size

      ! number of variables
      integer :: nov_rdp = 0
      integer :: nov_rsp = 0
      integer :: nov_i2  = 0
      integer :: nov_isp = 0
      integer :: nov_idp = 0
      ! number of buffers
      integer :: nob_rdp = 0
      integer :: nob_rsp = 0
      integer :: nob_i2  = 0
      integer :: nob_isp = 0
      integer :: nob_idp = 0
      real(DP),    allocatable :: RBUF_rdp(:,:,:)
      real(DP),    allocatable :: SBUF_rdp(:,:,:)
      real(SP),    allocatable :: RBUF_rsp(:,:,:)
      real(SP),    allocatable :: SBUF_rsp(:,:,:)
      integer(2),  allocatable :: RBUF_i2(:,:,:)
      integer(2),  allocatable :: SBUF_i2(:,:,:)
      integer(SP), allocatable :: RBUF_isp(:,:,:)
      integer(SP), allocatable :: SBUF_isp(:,:,:)
      integer(DP), allocatable :: RBUF_idp(:,:,:)
      integer(DP), allocatable :: SBUF_idp(:,:,:)

      integer :: nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz
      integer :: max_id=nattr_max
      logical :: comm_split
   end type particle_info

   type(particle_info) :: particle(particle_max)

   integer, save :: tag

   integer :: I_SD_POS(3) = (/-1,-1,-1/)
   integer :: I_SD_ZK   = -1
   integer :: I_SD_XI   = -1
   integer :: I_SD_YJ   = -1
   integer :: I_SD_MULT = -1
   integer :: I_SD_RADI = -1
   integer, allocatable :: I_SD_AERO(:)
   integer :: I_SD_ID    = -1
   integer :: I_SD_IRANK = -1
   integer :: I_SD_PRANK = -1

   integer :: DO_COMM_pos(3)
   integer :: DO_COMM_mult
   integer :: DO_COMM_rad
   integer, allocatable :: DO_COMM_aero(:)
   integer :: DO_COMM_id
   integer :: DO_COMM_irank
   integer :: DO_COMM_prank
   integer :: nloop
   integer, allocatable :: nocv(:,:)

contains

   subroutine PARTICLE_TYPE_regist(pid,name,comm_split,max_id)
      integer, intent(out) :: pid
      character(len=*), intent(in) :: name
      !character(len=*), intent(in) :: type
      logical, intent(in) :: comm_split
      integer, intent(in), optional :: max_id

      pid_ = pid_ + 1
      pid = pid_

      particle(pid)%name = name
      !particle(pid)%type = type
      if( present(max_id) ) particle(pid)%max_id = max_id
      particle(pid)%comm_split = comm_split

   end subroutine PARTICLE_TYPE_regist

   subroutine PARTICLE_ATTRIBUTE_regist(pid,datatype,aid,loop_id )
      integer, intent(in) :: pid
      character(len=*), intent(in) :: datatype
      integer, intent(out) :: aid
      integer, intent(out) :: loop_id
      integer :: max_id

      max_id = particle(pid)%max_id

      if( datatype == "REAL" ) then

         if( RP==SP ) then
            particle(pid)%nov_rsp = particle(pid)%nov_rsp + 1
            particle(pid)%nob_rsp = particle(pid)%nob_rsp + 1
            particle(pid)%nob_rsp = min( particle(pid)%nob_rsp, max_id )
            if( particle(pid)%comm_split ) then
               loop_id = particle(pid)%nov_rsp
            else
               loop_id = 1
            endif
            aid = particle(pid)%nov_rsp + nattr_max*0
         elseif( RP==DP ) then
            particle(pid)%nov_rdp = particle(pid)%nov_rdp + 1
            particle(pid)%nob_rdp = particle(pid)%nob_rdp + 1
            particle(pid)%nob_rdp = min( particle(pid)%nob_rdp, max_id )
            if( particle(pid)%comm_split ) then
               loop_id = particle(pid)%nov_rdp
            else
               loop_id = 1
            endif
            aid = particle(pid)%nov_rdp + nattr_max*1
         endif

      elseif( datatype == "REAL4" ) then

         particle(pid)%nov_rsp = particle(pid)%nov_rsp + 1
         particle(pid)%nob_rsp = particle(pid)%nob_rsp + 1
         particle(pid)%nob_rsp = min( particle(pid)%nob_rsp, max_id )
         if( particle(pid)%comm_split ) then
            loop_id = particle(pid)%nov_rsp
         else
            loop_id = 1
         endif
         aid = particle(pid)%nov_rsp + nattr_max*0

      elseif( datatype == "REAL8" ) then

         particle(pid)%nov_rdp = particle(pid)%nov_rdp + 1
         particle(pid)%nob_rdp = particle(pid)%nob_rdp + 1
         particle(pid)%nob_rdp = min( particle(pid)%nob_rdp, max_id )
         if( particle(pid)%comm_split ) then
            loop_id = particle(pid)%nov_rdp
         else
            loop_id = 1
         endif
         aid = particle(pid)%nov_rdp + nattr_max*1

      elseif( datatype == "INT2" ) then

         particle(pid)%nov_i2 = particle(pid)%nov_i2 + 1
         particle(pid)%nob_i2 = particle(pid)%nob_i2 + 1
         particle(pid)%nob_i2 = min( particle(pid)%nob_i2, max_id )
         if( particle(pid)%comm_split ) then
            loop_id = particle(pid)%nov_i2
         else
            loop_id = 1
         endif
         aid = particle(pid)%nov_i2 + nattr_max*2

      elseif( datatype == "INT4" ) then

         particle(pid)%nov_isp = particle(pid)%nov_isp + 1
         particle(pid)%nob_isp = particle(pid)%nob_isp + 1
         particle(pid)%nob_isp = min( particle(pid)%nob_isp, max_id )
         if( particle(pid)%comm_split ) then
            loop_id = particle(pid)%nov_isp
         else
            loop_id = 1
         endif
         aid = particle(pid)%nov_isp + nattr_max*3

      elseif( datatype == "INT8" ) then

         particle(pid)%nov_idp = particle(pid)%nov_idp + 1
         particle(pid)%nob_idp = particle(pid)%nob_idp + 1
         particle(pid)%nob_idp = min( particle(pid)%nob_idp, max_id )
         if( particle(pid)%comm_split ) then
            loop_id = particle(pid)%nov_idp
         else
            loop_id = 1
         endif
         aid = particle(pid)%nov_idp + nattr_max*4

      endif

   end subroutine PARTICLE_ATTRIBUTE_regist

   subroutine PARTICLE_ATTRIBUTE_endreg(pid, buffer_size, nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz )
      integer, intent(in) :: pid
      integer, intent(in) :: buffer_size
      integer :: nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz

      particle(pid)%nbz_bx = nbz_bx
      particle(pid)%nby_bx = nby_bx

      particle(pid)%nbz_by = nbz_by
      particle(pid)%nbx_by = nbx_by

      particle(pid)%nbx_bz = nbx_bz
      particle(pid)%nby_bz = nby_bz

      if( particle(pid)%nob_rdp > 0 ) then
         allocate( particle(pid)%RBUF_rdp(particle(pid)%nob_rdp, buffer_size, 2) )
         allocate( particle(pid)%SBUF_rdp(particle(pid)%nob_rdp, buffer_size, 2) )
      endif

      if( particle(pid)%nob_rsp > 0 ) then
         allocate( particle(pid)%RBUF_rsp(particle(pid)%nob_rsp, buffer_size, 2) )
         allocate( particle(pid)%SBUF_rsp(particle(pid)%nob_rsp, buffer_size, 2) )
      endif

      if( particle(pid)%nob_i2 > 0 ) then
         allocate( particle(pid)%RBUF_i2(particle(pid)%nob_i2, buffer_size, 2) )
         allocate( particle(pid)%SBUF_i2(particle(pid)%nob_i2, buffer_size, 2) )
      endif

      if( particle(pid)%nob_isp > 0 ) then
         allocate( particle(pid)%RBUF_isp(particle(pid)%nob_isp, buffer_size, 2) )
         allocate( particle(pid)%SBUF_isp(particle(pid)%nob_isp, buffer_size, 2) )
      endif

      if( particle(pid)%nob_idp > 0 ) then
         allocate( particle(pid)%RBUF_idp(particle(pid)%nob_idp, buffer_size, 2) )
         allocate( particle(pid)%SBUF_idp(particle(pid)%nob_idp, buffer_size, 2) )
      endif

      particle(pid)%buffer_size = buffer_size

   end subroutine PARTICLE_ATTRIBUTE_endreg

   subroutine PARTICLE_TYPE_finalize(pid)
      integer, intent(in) :: pid

      tag = 0

      if( particle(pid)%nob_rdp > 0 ) then
         deallocate( particle(pid)%RBUF_rdp )
         deallocate( particle(pid)%SBUF_rdp )
      endif

      if( particle(pid)%nob_rsp > 0 ) then
         deallocate( particle(pid)%RBUF_rsp )
         deallocate( particle(pid)%SBUF_rsp )
      endif

      if( particle(pid)%nob_i2 > 0 ) then
         deallocate( particle(pid)%RBUF_i2 )
         deallocate( particle(pid)%SBUF_i2 )
      endif

      if( particle(pid)%nob_isp > 0 ) then
         deallocate( particle(pid)%RBUF_isp )
         deallocate( particle(pid)%SBUF_isp )
      endif

      if( particle(pid)%nob_idp > 0 ) then
         deallocate( particle(pid)%RBUF_idp )
         deallocate( particle(pid)%SBUF_idp )
      endif

      particle(pid)%nov_rdp = 0
      particle(pid)%nov_rsp = 0
      particle(pid)%nov_i2 = 0
      particle(pid)%nov_isp = 0
      particle(pid)%nov_idp = 0

      particle(pid)%nob_rdp = 0
      particle(pid)%nob_rsp = 0
      particle(pid)%nob_i2 = 0
      particle(pid)%nob_isp = 0
      particle(pid)%nob_idp = 0

   end subroutine PARTICLE_TYPE_finalize

   subroutine COMM_particle_setup
      use scale_prc, only:  &
         PRC_LOCAL_COMM_WORLD, &
         PRC_abort, &
         PRC_nprocs
      use scale_prc_cartesC, only: &
         PRC_next => PRC_next_2Dtopology

      !--- if the lateral boundary is not periodic, PRC_next has negative value
      if( minval( PRC_next(1:8),1 ) < 0 ) then
         LOG_ERROR("COMM_particle_setup",*) 'Only periodic boundary condition is supported.'
         call PRC_abort
      else

      end if

      COMM_world = PRC_LOCAL_COMM_WORLD

      tag = 0

      nt=1
      !$ nt=omp_get_max_threads()

   end subroutine COMM_particle_setup

   subroutine COMM_particle_query_num( &
      nb, &
      twsend, tesend, &
      direction, &
      twrecv, terecv )
      use scale_prc_cartesC, only: &
         PRC_next => PRC_next_2Dtopology, &
         PRC_W, &
         PRC_E, &
         PRC_N, &
         PRC_S, &
         PRC_D, &
         PRC_U

      integer, intent(in)  :: nb
      integer, intent(in)  :: twsend(nb)
      integer, intent(in)  :: tesend(nb)
      character(len=1), intent(in) :: direction
      integer, intent(out) :: twrecv(nb)
      integer, intent(out) :: terecv(nb)
      integer :: ierr
      integer :: PRC1, PRC2

      if( direction == "X" ) then
         PRC1 = PRC_next(PRC_W)
         PRC2 = PRC_next(PRC_E)
      elseif( direction == "Y" ) then
         PRC1 = PRC_next(PRC_S)
         PRC2 = PRC_next(PRC_N)
      else
         return
         !PRC1 = PRC_next(PRC_D)
         !PRC2 = PRC_next(PRC_U)
      endif

      tag = tag + 1
      call mpi_sendrecv( twsend, nb, MPI_INTEGER, PRC1, tag, &
         terecv, nb, MPI_INTEGER, PRC2, tag, &
         COMM_WORLD, MPI_STATUS_IGNORE, ierr)

      tag = tag + 1
      call mpi_sendrecv( tesend, nb, MPI_INTEGER, PRC2, tag, &
         twrecv, nb, MPI_INTEGER, PRC1, tag, &
         COMM_WORLD, MPI_STATUS_IGNORE, ierr)

   end subroutine COMM_particle_query_num

   subroutine COMM_particle_send(pid,twsend,tesend,twrecv,terecv,twsend_offset,tesend_offset,twrecv_offset,terecv_offset,direction,nocv,req_cnt,req)
      use scale_prc_cartesC, only: &
         PRC_next => PRC_next_2Dtopology, &
         PRC_W, &
         PRC_E, &
         PRC_N, &
         PRC_S, &
         PRC_D, &
         PRC_U
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      character(len=1), intent(in) :: direction
      integer, intent(in) :: nocv(5)
      integer, intent(out) :: req_cnt
      integer, intent(inout) :: req(nreq_max)
      integer :: PRC1, PRC2
      integer :: ireq

      if( direction == "X" ) then
         PRC1 = PRC_next(PRC_W)
         PRC2 = PRC_next(PRC_E)
      elseif( direction == "Y" ) then
         PRC1 = PRC_next(PRC_S)
         PRC2 = PRC_next(PRC_N)
      else
         return
         !PRC1 = PRC_next(PRC_D)
         !PRC2 = PRC_next(PRC_U)
      endif

      req_cnt = 0

      if( nocv(1) > 0 ) then
         call comm_particle_vars_rsp( pid, twsend, tesend, twrecv, terecv, twsend_offset, tesend_offset, twrecv_offset, terecv_offset, PRC1, PRC2, ireq, req(req_cnt+1:req_cnt+4) ) ! in
         req_cnt = req_cnt + ireq
      endif
      if( nocv(2) > 0 ) then
         call comm_particle_vars_rdp( pid, twsend, tesend, twrecv, terecv, twsend_offset, tesend_offset, twrecv_offset, terecv_offset, PRC1, PRC2, ireq, req(req_cnt+1:req_cnt+4) ) ! in
         req_cnt = req_cnt + ireq
      endif
      if( nocv(3) > 0 ) then
         call comm_particle_vars_i2(  pid, twsend, tesend, twrecv, terecv, twsend_offset, tesend_offset, twrecv_offset, terecv_offset, PRC1, PRC2, ireq, req(req_cnt+1:req_cnt+4) ) ! in
         req_cnt = req_cnt + ireq
      endif
      if( nocv(4) > 0 ) then
         call comm_particle_vars_isp( pid, twsend, tesend, twrecv, terecv, twsend_offset, tesend_offset, twrecv_offset, terecv_offset, PRC1, PRC2, ireq, req(req_cnt+1:req_cnt+4) ) ! in
         req_cnt = req_cnt + ireq
      endif
      if( nocv(5) > 0 ) then
         call comm_particle_vars_idp( pid, twsend, tesend, twrecv, terecv, twsend_offset, tesend_offset, twrecv_offset, terecv_offset, PRC1, PRC2, ireq, req(req_cnt+1:req_cnt+4) ) ! in
         req_cnt = req_cnt + ireq
      endif

   end subroutine COMM_particle_send

   subroutine COMM_particle_wait(pid,req_cnt,req)
      integer, intent(in) :: pid
      integer, intent(in) :: req_cnt
      integer, intent(inout) :: req(nreq_max)
      integer :: ierr

      if( req_cnt >0 )then
         call mpi_waitall(req_cnt,req(1:req_cnt),MPI_STATUSES_IGNORE,ierr)
      endif

   end subroutine COMM_particle_wait

   subroutine comm_particle_vars_rdp( &
      pid, &
      twsend, tesend, &
      twrecv, terecv, &
      twsend_offset, tesend_offset, &
      twrecv_offset, terecv_offset, &
      PRC_W, PRC_E, &
      ireq, req )
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      integer, intent(in) :: PRC_W
      integer, intent(in) :: PRC_E
      integer, intent(out) :: ireq
      integer, intent(out) :: req(4)
      integer :: tagc, ierr

      tagc = tag
      ireq = 0

      if( terecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_rdp(1,terecv_offset,1), particle(pid)%nob_rdp*terecv, MPI_REAL8, PRC_E, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twrecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_rdp(1,twrecv_offset,2), particle(pid)%nob_rdp*twrecv, MPI_REAL8, PRC_W, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twsend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_rdp(1,twsend_offset,1), particle(pid)%nob_rdp*twsend, MPI_REAL8, PRC_W, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( tesend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_rdp(1,tesend_offset,2), particle(pid)%nob_rdp*tesend, MPI_REAL8, PRC_E, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      tag = tag + 2

      return
   end subroutine comm_particle_vars_rdp

   subroutine comm_particle_vars_rsp( &
      pid, &
      twsend, tesend, &
      twrecv, terecv, &
      twsend_offset, tesend_offset, &
      twrecv_offset, terecv_offset, &
      PRC_W, PRC_E, &
      ireq, req )
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      integer, intent(in) :: PRC_W
      integer, intent(in) :: PRC_E
      integer, intent(out) :: ireq
      integer, intent(out) :: req(4)
      integer :: tagc, ierr

      tagc = tag
      ireq = 0

      if( terecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_rsp(1,terecv_offset,1), particle(pid)%nob_rsp*terecv, MPI_REAL4, PRC_E, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twrecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_rsp(1,twrecv_offset,2), particle(pid)%nob_rsp*twrecv, MPI_REAL4, PRC_W, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twsend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_rsp(1,twsend_offset,1), particle(pid)%nob_rsp*twsend, MPI_REAL4, PRC_W, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( tesend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_rsp(1,tesend_offset,2), particle(pid)%nob_rsp*tesend, MPI_REAL4, PRC_E, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      tag = tag + 2

      return
   end subroutine comm_particle_vars_rsp

   subroutine comm_particle_vars_i2( &
      pid, &
      twsend, tesend, &
      twrecv, terecv, &
      twsend_offset, tesend_offset, &
      twrecv_offset, terecv_offset, &
      PRC_W, PRC_E, &
      ireq, req )
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      integer, intent(in) :: PRC_W
      integer, intent(in) :: PRC_E
      integer, intent(out) :: ireq
      integer, intent(out) :: req(4)
      integer :: tagc, ierr

      tagc = tag
      ireq = 0

      if( terecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_i2(1,terecv_offset,1), particle(pid)%nob_i2*terecv, MPI_INTEGER2, PRC_E, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twrecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_i2(1,twrecv_offset,2), particle(pid)%nob_i2*twrecv, MPI_INTEGER2, PRC_W, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twsend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_i2(1,twsend_offset,1), particle(pid)%nob_i2*twsend, MPI_INTEGER2, PRC_W, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( tesend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_i2(1,tesend_offset,2), particle(pid)%nob_i2*tesend, MPI_INTEGER2, PRC_E, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      tag = tag + 2

      return
   end subroutine comm_particle_vars_i2

   subroutine comm_particle_vars_isp( &
      pid, &
      twsend, tesend, &
      twrecv, terecv, &
      twsend_offset, tesend_offset, &
      twrecv_offset, terecv_offset, &
      PRC_W, PRC_E, &
      ireq, req )
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      integer, intent(in) :: PRC_W
      integer, intent(in) :: PRC_E
      integer, intent(out) :: ireq
      integer, intent(out) :: req(4)
      integer :: tagc, ierr

      tagc = tag
      ireq = 0

      if( terecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_isp(1,terecv_offset,1), particle(pid)%nob_isp*terecv, MPI_INTEGER4, PRC_E, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twrecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_isp(1,twrecv_offset,2), particle(pid)%nob_isp*twrecv, MPI_INTEGER4, PRC_W, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twsend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_isp(1,twsend_offset,1), particle(pid)%nob_isp*twsend, MPI_INTEGER4, PRC_W, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( tesend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_isp(1,tesend_offset,2), particle(pid)%nob_isp*tesend, MPI_INTEGER4, PRC_E, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      tag = tag + 2

      return
   end subroutine comm_particle_vars_isp

   subroutine comm_particle_vars_idp( &
      pid, &
      twsend, tesend, &
      twrecv, terecv, &
      twsend_offset, tesend_offset, &
      twrecv_offset, terecv_offset, &
      PRC_W, PRC_E, &
      ireq, req )
      integer, intent(in) :: pid
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(in) :: twrecv
      integer, intent(in) :: terecv
      integer, intent(in) :: twsend_offset
      integer, intent(in) :: tesend_offset
      integer, intent(in) :: twrecv_offset
      integer, intent(in) :: terecv_offset
      integer, intent(in) :: PRC_W
      integer, intent(in) :: PRC_E
      integer, intent(out) :: ireq
      integer, intent(out) :: req(4)
      integer :: tagc, ierr

      tagc = tag
      ireq = 0

      if( terecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_idp(1,terecv_offset,1), particle(pid)%nob_idp*terecv, MPI_INTEGER8, PRC_E, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twrecv > 0 ) then
         ireq = ireq + 1
         call mpi_irecv( particle(pid)%RBUF_idp(1,twrecv_offset,2), particle(pid)%nob_idp*twrecv, MPI_INTEGER8, PRC_W, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( twsend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_idp(1,twsend_offset,1), particle(pid)%nob_idp*twsend, MPI_INTEGER8, PRC_W, tagc+1, &
            COMM_WORLD, req(ireq), ierr)
      endif

      if( tesend > 0 ) then
         ireq = ireq + 1
         call mpi_isend( particle(pid)%SBUF_idp(1,tesend_offset,2), particle(pid)%nob_idp*tesend, MPI_INTEGER8, PRC_E, tagc+2, &
            COMM_WORLD, req(ireq), ierr)
      endif

      tag = tag + 2

      return
   end subroutine comm_particle_vars_idp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_dim_rsp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend )
      use m_sdm_common, only: &
         INVALID
      integer, intent(in)  :: num_of_particles
      real(SP), intent(in) :: PARTICLE_XI(num_of_particles)
      real(SP), intent(in) :: edge1, edge2
      integer, intent(out) :: twsend
      integer, intent(out) :: tesend
      integer :: ecnt
      integer :: wcnt
      integer :: m, n
      real(SP) :: i

      wcnt = 0
      ecnt = 0

      !OCL SIMD
      do n = 1, num_of_particles

         if( PARTICLE_XI(n) == INVALID ) cycle

         i = PARTICLE_XI(n)

         if( i <= edge1 ) then
            wcnt = wcnt + 1
         endif
         if( i >= edge2 ) then
            ecnt = ecnt + 1
         end if

      end do

      twsend = wcnt
      tesend = ecnt

      return
   end subroutine COMM_particle_packed_list_dim_rsp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_dim_rdp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend )
      use m_sdm_common, only: &
         INVALID
      integer, intent(in)  :: num_of_particles
      real(DP), intent(in) :: PARTICLE_XI(num_of_particles)
      real(DP), intent(in) :: edge1, edge2
      integer, intent(out) :: twsend
      integer, intent(out) :: tesend
      integer :: ecnt
      integer :: wcnt
      integer :: m, n
      real(DP) :: i

      wcnt = 0
      ecnt = 0

      !OCL SIMD
      do n = 1, num_of_particles

         if( PARTICLE_XI(n) == INVALID ) cycle

         i = PARTICLE_XI(n)

         if( i <= edge1 ) then
            wcnt = wcnt + 1
         endif
         if( i >= edge2 ) then
            ecnt = ecnt + 1
         end if

      end do

      twsend = wcnt
      tesend = ecnt

      return
   end subroutine COMM_particle_packed_list_dim_rdp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_dim_i2( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(2), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(2), intent(in) :: edge1, edge2
      integer, intent(out) :: twsend
      integer, intent(out) :: tesend
      integer(2) :: ecnt
      integer(2) :: wcnt
      integer :: n, m
      integer(2) :: i, w
      integer :: nb = 16384

      twsend = 0
      tesend = 0

      do m = 1, num_of_particles, nb

         wcnt = 0
         ecnt = 0

         !OCL SIMD
         do n = m, min(num_of_particles,m+nb-1)

            if( PARTICLE_XI(n) == INVALID ) cycle

            w = 0_2
            i = PARTICLE_XI(n)
            if( i <= edge1 ) then
               w = 1_2
            endif
            wcnt = wcnt + w

            w = 0_2
            if( i >= edge2 ) then
               w = 1_2
            endif
            ecnt = ecnt + w

         end do

         twsend = twsend + wcnt
         tesend = tesend + ecnt

      enddo

      return
   end subroutine COMM_particle_packed_list_dim_i2

   !OCL SERIAL
   subroutine COMM_particle_packed_list_dim_isp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(SP), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(SP), intent(in) :: edge1, edge2
      integer, intent(out) :: twsend
      integer, intent(out) :: tesend
      integer :: ecnt
      integer :: wcnt
      integer :: n
      integer(SP) :: i

      wcnt = 0
      ecnt = 0

      !OCL SIMD
      do n = 1, num_of_particles

         if( PARTICLE_XI(n) == INVALID ) cycle

         i = PARTICLE_XI(n)

         if( i <= edge1 ) then
            wcnt = wcnt + 1
         endif
         if( i >= edge2 ) then
            ecnt = ecnt + 1
         end if

      end do

      twsend = wcnt
      tesend = ecnt

      return
   end subroutine COMM_particle_packed_list_dim_isp
   !OCL SERIAL
   subroutine COMM_particle_packed_list_dim_idp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(DP), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(DP), intent(in) :: edge1, edge2
      integer, intent(out) :: twsend
      integer, intent(out) :: tesend
      integer :: ecnt
      integer :: wcnt
      integer :: n
      integer(DP) :: i

      wcnt = 0
      ecnt = 0

      !OCL SIMD
      do n = 1, num_of_particles

         if( PARTICLE_XI(n) == INVALID ) cycle

         i = PARTICLE_XI(n)

         if( i <= edge1 ) then
            wcnt = wcnt + 1
         endif
         if( i >= edge2 ) then
            ecnt = ecnt + 1
         end if

      end do

      twsend = wcnt
      tesend = ecnt

      return
   end subroutine COMM_particle_packed_list_dim_idp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_rsp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend, &
      ilistw, iliste )
      use m_sdm_common, only: &
         INVALID
      integer, intent(in)  :: num_of_particles
      real(SP), intent(in) :: PARTICLE_XI(num_of_particles)
      real(SP), intent(in) :: edge1, edge2
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(out) :: ilistw(twsend)
      integer, intent(out) :: iliste(tesend)
      integer :: ecnt
      integer :: wcnt
      integer :: m, n
      real(SP) :: i
      integer, parameter :: nb = 4096

      wcnt = 0
      ecnt = 0

      do m = 1, num_of_particles, nb

         if( twsend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i <= edge1 ) then
                  wcnt = wcnt + 1
                  ilistw(wcnt) = n
               end if

            end do

         endif

         if( tesend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i >= edge2 ) then
                  ecnt = ecnt + 1
                  iliste(ecnt) = n
               end if

            end do

         endif

      enddo

      return
   end subroutine COMM_particle_packed_list_rsp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_rdp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend, &
      ilistw, iliste )
      use m_sdm_common, only: &
         INVALID
      integer, intent(in)  :: num_of_particles
      real(DP), intent(in) :: PARTICLE_XI(num_of_particles)
      real(DP), intent(in) :: edge1, edge2
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(out) :: ilistw(twsend)
      integer, intent(out) :: iliste(tesend)
      integer :: ecnt
      integer :: wcnt
      integer :: m, n
      real(DP) :: i
      integer, parameter :: nb = 4096

      wcnt = 0
      ecnt = 0

      do m = 1, num_of_particles, nb

         if( twsend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i <= edge1 ) then
                  wcnt = wcnt + 1
                  ilistw(wcnt) = n
               end if

            end do

         endif

         if( tesend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i >= edge2 ) then
                  ecnt = ecnt + 1
                  iliste(ecnt) = n
               end if

            end do

         endif

      enddo

      return
   end subroutine COMM_particle_packed_list_rdp

   !OCL SERIAL
   subroutine COMM_particle_packed_list_i2( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend, &
      ilistw, iliste )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(2), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(2), intent(in) :: edge1, edge2
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(out) :: ilistw(twsend)
      integer, intent(out) :: iliste(tesend)
      integer :: ecnt
      integer :: wcnt
      integer :: n, m
      integer(2) :: i
      integer, parameter :: nb = 4096

      wcnt = 0
      ecnt = 0

      do m = 1, num_of_particles, nb

         if( twsend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i <= edge1 ) then
                  wcnt = wcnt + 1
                  ilistw(wcnt) = n
               end if

            end do

         endif

         if( tesend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i >= edge2 ) then
                  ecnt = ecnt + 1
                  iliste(ecnt) = n
               end if

            end do

         endif

      enddo

      return
   end subroutine COMM_particle_packed_list_i2

   !OCL SERIAL
   subroutine COMM_particle_packed_list_isp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend, &
      ilistw, iliste )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(SP), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(SP), intent(in) :: edge1, edge2
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(out) :: ilistw(twsend)
      integer, intent(out) :: iliste(tesend)
      integer :: ecnt
      integer :: wcnt
      integer :: n, m
      integer(SP) :: i
      integer, parameter :: nb = 4096

      wcnt = 0
      ecnt = 0

      do m = 1, num_of_particles, nb

         if( twsend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i <= edge1 ) then
                  wcnt = wcnt + 1
                  ilistw(wcnt) = n
               end if

            end do

         endif

         if( tesend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i >= edge2 ) then
                  ecnt = ecnt + 1
                  iliste(ecnt) = n
               end if

            end do

         endif

      enddo

      return
   end subroutine COMM_particle_packed_list_isp
   !OCL SERIAL
   subroutine COMM_particle_packed_list_idp( &
      num_of_particles,&
      PARTICLE_XI, &
      edge1 , edge2, &
      twsend, tesend, &
      ilistw, iliste )
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer, intent(in)  :: num_of_particles
      integer(DP), intent(in) :: PARTICLE_XI(num_of_particles)
      integer(DP), intent(in) :: edge1, edge2
      integer, intent(in) :: twsend
      integer, intent(in) :: tesend
      integer, intent(out) :: ilistw(twsend)
      integer, intent(out) :: iliste(tesend)
      integer :: ecnt
      integer :: wcnt
      integer :: n, m
      integer(DP) :: i
      integer, parameter :: nb = 4096

      wcnt = 0
      ecnt = 0

      do m = 1, num_of_particles, nb

         if( twsend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i <= edge1 ) then
                  wcnt = wcnt + 1
                  ilistw(wcnt) = n
               end if

            end do

         endif

         if( tesend > 0 ) then

            !OCL SIMD
            do n = m, min(num_of_particles,m+nb-1)

               if( PARTICLE_XI(n) == INVALID ) cycle

               i = PARTICLE_XI(n)

               if( i >= edge2 ) then
                  ecnt = ecnt + 1
                  iliste(ecnt) = n
               end if

            end do

         endif

      enddo

      return
   end subroutine COMM_particle_packed_list_idp

   !OCL SERIAL
   subroutine COMM_particle_pack_offset_rsp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      offset1, offset2, &
      missing_value, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      real(SP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      real(SP),  intent(in)    :: offset1, offset2
      real(SP), intent(in)    :: missing_value
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod(id - nattr_max*0 - 1, particle(pid)%max_id ) + 1

      if( do_pack(1) ) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_rsp(id_,twacm+m-1,1) = var(n) + offset1
            var(n) = missing_value
         end do
      endif

      if( do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_rsp(id_,teacm+m-1,2) = var(n) + offset2
            var(n) = missing_value
         end do
      endif

      return
   end subroutine COMM_particle_pack_offset_rsp

   !OCL SERIAL
   subroutine COMM_particle_pack_offset_rdp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      offset1, offset2, &
      missing_value, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      real(DP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      real(DP),  intent(in)    :: offset1, offset2
      real(DP), intent(in)    :: missing_value
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*1 - 1, particle(pid)%max_id ) + 1

      if( do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_rdp(id_,twacm+m-1,1) = var(n) + offset1
            var(n) = missing_value
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_rdp(id_,teacm+m-1,2) = var(n) + offset2
            var(n) = missing_value
         end do
      endif

      return
   end subroutine COMM_particle_pack_offset_rdp

   !OCL SERIAL
   subroutine COMM_particle_pack_offset_i2( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      offset1, offset2, &
      missing_value, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(2), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      integer(2),  intent(in)    :: offset1, offset2
      integer(2), intent(in)    :: missing_value
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*2 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_i2(id_,twacm+m-1,1) = var(n) + offset1
            var(n) = missing_value
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_i2(id_,teacm+m-1,2) = var(n) + offset2
            var(n) = missing_value
         end do
      endif

      return
   end subroutine COMM_particle_pack_offset_i2

   !OCL SERIAL
   subroutine COMM_particle_pack_offset_isp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      offset1, offset2, &
      missing_value, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(SP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      integer(SP),  intent(in)   :: offset1, offset2
      integer(SP), intent(in)    :: missing_value
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod(id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_isp(id_,twacm+m-1,1) = var(n) + offset1
            var(n) = missing_value
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_isp(id_,teacm+m-1,2) = var(n) + offset2
            var(n) = missing_value
         end do
      endif

      return
   end subroutine COMM_particle_pack_offset_isp
   !OCL SERIAL
   subroutine COMM_particle_pack_offset_idp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      offset1, offset2, &
      missing_value, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(DP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      integer(DP),  intent(in)   :: offset1, offset2
      integer(DP), intent(in)    :: missing_value
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod(id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_idp(id_,twacm+m-1,1) = var(n) + offset1
            var(n) = missing_value
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_idp(id_,teacm+m-1,2) = var(n) + offset2
            var(n) = missing_value
         end do
      endif

      return
   end subroutine COMM_particle_pack_offset_idp

   !OCL SERIAL
   subroutine COMM_particle_pack_rsp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      real(SP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*0 -1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_rsp(id_,twacm+m-1,1) = var(n)
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_rsp(id_,teacm+m-1,2) = var(n)
         end do
      endif

      return
   end subroutine COMM_particle_pack_rsp

   !OCL SERIAL
   subroutine COMM_particle_pack_rdp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      real(DP), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*1 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_rdp(id_,twacm+m-1,1) = var(n)
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_rdp(id_,teacm+m-1,2) = var(n)
         end do
      endif

      return
   end subroutine COMM_particle_pack_rdp

   !OCL SERIAL
   subroutine COMM_particle_pack_i2( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(2), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*2 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_i2(id_,twacm+m-1,1) = var(n)
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_i2(id_,teacm+m-1,2) = var(n)
         end do
      endif

      return
   end subroutine COMM_particle_pack_i2

   !OCL SERIAL
   subroutine COMM_particle_pack_isp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(4), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_isp(id_,twacm+m-1,1) = var(n)
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_isp(id_,teacm+m-1,2) = var(n)
         end do
      endif

      return
   end subroutine COMM_particle_pack_isp

   !OCL SERIAL
   subroutine COMM_particle_pack_idp( &
      pid, &
      id, &
      num_of_particles,&
      var, &
      twsend, tesend, &
      twacm, teacm, &
      ilistw, iliste, &
      do_pack )
      integer, intent(in)     :: pid
      integer,  intent(in)    :: id
      integer,  intent(in)    :: num_of_particles
      integer(8), intent(inout) :: var(num_of_particles)
      integer,  intent(in)    :: twsend
      integer,  intent(in)    :: tesend
      integer,  intent(in)    :: twacm
      integer,  intent(in)    :: teacm
      integer,  intent(in)    :: ilistw(twsend)
      integer,  intent(in)    :: iliste(tesend)
      logical,  intent(in)    :: do_pack(2)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*4 - 1, particle(pid)%max_id ) + 1

      if(do_pack(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,twsend
            n = ilistw(m)
            particle(pid)%SBUF_idp(id_,twacm+m-1,1) = var(n)
         end do
      endif
      if(do_pack(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,tesend
            n = iliste(m)
            particle(pid)%SBUF_idp(id_,teacm+m-1,2) = var(n)
         end do
      endif

      return
   end subroutine COMM_particle_pack_idp

   !OCL SERIAL
   subroutine COMM_particle_accepted_list_rsp( &
      num_of_particles,&
      twrecv, terecv, &
      PARTICLE_ZK, &
      ilist )
      use scale_prc, only:  &
         PRC_abort
      use m_sdm_common, only: &
         INVALID
      integer,  intent(in)  :: num_of_particles
      real(SP), intent(in)  :: PARTICLE_ZK(num_of_particles)
      integer,  intent(in)  :: twrecv
      integer,  intent(in)  :: terecv
      integer,  intent(out) :: ilist(twrecv+terecv)
      integer :: stat
      !integer :: tacc
      integer :: cnt
      integer :: m, n
      integer :: accum, size
      integer,parameter :: nb = 4096 ! size on L1 cache
      integer :: ilist2(nb)

      if( terecv + twrecv > 0 ) then

         accum = 0
         do n = 1, num_of_particles, nb
            cnt = 0
            !OCL SIMD
            do m = n, min(num_of_particles,n+nb-1)
               if( PARTICLE_ZK(m) /= INVALID ) cycle
               cnt = cnt + 1
               ilist2(cnt) = m
            enddo
            if( cnt > 0 ) then
               size = min(accum+cnt, twrecv+terecv) - accum
               ilist(accum+1:accum+size) = ilist2(1:size)
            endif
            accum = accum + cnt
            if( accum>= terecv + twrecv ) then
               exit
            endif
         end do

         !tacc = accum
         !if( tacc < terecv + twrecv ) then
         !   LOG_ERROR("COMM_particle_accepted_list",*) 'Extra buffer for particle data is not enough.'
         !   call PRC_abort
         !end if

      endif

      return
   end subroutine COMM_particle_accepted_list_rsp

   !OCL SERIAL
   subroutine COMM_particle_accepted_list_rdp( &
      num_of_particles,&
      twrecv, terecv, &
      PARTICLE_ZK, &
      ilist )
      use scale_prc, only:  &
         PRC_abort
      use m_sdm_common, only: &
         INVALID
      integer,  intent(in)  :: num_of_particles
      real(DP), intent(in)  :: PARTICLE_ZK(num_of_particles)
      integer,  intent(in)  :: twrecv
      integer,  intent(in)  :: terecv
      integer,  intent(out) :: ilist(twrecv+terecv)
      integer :: stat
      !integer :: tacc
      integer :: cnt
      integer :: m, n
      integer :: accum, size
      integer,parameter :: nb = 4096 ! size on L1 cache
      integer :: ilist2(nb)

      if( terecv + twrecv > 0 ) then

         accum = 0
         do n = 1, num_of_particles, nb
            cnt = 0
            !OCL SIMD
            do m = n, min(num_of_particles,n+nb-1)
               if( PARTICLE_ZK(m) /= INVALID ) cycle
               cnt = cnt + 1
               ilist2(cnt) = m
            enddo
            if( cnt > 0 ) then
               size = min(accum+cnt, twrecv+terecv) - accum
               ilist(accum+1:accum+size) = ilist2(1:size)
            endif
            accum = accum + cnt
            if( accum>= terecv + twrecv ) then
               exit
            endif
         end do

         !tacc = accum
         !if( tacc < terecv + twrecv ) then
         !   LOG_ERROR("COMM_particle_accepted_list",*) 'Extra buffer for particle data is not enough.'
         !   call PRC_abort
         !end if

      endif

      return
   end subroutine COMM_particle_accepted_list_rdp

   !OCL SERIAL
   subroutine COMM_particle_accepted_list_i2( &
      num_of_particles,&
      twrecv, terecv, &
      PARTICLE_ZK, &
      ilist )
      use scale_prc, only:  &
         PRC_abort
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer,  intent(in)  :: num_of_particles
      integer(2), intent(in)  :: PARTICLE_ZK(num_of_particles)
      integer,  intent(in)  :: twrecv
      integer,  intent(in)  :: terecv
      integer,  intent(out) :: ilist(twrecv+terecv)
      integer :: stat
      !integer :: tacc
      integer :: cnt
      integer :: m, n
      integer :: accum, size
      integer,parameter :: nb = 4096 ! size on L1 cache
      integer :: ilist2(nb)

      if( terecv + twrecv > 0 ) then

         accum = 0
         do n = 1, num_of_particles, nb
            cnt = 0
            !OCL SIMD
            do m = n, min(num_of_particles,n+nb-1)
               if( PARTICLE_ZK(m) /= INVALID ) cycle
               cnt = cnt + 1
               ilist2(cnt) = m
            enddo
            if( cnt > 0 ) then
               size = min(accum+cnt, twrecv+terecv) - accum
               ilist(accum+1:accum+size) = ilist2(1:size)
            endif
            accum = accum + cnt
            if( accum>= terecv + twrecv ) then
               exit
            endif
         end do

         !tacc = accum
         !if( tacc < terecv + twrecv ) then
         !   LOG_ERROR("COMM_particle_accepted_list",*) 'Extra buffer for particle data is not enough.'
         !   call PRC_abort
         !end if

      endif

      return
   end subroutine COMM_particle_accepted_list_i2

   !OCL SERIAL
   subroutine COMM_particle_accepted_list_isp( &
      num_of_particles,&
      twrecv, terecv, &
      PARTICLE_ZK, &
      ilist )
      use scale_prc, only:  &
         PRC_abort
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer,  intent(in)  :: num_of_particles
      integer(SP), intent(in)  :: PARTICLE_ZK(num_of_particles)
      integer,  intent(in)  :: twrecv
      integer,  intent(in)  :: terecv
      integer,  intent(out) :: ilist(twrecv+terecv)
      integer :: stat
      !integer :: tacc
      integer :: cnt
      integer :: m, n
      integer :: accum, size
      integer,parameter :: nb = 4096 ! size on L1 cache
      integer :: ilist2(nb)

      if( terecv + twrecv > 0 ) then

         accum = 0
         do n = 1, num_of_particles, nb
            cnt = 0
            !OCL SIMD
            do m = n, min(num_of_particles,n+nb-1)
               if( PARTICLE_ZK(m) /= INVALID ) cycle
               cnt = cnt + 1
               ilist2(cnt) = m
            enddo
            if( cnt > 0 ) then
               size = min(accum+cnt, twrecv+terecv) - accum
               ilist(accum+1:accum+size) = ilist2(1:size)
            endif
            accum = accum + cnt
            if( accum>= terecv + twrecv ) then
               exit
            endif
         end do

         !tacc = accum
         !if( tacc < terecv + twrecv ) then
         !   LOG_ERROR("COMM_particle_accepted_list",*) 'Extra buffer for particle data is not enough.'
         !   call PRC_abort
         !end if

      endif

      return
   end subroutine COMM_particle_accepted_list_isp
   !OCL SERIAL
   subroutine COMM_particle_accepted_list_idp( &
      num_of_particles,&
      twrecv, terecv, &
      PARTICLE_ZK, &
      ilist )
      use scale_prc, only:  &
         PRC_abort
      use m_sdm_common, only: &
         INVALID => INVALID_POS
      integer,  intent(in)  :: num_of_particles
      integer(DP), intent(in)  :: PARTICLE_ZK(num_of_particles)
      integer,  intent(in)  :: twrecv
      integer,  intent(in)  :: terecv
      integer,  intent(out) :: ilist(twrecv+terecv)
      integer :: stat
      !integer :: tacc
      integer :: cnt
      integer :: m, n
      integer :: accum, size
      integer,parameter :: nb = 4096 ! size on L1 cache
      integer :: ilist2(nb)

      if( terecv + twrecv > 0 ) then

         accum = 0
         do n = 1, num_of_particles, nb
            cnt = 0
            !OCL SIMD
            do m = n, min(num_of_particles,n+nb-1)
               if( PARTICLE_ZK(m) /= INVALID ) cycle
               cnt = cnt + 1
               ilist2(cnt) = m
            enddo
            if( cnt > 0 ) then
               size = min(accum+cnt, twrecv+terecv) - accum
               ilist(accum+1:accum+size) = ilist2(1:size)
            endif
            accum = accum + cnt
            if( accum>= terecv + twrecv ) then
               exit
            endif
         end do

         !tacc = accum
         !if( tacc < terecv + twrecv ) then
         !   LOG_ERROR("COMM_particle_accepted_list",*) 'Extra buffer for particle data is not enough.'
         !   call PRC_abort
         !end if

      endif

      return
   end subroutine COMM_particle_accepted_list_idp

   !OCL SERIAL
   subroutine COMM_particle_unpack_offset_rsp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      offset1, offset2, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      real(SP), intent(in)    :: offset1, offset2
      logical, intent(in)     :: use_sbuf(2)
      real(SP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*0 - 1, particle(pid)%max_id ) + 1

      !call ieee_set_rounding_mode(ieee_down)
      if( use_sbuf(2) ) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rsp(id_,teacm+m-1,1) + offset1
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rsp(id_,teacm+m-1,1) + offset1
         end do
      endif
      !call ieee_set_rounding_mode(ieee_nearest)

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rsp(id_,twacm+m-terecv-1,2) + offset2
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rsp(id_,twacm+m-terecv-1,2) + offset2
         end do
      endif

      return
   end subroutine COMM_particle_unpack_offset_rsp

   !OCL SERIAL
   subroutine COMM_particle_unpack_offset_rdp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      offset1, offset2, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      real(DP), intent(in)    :: offset1, offset2
      logical, intent(in)     :: use_sbuf(2)
      real(DP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*1 - 1, particle(pid)%max_id ) + 1

      !call ieee_set_rounding_mode(ieee_down)
      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rdp(id_,teacm+m-1,1) + offset1
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rdp(id_,teacm+m-1,1) + offset1
         end do
      endif
      !call ieee_set_rounding_mode(ieee_nearest)

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rdp(id_,twacm+m-terecv-1,2) + offset2
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rdp(id_,twacm+m-terecv-1,2) + offset2
         end do
      endif

      return
   end subroutine COMM_particle_unpack_offset_rdp

   !OCL SERIAL
   subroutine COMM_particle_unpack_offset_i2( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      offset1, offset2, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      integer(2), intent(in)  :: offset1, offset2
      logical, intent(in)     :: use_sbuf(2)
      integer(2), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*2 - 1, particle(pid)%max_id ) + 1

      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_i2(id_,teacm+m-1,1) + offset1
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_i2(id_,teacm+m-1,1) + offset1
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_i2(id_,twacm+m-terecv-1,2) + offset2
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_i2(id_,twacm+m-terecv-1,2) + offset2
         end do
      endif

      return
   end subroutine COMM_particle_unpack_offset_i2

   !OCL SERIAL
   subroutine COMM_particle_unpack_offset_isp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      offset1, offset2, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      integer(SP), intent(in) :: offset1, offset2
      logical, intent(in)     :: use_sbuf(2)
      integer(SP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_isp(id_,teacm+m-1,1) + offset1
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_isp(id_,teacm+m-1,1) + offset1
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_isp(id_,twacm+m-terecv-1,2) + offset2
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_isp(id_,twacm+m-terecv-1,2) + offset2
         end do
      endif

      return
   end subroutine COMM_particle_unpack_offset_isp

   !OCL SERIAL
   subroutine COMM_particle_unpack_offset_idp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      offset1, offset2, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      integer(DP), intent(in) :: offset1, offset2
      logical, intent(in)     :: use_sbuf(2)
      integer(DP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_idp(id_,teacm+m-1,1) + offset1
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_idp(id_,teacm+m-1,1) + offset1
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_idp(id_,twacm+m-terecv-1,2) + offset2
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv + 1, terecv + twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_idp(id_,twacm+m-terecv-1,2) + offset2
         end do
      endif

      return
   end subroutine COMM_particle_unpack_offset_idp

   !OCL SERIAL
   subroutine COMM_particle_unpack_rsp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      logical, intent(in)     :: use_sbuf(2)
      real(SP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*0 - 1, particle(pid)%max_id ) + 1

      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rsp(id_,teacm+m-1,1)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rsp(id_,teacm+m-1,1)
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rsp(id_,twacm+m-terecv-1,2)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rsp(id_,twacm+m-terecv-1,2)
         end do
      endif

      return
   end subroutine COMM_particle_unpack_rsp

   !OCL SERIAL
   subroutine COMM_particle_unpack_rdp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      logical, intent(in)     :: use_sbuf(2)
      real(DP), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*1 -1, particle(pid)%max_id ) + 1

      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rdp(id_,teacm+m-1,1)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rdp(id_,teacm+m-1,1)
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_rdp(id_,twacm+m-terecv-1,2)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_rdp(id_,twacm+m-terecv-1,2)
         end do
      endif

      return
   end subroutine COMM_particle_unpack_rdp

   !OCL SERIAL
   subroutine COMM_particle_unpack_i2( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      logical, intent(in)     :: use_sbuf(2)
      integer(2), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*2 - 1, particle(pid)%max_id ) + 1

      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_i2(id_,teacm+m-1,1)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_i2(id_,teacm+m-1,1)
         end do
      endif

      if( use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_i2(id_,twacm+m-terecv-1,2)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_i2(id_,twacm+m-terecv-1,2)
         end do
      endif

      return
   end subroutine COMM_particle_unpack_i2

   !OCL SERIAL
   subroutine COMM_particle_unpack_isp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      logical, intent(in)     :: use_sbuf(2)
      integer(4), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*3 - 1, particle(pid)%max_id ) + 1

      if(use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_isp(id_,teacm+m-1,1)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_isp(id_,teacm+m-1,1)
         end do
      endif

      if(use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_isp(id_,twacm+m-terecv-1,2)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_isp(id_,twacm+m-terecv-1,2)
         end do
      endif

      return
   end subroutine COMM_particle_unpack_isp

   !OCL SERIAL
   subroutine COMM_particle_unpack_idp( &
      pid, &
      id, &
      num_of_particles,&
      twrecv, terecv, &
      twacm, teacm, &
      ilist, &
      use_sbuf, &
      var )
      integer, intent(in)     :: pid
      integer, intent(in)     :: id
      integer, intent(in)     :: num_of_particles
      integer, intent(in)     :: twrecv ! total list number
      integer, intent(in)     :: terecv ! total list number
      integer, intent(in)     :: twacm
      integer, intent(in)     :: teacm
      integer, intent(in)     :: ilist(twrecv+terecv)
      logical, intent(in)     :: use_sbuf(2)
      integer(8), intent(inout) :: var(num_of_particles)
      integer :: m, n
      integer :: id_

      id_ = mod( id - nattr_max*4 - 1, particle(pid)%max_id ) + 1

      if( use_sbuf(2)) then
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_idp(id_,teacm+m-1,1)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=1,terecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_idp(id_,teacm+m-1,1)
         end do
      endif

      if(use_sbuf(1)) then
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%SBUF_idp(id_,twacm+m-terecv-1,2)
         end do
      else
         !OCL PREFETCH
         !$omp simd
         do m=terecv+1,terecv+twrecv
            n = ilist(m)
            var(n) = particle(pid)%RBUF_idp(id_,twacm+m-terecv-1,2)
         end do
      endif

      return
   end subroutine COMM_particle_unpack_idp

   subroutine COMM_particle(pid,nb,nbx,nbyz,twsend,tesend,twrecv,terecv,direction,nocv,do_copy_buffer)
      integer, intent(in) :: pid
      integer, intent(in) :: nb,nbx,nbyz
      integer, intent(in) :: twsend(nb)
      integer, intent(in) :: tesend(nb)
      integer, intent(in) :: twrecv(nb)
      integer, intent(in) :: terecv(nb)
      character(len=1), intent(in) :: direction
      integer, intent(in) :: nocv(5)
      logical, intent(in), optional :: do_copy_buffer
      integer :: twacm(nbx+1), teacm(nbx+1)
      integer :: twsend_acm(nbx+1), tesend_acm(nbx+1)
      integer :: sum
      integer :: n, n2
      integer :: twsend_tot, tesend_tot
      integer :: twrecv_tot, terecv_tot
      integer :: twsend_offset, tesend_offset
      integer :: twrecv_offset, terecv_offset
      integer :: req_cnt
      integer :: req(nreq_max)

      twsend_acm(1)=1
      tesend_acm(1)=1
      do n = 2, nbx+1
         sum=0
         do n2 = 1, nbyz
            sum = sum + twsend(n2 + (n-2)*nbyz)
         enddo
         twsend_acm(n) = twsend_acm(n-1) + sum

         sum=0
         do n2 = 1, nbyz
            sum = sum + tesend(n2 + (n-2)*nbyz)
         enddo
         tesend_acm(n) = tesend_acm(n-1) + sum
      enddo

      twacm(1)=1
      teacm(1)=1
      do n = 2, nbx+1
         sum=0
         do n2 = 1, nbyz
            sum = sum + twrecv(n2 + (n-2)*nbyz)
         enddo
         twacm(n) = twacm(n-1) + sum

         sum=0
         do n2 = 1, nbyz
            sum = sum + terecv(n2 + (n-2)*nbyz)
         enddo
         teacm(n) = teacm(n-1) + sum
      enddo

      if( direction == "X" .or. direction == "Y" ) then

         tesend_tot = tesend_acm(nbx+1) - tesend_acm(nbx)
         twrecv_tot = twacm(2) - twacm(1)

         twsend_tot = twsend_acm(2) - twsend_acm(1)
         terecv_tot = teacm(nbx+1) - teacm(nbx)

         tesend_offset = tesend_acm(nbx)
         twrecv_offset = twacm(1)

         twsend_offset = twsend_acm(1)
         terecv_offset = teacm(nbx)

         call COMM_particle_send(pid,twsend_tot,tesend_tot,twrecv_tot,terecv_tot,twsend_offset,tesend_offset,twrecv_offset,terecv_offset,direction,nocv,req_cnt,req)
      endif

      if( present(do_copy_buffer)) then
         if( do_copy_buffer .and. nbx > 1) then

            if( nocv(1) > 0 ) then
               particle(pid)%RBUF_rsp(1:particle(pid)%nob_rsp,twacm(2):twacm(nbx+1)-1,2) =  &
                  particle(pid)%SBUF_rsp(1:particle(pid)%nob_rsp,tesend_acm(1):tesend_acm(nbx)-1,2)
               particle(pid)%RBUF_rsp(1:particle(pid)%nob_rsp,teacm(1):teacm(nbx)-1,1) = &
                  particle(pid)%SBUF_rsp(1:particle(pid)%nob_rsp,twsend_acm(2):twsend_acm(nbx+1)-1,1)
            endif

            if( nocv(2) > 0 ) then
               particle(pid)%RBUF_rdp(1:particle(pid)%nob_rdp,twacm(2):twacm(nbx+1)-1,2) =  &
                  particle(pid)%SBUF_rdp(1:particle(pid)%nob_rdp,tesend_acm(1):tesend_acm(nbx)-1,2)
               particle(pid)%RBUF_rdp(1:particle(pid)%nob_rdp,teacm(1):teacm(nbx)-1,1) = &
                  particle(pid)%SBUF_rdp(1:particle(pid)%nob_rdp,twsend_acm(2):twsend_acm(nbx+1)-1,1)
            endif

            if( nocv(3) > 0 ) then
               particle(pid)%RBUF_i2(1:particle(pid)%nob_i2,twacm(2):twacm(nbx+1)-1,2) =  &
                  particle(pid)%SBUF_i2(1:particle(pid)%nob_i2,tesend_acm(1):tesend_acm(nbx)-1,2)
               particle(pid)%RBUF_i2(1:particle(pid)%nob_i2,teacm(1):teacm(nbx)-1,1) = &
                  particle(pid)%SBUF_i2(1:particle(pid)%nob_i2,twsend_acm(2):twsend_acm(nbx+1)-1,1)
            endif

            if( nocv(4) > 0 ) then
               particle(pid)%RBUF_isp(1:particle(pid)%nob_isp,twacm(2):twacm(nbx+1)-1,2) =  &
                  particle(pid)%SBUF_isp(1:particle(pid)%nob_isp,tesend_acm(1):tesend_acm(nbx)-1,2)
               particle(pid)%RBUF_isp(1:particle(pid)%nob_isp,teacm(1):teacm(nbx)-1,1) = &
                  particle(pid)%SBUF_isp(1:particle(pid)%nob_isp,twsend_acm(2):twsend_acm(nbx+1)-1,1)
            endif

            if( nocv(5) > 0 ) then
               particle(pid)%RBUF_idp(1:particle(pid)%nob_idp,twacm(2):twacm(nbx+1)-1,2) =  &
                  particle(pid)%SBUF_idp(1:particle(pid)%nob_idp,tesend_acm(1):tesend_acm(nbx)-1,2)
               particle(pid)%RBUF_idp(1:particle(pid)%nob_idp,teacm(1):teacm(nbx)-1,1) = &
                  particle(pid)%SBUF_idp(1:particle(pid)%nob_idp,twsend_acm(2):twsend_acm(nbx+1)-1,1)
            endif

         endif
      endif

      if( direction == "X" .or. direction == "Y" ) then
         call COMM_particle_wait(pid,req_cnt,req)
      endif

   end subroutine COMM_particle

   subroutine sdm_boundary_setup(pid, sdnumasl, bufsize, position_use_int, SDM_FLAG_tracking, &
      nbz, nbx, nby, nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz, flag_comm_split )
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS
      implicit none

      integer, intent(out) :: pid
      integer, intent(in)  :: sdnumasl
      integer, intent(in)  :: bufsize
      integer :: id
      character(len=H_SHORT) :: real_datatype
      character(len=H_SHORT) :: nd_datatype
      character(len=H_SHORT) :: pos_datatype
      logical, intent(in) :: position_use_int
      logical, intent(in) :: SDM_FLAG_tracking
      integer, intent(in) :: nbz, nbx, nby
      logical, intent(in) :: flag_comm_split
      integer :: nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz
      integer :: size
      integer :: max_id
      integer :: nov(5)
      integer :: i, iloop

      if( flag_comm_split ) then
         max_id = 1
      else
         max_id = nattr_max
      endif

      call COMM_particle_setup

      allocate( I_SD_AERO(sdnumasl) )
      allocate( DO_COMM_AERO(sdnumasl) )
      I_SD_AERO(:) = -1

      call PARTICLE_TYPE_regist(pid, "Super Droplet",flag_comm_split,max_id)

      if( RP_MP == SP ) then
         real_datatype = "REAL4"
      elseif( RP_MP == DP ) then
         real_datatype = "REAL8"
      endif

      if( position_use_int ) then
         if( IP_POS == 2 ) then
            pos_datatype = "INT2"
         elseif( IP_POS == SP ) then
            pos_datatype = "INT4"
         endif
      else
         pos_datatype = real_datatype
      endif

      if( IP_ND == SP ) then
         nd_datatype = "INT4"
      elseif( IP_ND == DP ) then
         nd_datatype = "INT8"
      endif

      ! position should be registered first
      do id = 1, 3
         call PARTICLE_ATTRIBUTE_regist( pid, pos_datatype,  I_SD_POS(id), DO_COMM_pos(id) )
      enddo

      call PARTICLE_ATTRIBUTE_regist( pid, nd_datatype,   I_SD_MULT, DO_COMM_mult )
      call PARTICLE_ATTRIBUTE_regist( pid, real_datatype, I_SD_RADI, DO_COMM_rad )

      do id = 1, sdnumasl
         call PARTICLE_ATTRIBUTE_regist( pid, real_datatype, I_SD_AERO(id), DO_COMM_aero(id) )
      enddo

      if( SDM_FLAG_tracking ) then
         call PARTICLE_ATTRIBUTE_regist( pid, "INT4", I_SD_ID,    DO_COMM_id )
         call PARTICLE_ATTRIBUTE_regist( pid, "INT4", I_SD_IRANK, DO_COMM_irank )
         call PARTICLE_ATTRIBUTE_regist( pid, "INT4", I_SD_PRANK, DO_COMM_prank )
      endif

      size = ceiling( bufsize * max( real(nbz_bx) / nbz * real(nby_bx) / nby, &
         real(nbz_by) / nbz * real(nbx_by) / nbx, real(nbx_bz) / nbx * real(nby_bz) / nby ) )

      call PARTICLE_ATTRIBUTE_endreg(pid, size, nbz_bx, nby_bx, nbz_by, nbx_by, nbx_bz, nby_bz )

      ! scheduling for communication
      if( flag_comm_split ) then
         nloop = max( &
            particle(pid)%nov_rsp, &
            particle(pid)%nov_rdp, &
            particle(pid)%nov_i2,  &
            particle(pid)%nov_isp, &
            particle(pid)%nov_idp  )
      else
         nloop = 1
      endif

      ! 1:rsp, 2:rdp, 3:i2, 4:isp, 5:idp
      allocate( nocv(5,nloop) )
      nocv(:,:) = 0

      nov(1) = particle(pid)%nov_rsp
      nov(2) = particle(pid)%nov_rdp
      nov(3) = particle(pid)%nov_i2
      nov(4) = particle(pid)%nov_isp
      nov(5) = particle(pid)%nov_idp

      do iloop = 1, nloop
         do i = 1, 5
            if( nov(i) > 0 ) then
               nocv(i,iloop) = nocv(i,iloop) + ( nov(i) - max( nov(i) - max_id, 0 )  )
               nov(i) = max( nov(i) - max_id, 0 )
            endif
         enddo
      enddo

   end subroutine sdm_boundary_setup

   subroutine sdm_boundary_finalize(pid)
      integer, intent(in) :: pid

      call PARTICLE_TYPE_finalize(pid)

      deallocate( nocv )
      deallocate( I_SD_AERO )
      deallocate( DO_COMM_AERO )

   end subroutine sdm_boundary_finalize

   !OCL SERIAL
   subroutine sdm_lower_boundary_rp(num_of_particles,tdsend, ilist,sd_rk)
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         INVALID
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: tdsend
      integer, intent(in) :: ilist(tdsend)
      real(RP_MP), intent(inout) :: sd_rk(num_of_particles)
      integer :: n, m, k

      !OCL PREFETCH
      !$omp simd
      do m=1, tdsend
         n = ilist(m)
         sd_rk(n) = INVALID
      end do

      return
   end subroutine sdm_lower_boundary_rp

   !OCL SERIAL
   subroutine sdm_lower_boundary_qpos(num_of_particles,tdsend, ilist,qk)
      use m_sdm_common, only: &
         IP_POS, &
         INVALID=>INVALID_POS
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: tdsend
      integer, intent(in) :: ilist(tdsend)
      integer(IP_POS), intent(inout) :: qk(num_of_particles)
      integer :: n, m

      !OCL PREFETCH
      !$omp simd
      do m=1, tdsend
         n = ilist(m)
         qk(n) = INVALID
      end do

      return
   end subroutine sdm_lower_boundary_qpos

   !OCL SERIAL
   subroutine sdm_upper_boundary_rp(num_of_particles,tusend,ilist,sd_rk,sd_ri,sd_rj)
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         INVALID
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: tusend
      integer, intent(in) :: ilist(tusend)
      real(RP_MP), intent(inout) :: sd_rk(num_of_particles)
      real(RP_MP), intent(inout) :: sd_ri(num_of_particles)
      real(RP_MP), intent(inout) :: sd_rj(num_of_particles)
      integer :: n, m, k

      !OCL PREFETCH
      !$omp simd
      do m=1, tusend
         n = ilist(m)
         sd_rk(n) = INVALID
         sd_ri(n) = INVALID
         sd_rj(n) = INVALID
      end do

      return
   end subroutine sdm_upper_boundary_rp

   !OCL SERIAL
   subroutine sdm_upper_boundary_qpos(num_of_particles,tusend,ilist,qk,qi,qj)
      use m_sdm_common, only: &
         IP_ND, &
         IP_POS, &
         INVALID=>INVALID_POS
      integer, intent(in) :: num_of_particles
      integer, intent(in) :: tusend
      integer, intent(in) :: ilist(tusend)
      integer(IP_POS), intent(inout) :: qk(num_of_particles)
      integer(IP_POS), intent(inout) :: qi(num_of_particles)
      integer(IP_POS), intent(inout) :: qj(num_of_particles)
      integer :: n, m

      !OCL PREFETCH
      !$omp simd
      do m=1, tusend
         n = ilist(m)
         qk(n) = INVALID
         qi(n) = INVALID
         qj(n) = INVALID
      end do

      return
   end subroutine sdm_upper_boundary_qpos

   !----------------------------------------------------------------------------
   subroutine sdm_boundary_qpos( &
      pid, &
      KS, KE, IS, IE, JS, JE, &
      sd_num,sd_numasl, &
      nb, nbz, nbx, nby, sst, sen, &
      SDM_FLAG_tracking, &
      MP_do_precipitation, &
      IA1, JA1, ISBA, IEBA, JSBA, JEBA, iarea, dt, &
      sen2, sdvnum, &
      sd_rk,sd_ri,sd_rj, &
      sd_n, sd_r,sd_asl,sdtrackid, idx, SFLX_rain )
      use scale_prc, only:  &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_NUM_X,   &
         PRC_NUM_Y,   &
         PRC_NUM_XL,  &
         PRC_NUM_YL
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_POS, &
         IP_IDX, &
         INVALID=>INVALID_POS, &
         tracking_id,MAX_SPEC_AERO, &
         QG => QGRID
      use m_sdm_sd2fluid, only: &
         sdm_sd2prec
      use m_sdm_idutil, only: &
         get_particle_cell_index

      integer, intent(in) :: pid
      integer, intent(in) :: KS, KE
      integer, intent(in) :: IS, IE
      integer, intent(in) :: JS, JE
      integer, intent(in) :: sd_num
      integer, intent(in) :: sd_numasl
      integer, intent(in) :: nb ! number of blocks
      integer, intent(in) :: nbz, nbx, nby
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      logical, intent(in) :: SDM_FLAG_tracking
      logical, intent(in) :: MP_do_precipitation
      integer, intent(in) :: IA1, JA1
      integer, intent(in) :: ISBA(nb), IEBA(nb)
      integer, intent(in) :: JSBA(nb), JEBA(nb)
      real(DP), intent(in) :: dt
      real(RP), intent(in) :: iarea(IA1, JA1)
      integer, intent(inout) :: sen2(nb), sdvnum(nb)
      integer(IP_POS), intent(inout) :: sd_rk(1:sd_num)
      integer(IP_POS), intent(inout) :: sd_ri(1:sd_num)
      integer(IP_POS), intent(inout) :: sd_rj(1:sd_num)
      integer(IP_ND), intent(inout) :: sd_n(1:sd_num)
      real(RP_MP), intent(inout) :: sd_r(1:sd_num)
      real(RP_MP), intent(inout) :: sd_asl(1:sd_num*sd_numasl)
      type(tracking_id), intent(inout) :: sdtrackid
      integer(IP_IDX), intent(out) :: idx(1:sd_num)
      real(RP), intent(out) :: SFLX_rain(IA1,JA1)

      integer :: ilist1(particle(pid)%buffer_size)
      integer :: ilist2(particle(pid)%buffer_size)
      integer :: ilist3(particle(pid)%buffer_size)

      integer :: sdnum_t, sst_t, sen_t

      integer :: twsend(nb), tesend(nb)
      integer :: twrecv(nb), terecv(nb)
      integer :: twsend_acm(nb+1), tesend_acm(nb+1)
      integer :: twrecv_acm(nb+1), terecv_acm(nb+1), tweacm(nb+1)
      integer :: twsend_tot, tesend_tot
      integer :: twrecv_tot, terecv_tot

      integer :: tssend(nb), tnsend(nb)
      integer :: tsrecv(nb), tnrecv(nb)
      integer :: tssend_acm(nb+1), tnsend_acm(nb+1)
      integer :: tsrecv_acm(nb+1), tnrecv_acm(nb+1), tsnacm(nb+1)
      integer :: tssend_tot, tnsend_tot
      integer :: tsrecv_tot, tnrecv_tot

      integer :: tdsend(nb), tusend(nb)
      integer :: tdrecv(nb), turecv(nb)
      integer :: tdsend_acm(nb+1), tusend_acm(nb+1)
      integer :: tdrecv_acm(nb+1), turecv_acm(nb+1), tduacm(nb+1)
      integer :: tdsend_tot, tusend_tot
      integer :: tdrecv_tot, turecv_tot

      integer :: n, n2, n3, i, j, k
      integer :: id
      integer :: t, nst, nen
      logical :: do_pack(2)  ! option for packing
      logical :: use_sbuf(2) ! option for unpacking
      logical :: do_copy_buffer = .false. ! option for debug
      integer :: recv_acm(2)
      integer(IP_POS) :: edge(2), offset(2)

      integer :: ISB, IEB, JSB, JEB
      real(RP) :: SFLX_rainB(IS:IE,JS:JE)
      real(RP) :: iareaB(IS:IE,JS:JE)

      integer :: kb, ib, jb, nbx2, nby2, nbz2, nb2
      integer :: kblock, iblock, jblock
      integer :: iloop

      tag = 0

      ! X-direction

      if( PRC_NUM_X * PRC_NUM_XL >= 2 .or. nbx > 1) then

         ! do blocking to save memory of working arrays
         kblock=particle(pid)%nbz_bx
         jblock=particle(pid)%nby_bx

         do kb = 1, nbz, kblock
         do jb = 1, nby, jblock

            call PROF_rapstart('comm_query_num', 3)

            nbz2 = min(kb+kblock-1,nbz) - kb + 1
            nby2 = min(jb+jblock-1,nby) - jb + 1
            nb2 = nbx*nby2*nbz2

            twsend(1:nb2) = 0
            tesend(1:nb2) = 0
            twrecv(1:nb2) = 0
            terecv(1:nb2) = 0

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               edge(1) = -QG*( (IE-IS+1)/2 ) -1
               edge(2) =  QG*( (IE-IS+2)/2 )

               call COMM_particle_packed_list_dim( &
                  sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), &
                  twsend(n2), tesend(n2) )

            enddo
            enddo
            enddo

            call COMM_particle_query_num( nbz2*nby2, twsend(1:nbz2*nby2), tesend(nb2-nbz2*nby2+1:nb2), "X", & ! in
               twrecv(1:nbz2*nby2), terecv(nb2-nbz2*nby2+1:nb2) ) ! out

            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n3  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sdvnum(n) = sdvnum(n) - ( twsend(n3) + tesend(n3) ) ! outflow
               if(i/=1) then
                  n2  = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
                  twrecv(n3) = tesend(n2)
               endif
               if(i/=nbx) then
                  n2  = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
                  terecv(n3) = twsend(n2)
               endif
               sdvnum(n) = sdvnum(n) + ( twrecv(n3) + terecv(n3) ) ! inflow

            enddo
            enddo
            enddo

            twsend_tot = sum(twsend(1:nb2))
            tesend_tot = sum(tesend(1:nb2))

            twrecv_tot = sum(twrecv(1:nb2))
            terecv_tot = sum(terecv(1:nb2))

            ! error handling
            n2=-1
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)
               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
                  n2 = n
               endif
            enddo
            enddo
            enddo
            if( n2 >= 1 ) then
               LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
               call PRC_abort
            endif

            if( twsend_tot > particle(pid)%buffer_size .or. tesend_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=', n2, ", num=", twsend_tot, tesend_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            if( twrecv_tot > particle(pid)%buffer_size .or. terecv_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=', n2, ", num=", twrecv_tot, terecv_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            twsend_acm(1)=1
            tesend_acm(1)=1
            do n = 2, nb2+1
               twsend_acm(n) = twsend_acm(n-1) + twsend(n-1)
               tesend_acm(n) = tesend_acm(n-1) + tesend(n-1)
            enddo

            twrecv_acm(1)=1
            terecv_acm(1)=1
            tweacm(1)=1
            do n = 2, nb2+1
               twrecv_acm(n) = twrecv_acm(n-1) + twrecv(n-1)
               terecv_acm(n) = terecv_acm(n-1) + terecv(n-1)
               tweacm(n) = tweacm(n-1) + twrecv(n-1) + terecv(n-1)
            enddo

            call PROF_rapend('comm_query_num', 3)

            do iloop = 1, nloop

            call PROF_rapstart('packing', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1
               do_pack(1:2) = .true.

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  edge(1) = -QG*( (IE-IS+1)/2 ) -1
                  edge(2) =  QG*( (IE-IS+2)/2 )
                  call COMM_particle_packed_list( &
                     sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), twsend(n2), tesend(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1) )

                  offset(1) =  QG*( (IE-IS+1) )
                  offset(2) = -QG*( (IE-IS+1) )
                  call COMM_particle_pack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, sd_ri(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, sd_rk(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, sd_rj(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_MULT, &
                     sdnum_t, sd_n(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_RADI, &
                     sdnum_t, sd_r(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
               endif

               do id = 1, MAX_SPEC_AERO

                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, sd_asl(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_ID, &
                        sdnum_t, sdtrackid%id(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, sdtrackid%irank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, sdtrackid%prank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('packing', 3)

            call PROF_rapstart('comm_particle', 3)

            call COMM_particle(pid,nb2,nbx,nby2*nbz2,twsend(1:nb2),tesend(1:nb2),twrecv(1:nb2),terecv(1:nb2), "X", nocv(:,iloop), do_copy_buffer)

            call PROF_rapend('comm_particle', 3)

            call PROF_rapstart('unpacking', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               use_sbuf(1:2) = .false.
               recv_acm(1) = twrecv_acm(n2)
               recv_acm(2) = terecv_acm(n2)

               if( .not. do_copy_buffer) then
                  if(i>=2) then
                     n3 = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
                     use_sbuf(1) = .true.
                     recv_acm(1) = tesend_acm(n3)
                  endif
                  if(i<=nbx-1) then
                     n3 = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
                     use_sbuf(2) = .true.
                     recv_acm(2) = twsend_acm(n3)
                  endif
               endif

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_accepted_list( sdnum_t, twrecv(n2), terecv(n2), sd_ri(sst_t:sen_t), &
                     ilist3(tweacm(n2):tweacm(n2+1)-1) )
               endif

               if(twrecv(n2)+terecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tweacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen_t = sst_t + sdnum_t - 1

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_ri(sst_t:sen_t) )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_rk(sst_t:sen_t) )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_rj(sst_t:sen_t) )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_MULT, &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_n(sst_t:sen_t) )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_RADI, &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_r(sst_t:sen_t) )
               endif

               do id = 1, MAX_SPEC_AERO
                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sd_asl(sst_t:sen_t) )
                  endif
               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_ID, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%id(sst_t:sen_t) )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%irank(sst_t:sen_t) )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%prank(sst_t:sen_t) )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('unpacking', 3)

            enddo ! iloop

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               if(twrecv(n2)+terecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tweacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen2(n) = sst_t + sdnum_t - 1
               sen_t = sen2(n)

            enddo
            enddo
            enddo

         enddo
         enddo

      else

         !$omp parallel &
         !$omp private(t,n,i, nst,nen, edge)

         t=1
         !$ t = omp_get_thread_num()  + 1

         ! sdnum
         nst = sd_num/nt*(t-1) + 1
         if( t==nt ) then
            nen = sd_num
         else
            nen = sd_num/nt*t
         endif

         do n = nst, nen
            if( sd_ri(n) == INVALID ) cycle

            edge(1) = -QG*( (IE-IS+1)/2 ) -1
            edge(2) =  QG*( (IE-IS+2)/2 )

            i = sd_ri(n)

            if( i >= edge(2) ) then
               sd_ri(n) = sd_ri(n) - QG*( (IE-IS+1) )
            else if( i <= edge(1) ) then
               sd_ri(n) = sd_ri(n) + QG*( (IE-IS+1) )
            end if
         end do

         !$omp end parallel

      endif

      ! Y-direction

      if( PRC_NUM_Y * PRC_NUM_YL >= 2 .or. nby > 1) then

         ! do blocking to save memory of working arrays
         kblock=particle(pid)%nbz_by
         iblock=particle(pid)%nbx_by

         do kb = 1, nbz, kblock
         do ib = 1, nbx, iblock

            call PROF_rapstart('comm_query_num', 3)

            nbz2 = min(kb+kblock-1,nbz) - kb + 1
            nbx2 = min(ib+iblock-1,nbx) - ib + 1
            nb2 = nbx2*nby*nbz2

            tssend(1:nb2) = 0
            tnsend(1:nb2) = 0
            tsrecv(1:nb2) = 0
            tnrecv(1:nb2) = 0

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               edge(1) = -QG*( (JE-JS+1)/2 ) -1
               edge(2) =  QG*( (JE-JS+2)/2 )
               call COMM_particle_packed_list_dim( &
                  sdnum_t, sd_rj(sst_t:sen_t), edge(1) , edge(2), &
                  tssend(n2), tnsend(n2) )

            enddo
            enddo
            enddo

            call COMM_particle_query_num( nbz2*nbx2, tssend(1:nbz2*nbx2), tnsend(nb2-nbz2*nbx2+1:nb2), "Y", & ! in
               tsrecv(1:nbz2*nbx2), tnrecv(nb2-nbz2*nbx2+1:nb2) ) ! out

            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n3  = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sdvnum(n) = sdvnum(n) - ( tssend(n3) + tnsend(n3) ) ! outflow
               if(j/=1) then
                  n2 = i  - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
                  tsrecv(n3) = tnsend(n2)
               endif
               if(j/=nby) then
                  n2 = i  - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
                  tnrecv(n3) = tssend(n2)
               endif
               sdvnum(n) = sdvnum(n) + ( tsrecv(n3) + tnrecv(n3) ) ! inflow

            enddo
            enddo
            enddo

            tssend_tot = sum(tssend(1:nb2))
            tnsend_tot = sum(tnsend(1:nb2))

            tsrecv_tot = sum(tsrecv(1:nb2))
            tnrecv_tot = sum(tnrecv(1:nb2))

            ! error handling
            n2=-1
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)
               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
                  n2 = n
               endif
            enddo
            enddo
            enddo
            if( n2 >= 1 ) then
               LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
               call PRC_abort
            endif

            if( tssend_tot > particle(pid)%buffer_size .or. tnsend_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", tssend_tot, tnsend_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            if( tsrecv_tot > particle(pid)%buffer_size .or. tnrecv_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", tsrecv_tot, tnrecv_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            tssend_acm(1)=1
            tnsend_acm(1)=1
            do n = 2, nb2+1
               tssend_acm(n) = tssend_acm(n-1) + tssend(n-1)
               tnsend_acm(n) = tnsend_acm(n-1) + tnsend(n-1)
            enddo

            tsrecv_acm(1)=1
            tnrecv_acm(1)=1
            tsnacm(1)=1
            do n = 2, nb2+1
               tsrecv_acm(n) = tsrecv_acm(n-1) + tsrecv(n-1)
               tnrecv_acm(n) = tnrecv_acm(n-1) + tnrecv(n-1)
               tsnacm(n) = tsnacm(n-1) + tsrecv(n-1) + tnrecv(n-1)
            enddo

            call PROF_rapend('comm_query_num', 3)

            do iloop = 1, nloop

            call PROF_rapstart('packing', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1
               do_pack(1:2) = .true.

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  edge(1) = -QG*( (JE-JS+1)/2 ) -1
                  edge(2) =  QG*( (JE-JS+2)/2 )
                  call COMM_particle_packed_list( &
                     sdnum_t, sd_rj(sst_t:sen_t), edge(1), edge(2), tssend(n2), tnsend(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1) )

                  offset(1) =  QG*( (JE-JS+1) )
                  offset(2) = -QG*( (JE-JS+1) )
                  call COMM_particle_pack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, sd_rj(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, sd_rk(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, sd_ri(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_MULT, &
                     sdnum_t, sd_n(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_RADI, &
                     sdnum_t, sd_r(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
               endif

               do id = 1, MAX_SPEC_AERO

                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, sd_asl(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_ID, &
                        sdnum_t, sdtrackid%id(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, sdtrackid%irank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, sdtrackid%prank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('packing', 3)

            ! communication
            call PROF_rapstart('comm_particle', 3)

            call COMM_particle(pid,nb2,nby,nbx2*nbz2,tssend(1:nb2),tnsend(1:nb2),tsrecv(1:nb2),tnrecv(1:nb2), "Y", nocv(:,iloop), do_copy_buffer)

            call PROF_rapend('comm_particle', 3)

            call PROF_rapstart('unpacking', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               use_sbuf(1:2) = .false.
               recv_acm(1) = tsrecv_acm(n2)
               recv_acm(2) = tnrecv_acm(n2)

               if(.not. do_copy_buffer) then
                  if(j>=2) then
                     n3 = i - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
                     use_sbuf(1) = .true.
                     recv_acm(1) = tnsend_acm(n3)
                  endif
                  if(j<=nby-1) then
                     n3 = i - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
                     use_sbuf(2) = .true.
                     recv_acm(2) = tssend_acm(n3)
                  endif
               endif

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_accepted_list( sdnum_t, tsrecv(n2), tnrecv(n2), sd_rj(sst_t:sen_t), &
                     ilist3(tsnacm(n2):tsnacm(n2+1)-1) )
               endif

               if(tsrecv(n2)+tnrecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tsnacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen_t = sst_t + sdnum_t - 1

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_rj(sst_t:sen_t) )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_rk(sst_t:sen_t) )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_ri(sst_t:sen_t) )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_MULT, &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_n(sst_t:sen_t) )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_RADI, &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_r(sst_t:sen_t) )
               endif

               do id = 1, MAX_SPEC_AERO
                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id)==iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sd_asl(sst_t:sen_t) )
                  endif
               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_ID, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%id(sst_t:sen_t) )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%irank(sst_t:sen_t) )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%prank(sst_t:sen_t) )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('unpacking', 3)

            enddo ! iloop

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               if(tsrecv(n2)+tnrecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tsnacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen2(n) = sst_t + sdnum_t - 1
               sen_t = sen2(n)

            enddo
            enddo
            enddo

         enddo
         enddo

      else if( PRC_NUM_Y * PRC_NUM_YL ==1 ) then

         !$omp parallel &
         !$omp private(t,n,i,nst,nen,edge)

         t=1
         !$ t = omp_get_thread_num()  + 1

         ! sdnum
         nst = sd_num/nt*(t-1) + 1
         if( t==nt ) then
            nen = sd_num
         else
            nen = sd_num/nt*t
         endif

         do n = nst, nen
            if( sd_rj(n) == INVALID ) cycle

            edge(1) = -QG*( (JE-JS+1)/2 ) -1
            edge(2) =  QG*( (JE-JS+2)/2 )

            i = sd_rj(n)

            if( i >= edge(2) ) then
               sd_rj(n) = sd_rj(n) - QG*( (JE-JS+1) )
            else if( i <= edge(1) ) then
               sd_rj(n) = sd_rj(n) + QG*( (JE-JS+1) )
            end if
         end do

         !$omp end parallel

      end if

      ! Z-direction

      ! do blocking to save memory of working arrays
      iblock=particle(pid)%nbx_bz
      jblock=particle(pid)%nby_bz

      do jb = 1, nby, jblock
      do ib = 1, nbx, iblock

         call PROF_rapstart('comm_query_num', 3)

         nbx2 = min(ib+iblock-1,nbx) - ib + 1
         nby2 = min(jb+jblock-1,nby) - jb + 1
         nb2 = nbx2*nby2*nbz

         tdsend(1:nb2) = 0
         tusend(1:nb2) = 0
         tdrecv(1:nb2) = 0
         turecv(1:nb2) = 0

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            edge(1) = -QG*( (KE-KS+1)/2 ) -1
            edge(2) =  QG*( (KE-KS+2)/2 )
            call COMM_particle_packed_list_dim( &
               sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), &
               tdsend(n2), tusend(n2) )

         enddo
         enddo
         enddo

         !call COMM_particle_query_num( nbx*nby, tdsend(1:nbx*nby), tusend(nb-nbx*nby+1:nb), "Z", & ! in
         !   tdrecv(1:nbx*nby), turecv(nb-nbx*nby+1:nb) ) ! out

         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n3  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sdvnum(n) = sdvnum(n) - ( tdsend(n3) + tusend(n3) ) ! outflow
            if(k==1) then
               tdrecv(n3) = 0
            else
               n2 = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
               tdrecv(n3) = tusend(n2)
            endif
            if(k==nbz) then
               turecv(n3) = 0
            else
               n2 = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
               turecv(n3) = tdsend(n2)
            endif
            sdvnum(n) = sdvnum(n) + ( tdrecv(n3) + turecv(n3) ) ! inflow

         enddo
         enddo
         enddo

         tdsend_tot = sum(tdsend(1:nb2))
         tusend_tot = sum(tusend(1:nb2))

         tdrecv_tot = sum(tdrecv(1:nb2))
         turecv_tot = sum(turecv(1:nb2))

         ! error handling
         n2=-1
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)
            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
               n2 = n
            endif
         enddo
         enddo
         enddo
         if( n2 >= 1 ) then
            LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
            call PRC_abort
         endif

         if( tdsend_tot > particle(pid)%buffer_size .or. tusend_tot > particle(pid)%buffer_size ) then
            LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=', n2, ", num=", tdsend_tot, tusend_tot, ", limit=", particle(pid)%buffer_size
            call PRC_abort
         end if

         !if( tdrecv_tot > particle(pid)%buffer_size .or. turecv_tot > particle(pid)%buffer_size ) then
         !   LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
         !   call PRC_abort
         !end if

         tdsend_acm(1)=1
         tusend_acm(1)=1
         do n = 2, nb2+1
            tdsend_acm(n) = tdsend_acm(n-1) + tdsend(n-1)
            tusend_acm(n) = tusend_acm(n-1) + tusend(n-1)
         enddo

         tdrecv_acm(1)=1
         turecv_acm(1)=1
         tduacm(1)=1
         do n = 2, nb2+1
            tdrecv_acm(n) = tdrecv_acm(n-1) + tdrecv(n-1)
            turecv_acm(n) = turecv_acm(n-1) + turecv(n-1)
            tduacm(n) = tduacm(n-1) + tdrecv(n-1) + turecv(n-1)
         enddo

         call PROF_rapend('comm_query_num', 3)

         do iloop = 1, nloop

         call PROF_rapstart('packing', 3)

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1
            do_pack(1:2) = .true.
            if(k==1) then
               do_pack(1) = .false.
            endif
            if(k==nbz) then
               do_pack(2) = .false.
            endif

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               edge(1) = -QG*( (KE-KS+1)/2 ) -1
               edge(2) =  QG*( (KE-KS+2)/2 )
               call COMM_particle_packed_list( &
                  sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), tdsend(n2), tusend(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1) )

               if( k==1 ) then
                  call sdm_lower_boundary(sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), &
                     sd_rk(sst_t:sen_t) )
               endif
               if( k == nbz ) then
                  call sdm_upper_boundary(sdnum_t, tusend(n2), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), &
                     sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t) )
               endif

               offset(1) =  QG*( (KE-KS+1) )
               offset(2) = -QG*( (KE-KS+1) )
               call COMM_particle_pack( &
                  pid, I_SD_POS(1), &
                  sdnum_t, sd_rk(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
               offset(1) = 0
               offset(2) = 0
               call COMM_particle_pack( &
                  pid, I_SD_POS(2), &
                  sdnum_t, sd_ri(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
               offset(1) = 0
               offset(2) = 0
               call COMM_particle_pack( &
                  pid, I_SD_POS(3), &
                  sdnum_t, sd_rj(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
               call COMM_particle_pack( &
                  pid, I_SD_MULT, &
                  sdnum_t, sd_n(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
            endif

            if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
               call COMM_particle_pack( &
                  pid, I_SD_RADI, &
                  sdnum_t, sd_r(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
            endif

            do id = 1, MAX_SPEC_AERO

               if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_AERO(id), &
                     sdnum_t, sd_asl(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

            enddo

            if( SDM_FLAG_tracking ) then

               if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_ID, &
                     sdnum_t, sdtrackid%id(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_IRANK, &
                     sdnum_t, sdtrackid%irank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_PRANK, &
                     sdnum_t, sdtrackid%prank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

            endif

         enddo
         enddo
         enddo

         call PROF_rapend('packing', 3)

         !call PROF_rapstart('comm_particle', 3)
         !call COMM_particle(pid,nb,nbz,nbx*nby,tdsend,tusend,tdrecv,turecv, "Z", do_copy_buffer)
         !call PROF_rapend('comm_particle', 3)

         if( MP_do_precipitation .AND. DO_COMM_pos(1) == iloop ) then

            !$omp parallel do collapse(2) &
            !$omp private(n, n2, t, sst_t, sen_t, sdnum_t, ISB, IEB, JSB, JEB, i, j) &
            !$omp private(iareaB, SFLX_rainB)
            do j = jb, min(jb+jblock-1,nby)
            do i = ib, min(ib+iblock-1,nbx)
               n = i + (j-1)*nbx
               n2 = i - ib + 1 + (j-jb)*nbx2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)

               iareaB(:,:) = iarea(ISB:IEB,JSB:JEB)

               call sdm_sd2prec( IS, IE, JS, JE, iareaB(:,:), dt,                 & ! [IN]
                  sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), & ! [IN]
                  sd_n(sst_t:sen_t), sd_r(sst_t:sen_t),                           & ! [IN]
                  sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),                         & ! [INOUT]
                  SFLX_rainB(:,:) )                                                 ! [OUT]

               SFLX_rain(ISB:IEB,JSB:JEB) = SFLX_rainB(:,:)

            enddo
            enddo

         endif

         call PROF_rapstart('unpacking', 3)

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen(n)
            sdnum_t = sen_t - sst_t + 1

            use_sbuf(1:2) = .false.
            recv_acm(1) = tdrecv_acm(n2)
            recv_acm(2) = turecv_acm(n2)

            if(.not. do_copy_buffer) then
               if(k>=2) then
                  n3  = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
                  use_sbuf(1) = .true.
                  recv_acm(1) = tusend_acm(n3)
               endif
               if(k<=nbz-1) then
                  n3  = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
                  use_sbuf(2) = .true.
                  recv_acm(2) = tdsend_acm(n3)
               endif
            endif

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               call COMM_particle_accepted_list( &
                  sdnum_t, tdrecv(n2), turecv(n2), sd_rk(sst_t:sen_t), &
                  ilist3(tduacm(n2):tduacm(n2+1)-1) )
            endif

            if(tdrecv(n2)+turecv(n2)>0) then
               sdnum_t = max(sen2(n)-sst_t+1, ilist3(tduacm(n2+1)-1) )
            else
               sdnum_t = sen2(n)-sst_t+1
            endif
            sen_t = sst_t + sdnum_t - 1

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(1), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_rk(sst_t:sen_t) )
            endif

            if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(2), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_ri(sst_t:sen_t) )
            endif

            if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(3), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_rj(sst_t:sen_t) )
            endif

            if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_MULT, &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_n(sst_t:sen_t) )
            endif

            if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_RADI, &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_r(sst_t:sen_t) )
            endif

            do id = 1, MAX_SPEC_AERO
               if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_AERO(id), &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sd_asl(sst_t:sen_t) )
               endif
            enddo

            if( SDM_FLAG_tracking ) then

               if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_ID, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%id(sst_t:sen_t) )
               endif

               if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_IRANK, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%irank(sst_t:sen_t) )
               endif

               if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_PRANK, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%prank(sst_t:sen_t) )
               endif

            endif

         enddo
         enddo
         enddo

         call PROF_rapend('unpacking', 3)

         enddo ! iloop

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen(n)
            sdnum_t = sen_t - sst_t + 1

            if(tdrecv(n2)+turecv(n2)>0) then
               sdnum_t = max(sen2(n)-sst_t+1, ilist3(tduacm(n2+1)-1) )
            else
               sdnum_t = sen2(n)-sst_t+1
            endif
            sen2(n) = sst_t + sdnum_t - 1
            sen_t = sen2(n)

            do n3 = sen_t, sst(n), -1
               if( sd_rk(n3) /= INVALID ) then
                  sen2(n) = n3
                  exit
               endif
            enddo
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            call get_particle_cell_index( KE+ KS-1, KS, KE, IE+IS-1, IS, IE, JE+JS-1, JS, JE, & ! [IN]
               sdnum_t, sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),           & ! [IN]
               idx(sst_t:sen_t) ) ! [OUT]

         enddo
         enddo
         enddo

      enddo
      enddo

      return
   end subroutine sdm_boundary_qpos

   !----------------------------------------------------------------------------
   subroutine sdm_boundary_rp( &
      pid, &
      KS, KE, IS, IE, JS, JE, &
      sd_num,sd_numasl, &
      nb, nbz, nbx, nby, sst, sen, &
      SDM_FLAG_tracking, &
      MP_do_precipitation, &
      IA1, JA1, ISBA, IEBA, JSBA, JEBA, iarea, dt, &
      sen2, sdvnum, &
      sd_rk,sd_ri,sd_rj, &
      sd_n, sd_r,sd_asl,sdtrackid, idx, SFLX_rain )
      use scale_prc, only:  &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_NUM_X,   &
         PRC_NUM_Y,   &
         PRC_NUM_XL,  &
         PRC_NUM_YL
      use m_sdm_common, only: &
         RP_MP, &
         IP_ND, &
         IP_IDX, &
         INVALID, &
         tracking_id,MAX_SPEC_AERO, &
         QG => QGRID
      use m_sdm_sd2fluid, only: &
         sdm_sd2prec
      use m_sdm_idutil, only: &
         get_particle_cell_index

      integer, intent(in) :: pid
      integer, intent(in) :: KS, KE
      integer, intent(in) :: IS, IE
      integer, intent(in) :: JS, JE
      integer, intent(in) :: sd_num
      integer, intent(in) :: sd_numasl
      integer, intent(in) :: nb ! number of blocks
      integer, intent(in) :: nbz, nbx, nby
      integer, intent(in) :: sst(nb)
      integer, intent(in) :: sen(nb)
      logical, intent(in) :: SDM_FLAG_tracking
      logical, intent(in) :: MP_do_precipitation
      integer, intent(in) :: IA1, JA1
      integer, intent(in) :: ISBA(nb), IEBA(nb)
      integer, intent(in) :: JSBA(nb), JEBA(nb)
      real(DP), intent(in) :: dt
      real(RP), intent(in) :: iarea(IA1, JA1)
      integer, intent(inout) :: sen2(nb), sdvnum(nb)
      real(RP_MP), intent(inout) :: sd_rk(1:sd_num)
      real(RP_MP), intent(inout) :: sd_ri(1:sd_num)
      real(RP_MP), intent(inout) :: sd_rj(1:sd_num)
      integer(IP_ND), intent(inout) :: sd_n(1:sd_num)
      real(RP_MP), intent(inout) :: sd_r(1:sd_num)
      real(RP_MP), intent(inout) :: sd_asl(1:sd_num*sd_numasl)
      type(tracking_id), intent(inout) :: sdtrackid
      integer(IP_IDX), intent(out) :: idx(1:sd_num)
      real(RP), intent(out) :: SFLX_rain(IA1,JA1)

      integer :: ilist1(particle(pid)%buffer_size)
      integer :: ilist2(particle(pid)%buffer_size)
      integer :: ilist3(particle(pid)%buffer_size)

      integer :: sdnum_t, sst_t, sen_t

      integer :: twsend(nb), tesend(nb)
      integer :: twrecv(nb), terecv(nb)
      integer :: twsend_acm(nb+1), tesend_acm(nb+1)
      integer :: twrecv_acm(nb+1), terecv_acm(nb+1), tweacm(nb+1)
      integer :: twsend_tot, tesend_tot
      integer :: twrecv_tot, terecv_tot

      integer :: tssend(nb), tnsend(nb)
      integer :: tsrecv(nb), tnrecv(nb)
      integer :: tssend_acm(nb+1), tnsend_acm(nb+1)
      integer :: tsrecv_acm(nb+1), tnrecv_acm(nb+1), tsnacm(nb+1)
      integer :: tssend_tot, tnsend_tot
      integer :: tsrecv_tot, tnrecv_tot

      integer :: tdsend(nb), tusend(nb)
      integer :: tdrecv(nb), turecv(nb)
      integer :: tdsend_acm(nb+1), tusend_acm(nb+1)
      integer :: tdrecv_acm(nb+1), turecv_acm(nb+1), tduacm(nb+1)
      integer :: tdsend_tot, tusend_tot
      integer :: tdrecv_tot, turecv_tot

      integer(RP_MP) :: n, n2, n3, i, j, k
      integer :: id
      integer :: t, nst, nen
      logical :: do_pack(2)  ! option for packing
      logical :: use_sbuf(2) ! option for unpacking
      logical :: do_copy_buffer = .false. ! option for debug
      integer :: recv_acm(2)
      real(RP_MP) :: edge(2), offset(2)

      integer :: ISB, IEB, JSB, JEB
      real(RP) :: SFLX_rainB(IS:IE,JS:JE)
      real(RP) :: iareaB(IS:IE,JS:JE)

      integer :: kb, ib, jb, nbx2, nby2, nbz2, nb2
      integer :: kblock, iblock, jblock
      integer :: iloop

      tag = 0

      ! X-direction

      if( PRC_NUM_X * PRC_NUM_XL >= 2 .or. nbx > 1) then

         ! do blocking to save memory of working arrays
         kblock=particle(pid)%nbz_bx
         jblock=particle(pid)%nby_bx

         do kb = 1, nbz, kblock
         do jb = 1, nby, jblock

            call PROF_rapstart('comm_query_num', 3)

            nbz2 = min(kb+kblock-1,nbz) - kb + 1
            nby2 = min(jb+jblock-1,nby) - jb + 1
            nb2 = nbx*nby2*nbz2

            twsend(1:nb2) = 0
            tesend(1:nb2) = 0
            twrecv(1:nb2) = 0
            terecv(1:nb2) = 0

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               edge(1) = -QG*( (IE-IS+1)/2 ) -1
               edge(2) =  QG*( (IE-IS+2)/2 )

               call COMM_particle_packed_list_dim( &
                  sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), &
                  twsend(n2), tesend(n2) )

            enddo
            enddo
            enddo

            call COMM_particle_query_num( nbz2*nby2, twsend(1:nbz2*nby2), tesend(nb2-nbz2*nby2+1:nb2), "X", & ! in
               twrecv(1:nbz2*nby2), terecv(nb2-nbz2*nby2+1:nb2) ) ! out

            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n3  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sdvnum(n) = sdvnum(n) - ( twsend(n3) + tesend(n3) ) ! outflow
               if(i/=1) then
                  n2  = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
                  twrecv(n3) = tesend(n2)
               endif
               if(i/=nbx) then
                  n2  = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
                  terecv(n3) = twsend(n2)
               endif
               sdvnum(n) = sdvnum(n) + ( twrecv(n3) + terecv(n3) ) ! inflow

            enddo
            enddo
            enddo

            twsend_tot = sum(twsend(1:nb2))
            tesend_tot = sum(tesend(1:nb2))

            twrecv_tot = sum(twrecv(1:nb2))
            terecv_tot = sum(terecv(1:nb2))

            ! error handling
            n2=-1
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)
               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
                  n2 = n
               endif
            enddo
            enddo
            enddo
            if( n2 >= 1 ) then
               LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
               call PRC_abort
            endif

            if( twsend_tot > particle(pid)%buffer_size .or. tesend_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", twsend_tot, tesend_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            if( twrecv_tot > particle(pid)%buffer_size .or. terecv_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", twrecv_tot, terecv_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            twsend_acm(1)=1
            tesend_acm(1)=1
            do n = 2, nb2+1
               twsend_acm(n) = twsend_acm(n-1) + twsend(n-1)
               tesend_acm(n) = tesend_acm(n-1) + tesend(n-1)
            enddo

            twrecv_acm(1)=1
            terecv_acm(1)=1
            tweacm(1)=1
            do n = 2, nb2+1
               twrecv_acm(n) = twrecv_acm(n-1) + twrecv(n-1)
               terecv_acm(n) = terecv_acm(n-1) + terecv(n-1)
               tweacm(n) = tweacm(n-1) + twrecv(n-1) + terecv(n-1)
            enddo

            call PROF_rapend('comm_query_num', 3)

            do iloop = 1, nloop

            call PROF_rapstart('packing', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1
               do_pack(1:2) = .true.

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  edge(1) = -QG*( (IE-IS+1)/2 ) -1
                  edge(2) =  QG*( (IE-IS+2)/2 )
                  call COMM_particle_packed_list( &
                     sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), twsend(n2), tesend(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1) )

                  offset(1) =  QG*( (IE-IS+1) )
                  offset(2) = -QG*( (IE-IS+1) )
                  call COMM_particle_pack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, sd_ri(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, sd_rk(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, sd_rj(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_MULT, &
                     sdnum_t, sd_n(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_RADI, &
                     sdnum_t, sd_r(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
               endif

               do id = 1, MAX_SPEC_AERO

                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, sd_asl(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_ID, &
                        sdnum_t, sdtrackid%id(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, sdtrackid%irank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, sdtrackid%prank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('packing', 3)

            call PROF_rapstart('comm_particle', 3)

            call COMM_particle(pid,nb2,nbx,nby2*nbz2,twsend(1:nb2),tesend(1:nb2),twrecv(1:nb2),terecv(1:nb2), "X", nocv(:,iloop), do_copy_buffer)

            call PROF_rapend('comm_particle', 3)

            call PROF_rapstart('unpacking', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               use_sbuf(1:2) = .false.
               recv_acm(1) = twrecv_acm(n2)
               recv_acm(2) = terecv_acm(n2)

               if( .not. do_copy_buffer) then
                  if(i>=2) then
                     n3 = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
                     use_sbuf(1) = .true.
                     recv_acm(1) = tesend_acm(n3)
                  endif
                  if(i<=nbx-1) then
                     n3 = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
                     use_sbuf(2) = .true.
                     recv_acm(2) = twsend_acm(n3)
                  endif
               endif

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_accepted_list( sdnum_t, twrecv(n2), terecv(n2), sd_ri(sst_t:sen_t), &
                     ilist3(tweacm(n2):tweacm(n2+1)-1) )
               endif

               if(twrecv(n2)+terecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tweacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen_t = sst_t + sdnum_t - 1

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_ri(sst_t:sen_t) )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_rk(sst_t:sen_t) )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_rj(sst_t:sen_t) )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_MULT, &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_n(sst_t:sen_t) )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_RADI, &
                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                     sd_r(sst_t:sen_t) )
               endif

               do id = 1, MAX_SPEC_AERO
                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sd_asl(sst_t:sen_t) )
                  endif
               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_ID, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%id(sst_t:sen_t) )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%irank(sst_t:sen_t) )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist3(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
                        sdtrackid%prank(sst_t:sen_t) )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('unpacking', 3)

            enddo ! iloop

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do i = 1, nbx
            do k = kb, min(kb+kblock-1,nbz)
            do j = jb, min(jb+jblock-1,nby)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2

               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               if(twrecv(n2)+terecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tweacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen2(n) = sst_t + sdnum_t - 1
               sen_t = sen2(n)

            enddo
            enddo
            enddo

         enddo
         enddo

      else

         !$omp parallel &
         !$omp private(t,n,i, nst,nen, edge)

         t=1
         !$ t = omp_get_thread_num()  + 1

         ! sdnum
         nst = sd_num/nt*(t-1) + 1
         if( t==nt ) then
            nen = sd_num
         else
            nen = sd_num/nt*t
         endif

         do n = nst, nen
            if( sd_ri(n) == INVALID ) cycle

            edge(1) = -QG*( (IE-IS+1)/2 ) -1
            edge(2) =  QG*( (IE-IS+2)/2 )

            i = sd_ri(n)

            if( i >= edge(2) ) then
               sd_ri(n) = sd_ri(n) - QG*( (IE-IS+1) )
            else if( i <= edge(1) ) then
               sd_ri(n) = sd_ri(n) + QG*( (IE-IS+1) )
            end if
         end do

         !$omp end parallel

      endif

      ! Y-direction

      if( PRC_NUM_Y * PRC_NUM_YL >= 2 .or. nby > 1) then

         ! do blocking to save memory of working arrays
         kblock=particle(pid)%nbz_by
         iblock=particle(pid)%nbx_by

         do kb = 1, nbz, kblock
         do ib = 1, nbx, iblock

            call PROF_rapstart('comm_query_num', 3)

            nbz2 = min(kb+kblock-1,nbz) - kb + 1
            nbx2 = min(ib+iblock-1,nbx) - ib + 1
            nb2 = nbx2*nby*nbz2

            tssend(1:nb2) = 0
            tnsend(1:nb2) = 0
            tsrecv(1:nb2) = 0
            tnrecv(1:nb2) = 0

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               edge(1) = -QG*( (JE-JS+1)/2 ) -1
               edge(2) =  QG*( (JE-JS+2)/2 )
               call COMM_particle_packed_list_dim( &
                  sdnum_t, sd_rj(sst_t:sen_t), edge(1) , edge(2), &
                  tssend(n2), tnsend(n2) )

            enddo
            enddo
            enddo

            call COMM_particle_query_num( nbz2*nbx2, tssend(1:nbz2*nbx2), tnsend(nb2-nbz2*nbx2+1:nb2), "Y", & ! in
               tsrecv(1:nbz2*nbx2), tnrecv(nb2-nbz2*nbx2+1:nb2) ) ! out

            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n3  = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sdvnum(n) = sdvnum(n) - ( tssend(n3) + tnsend(n3) ) ! outflow
               if(j/=1) then
                  n2 = i  - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
                  tsrecv(n3) = tnsend(n2)
               endif
               if(j/=nby) then
                  n2 = i  - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
                  tnrecv(n3) = tssend(n2)
               endif
               sdvnum(n) = sdvnum(n) + ( tsrecv(n3) + tnrecv(n3) ) ! inflow

            enddo
            enddo
            enddo

            tssend_tot = sum(tssend(1:nb2))
            tnsend_tot = sum(tnsend(1:nb2))

            tsrecv_tot = sum(tsrecv(1:nb2))
            tnrecv_tot = sum(tnrecv(1:nb2))

            ! error handling
            n2=-1
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)
               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
                  n2 = n
               endif
            enddo
            enddo
            enddo
            if( n2 >= 1 ) then
               LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
               call PRC_abort
            endif

            if( tssend_tot > particle(pid)%buffer_size .or. tnsend_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", tssend_tot, tnsend_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            if( tsrecv_tot > particle(pid)%buffer_size .or. tnrecv_tot > particle(pid)%buffer_size ) then
               LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=", tsrecv_tot, tnrecv_tot, ", limit=", particle(pid)%buffer_size
               call PRC_abort
            end if

            tssend_acm(1)=1
            tnsend_acm(1)=1
            do n = 2, nb2+1
               tssend_acm(n) = tssend_acm(n-1) + tssend(n-1)
               tnsend_acm(n) = tnsend_acm(n-1) + tnsend(n-1)
            enddo

            tsrecv_acm(1)=1
            tnrecv_acm(1)=1
            tsnacm(1)=1
            do n = 2, nb2+1
               tsrecv_acm(n) = tsrecv_acm(n-1) + tsrecv(n-1)
               tnrecv_acm(n) = tnrecv_acm(n-1) + tnrecv(n-1)
               tsnacm(n) = tsnacm(n-1) + tsrecv(n-1) + tnrecv(n-1)
            enddo

            call PROF_rapend('comm_query_num', 3)

            do iloop = 1, nloop

            call PROF_rapstart('packing', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1
               do_pack(1:2) = .true.

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  edge(1) = -QG*( (JE-JS+1)/2 ) -1
                  edge(2) =  QG*( (JE-JS+2)/2 )
                  call COMM_particle_packed_list( &
                     sdnum_t, sd_rj(sst_t:sen_t), edge(1), edge(2), tssend(n2), tnsend(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1) )

                  offset(1) =  QG*( (JE-JS+1) )
                  offset(2) = -QG*( (JE-JS+1) )
                  call COMM_particle_pack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, sd_rj(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, sd_rk(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  offset(1) = 0
                  offset(2) = 0
                  call COMM_particle_pack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, sd_ri(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_MULT, &
                     sdnum_t, sd_n(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_RADI, &
                     sdnum_t, sd_r(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
               endif

               do id = 1, MAX_SPEC_AERO

                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, sd_asl(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_ID, &
                        sdnum_t, sdtrackid%id(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, sdtrackid%irank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_pack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, sdtrackid%prank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('packing', 3)

            ! communication
            call PROF_rapstart('comm_particle', 3)

            call COMM_particle(pid,nb2,nby,nbx2*nbz2,tssend(1:nb2),tnsend(1:nb2),tsrecv(1:nb2),tnrecv(1:nb2), "Y", nocv(:,iloop), do_copy_buffer)

            call PROF_rapend('comm_particle', 3)

            call PROF_rapstart('unpacking', 3)

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               use_sbuf(1:2) = .false.
               recv_acm(1) = tsrecv_acm(n2)
               recv_acm(2) = tnrecv_acm(n2)

               if(.not. do_copy_buffer) then
                  if(j>=2) then
                     n3 = i - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
                     use_sbuf(1) = .true.
                     recv_acm(1) = tnsend_acm(n3)
                  endif
                  if(j<=nby-1) then
                     n3 = i - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
                     use_sbuf(2) = .true.
                     recv_acm(2) = tssend_acm(n3)
                  endif
               endif

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_accepted_list( sdnum_t, tsrecv(n2), tnrecv(n2), sd_rj(sst_t:sen_t), &
                     ilist3(tsnacm(n2):tsnacm(n2+1)-1) )
               endif

               if(tsrecv(n2)+tnrecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tsnacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen_t = sst_t + sdnum_t - 1

               if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(1), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_rj(sst_t:sen_t) )
               endif

               if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(2), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_rk(sst_t:sen_t) )
               endif

               if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_POS(3), &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_ri(sst_t:sen_t) )
               endif

               if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_MULT, &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_n(sst_t:sen_t) )
               endif

               if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_RADI, &
                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                     sd_r(sst_t:sen_t) )
               endif

               do id = 1, MAX_SPEC_AERO
                  if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id)==iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_AERO(id), &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sd_asl(sst_t:sen_t) )
                  endif
               enddo

               if( SDM_FLAG_tracking ) then

                  if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_ID, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%id(sst_t:sen_t) )
                  endif

                  if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_IRANK, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%irank(sst_t:sen_t) )
                  endif

                  if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                     call COMM_particle_unpack( &
                        pid, I_SD_PRANK, &
                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist3(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
                        sdtrackid%prank(sst_t:sen_t) )
                  endif

               endif

            enddo
            enddo
            enddo

            call PROF_rapend('unpacking', 3)

            enddo ! iloop

            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
            do j = 1, nby
            do k = kb, min(kb+kblock-1,nbz)
            do i = ib, min(ib+iblock-1,nbx)

               n  = i + (j-1)*nbx + (k-1)*nbx*nby
               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
               sst_t = sst(n)
               sen_t = sen(n)
               sdnum_t = sen_t - sst_t + 1

               if(tsrecv(n2)+tnrecv(n2)>0) then
                  sdnum_t = max(sen2(n)-sst_t+1, ilist3(tsnacm(n2+1)-1) )
               else
                  sdnum_t = sen2(n)-sst_t+1
               endif
               sen2(n) = sst_t + sdnum_t - 1
               sen_t = sen2(n)

            enddo
            enddo
            enddo

         enddo
         enddo

      else if( PRC_NUM_Y * PRC_NUM_YL ==1 ) then

         !$omp parallel &
         !$omp private(t,n,i,nst,nen,edge)

         t=1
         !$ t = omp_get_thread_num()  + 1

         ! sdnum
         nst = sd_num/nt*(t-1) + 1
         if( t==nt ) then
            nen = sd_num
         else
            nen = sd_num/nt*t
         endif

         do n = nst, nen
            if( sd_rj(n) == INVALID ) cycle

            edge(1) = -QG*( (JE-JS+1)/2 ) -1
            edge(2) =  QG*( (JE-JS+2)/2 )

            i = sd_rj(n)

            if( i >= edge(2) ) then
               sd_rj(n) = sd_rj(n) - QG*( (JE-JS+1) )
            else if( i <= edge(1) ) then
               sd_rj(n) = sd_rj(n) + QG*( (JE-JS+1) )
            end if
         end do

         !$omp end parallel

      end if

      ! Z-direction

      ! do blocking to save memory of working arrays
      iblock=particle(pid)%nbx_bz
      jblock=particle(pid)%nby_bz

      do jb = 1, nby, jblock
      do ib = 1, nbx, iblock

         call PROF_rapstart('comm_query_num', 3)

         nbx2 = min(ib+iblock-1,nbx) - ib + 1
         nby2 = min(jb+jblock-1,nby) - jb + 1
         nb2 = nbx2*nby2*nbz

         tdsend(1:nb2) = 0
         tusend(1:nb2) = 0
         tdrecv(1:nb2) = 0
         turecv(1:nb2) = 0

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            edge(1) = -QG*( (KE-KS+1)/2 ) -1
            edge(2) =  QG*( (KE-KS+2)/2 )
            call COMM_particle_packed_list_dim( &
               sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), &
               tdsend(n2), tusend(n2) )

         enddo
         enddo
         enddo

         !call COMM_particle_query_num( nbx*nby, tdsend(1:nbx*nby), tusend(nb-nbx*nby+1:nb), "Z", & ! in
         !   tdrecv(1:nbx*nby), turecv(nb-nbx*nby+1:nb) ) ! out

         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n3  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sdvnum(n) = sdvnum(n) - ( tdsend(n3) + tusend(n3) ) ! outflow
            if(k==1) then
               tdrecv(n3) = 0
            else
               n2 = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
               tdrecv(n3) = tusend(n2)
            endif
            if(k==nbz) then
               turecv(n3) = 0
            else
               n2 = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
               turecv(n3) = tdsend(n2)
            endif
            sdvnum(n) = sdvnum(n) + ( tdrecv(n3) + turecv(n3) ) ! inflow

         enddo
         enddo
         enddo

         tdsend_tot = sum(tdsend(1:nb2))
         tusend_tot = sum(tusend(1:nb2))

         tdrecv_tot = sum(tdrecv(1:nb2))
         turecv_tot = sum(turecv(1:nb2))

         ! error handling
         n2=-1
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)
            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            if( sdvnum(n) > sen(n) - sst(n) + 1 ) then
               n2 = n
            endif
         enddo
         enddo
         enddo
         if( n2 >= 1 ) then
            LOG_ERROR("SDM_boundary",*) 'Extra buffer for particle data is not enough: block id=',n2,", num=",sdvnum(n2),", limit=",sen(n2)-sst(n2) + 1
            call PRC_abort
         endif

         if( tdsend_tot > particle(pid)%buffer_size .or. tusend_tot > particle(pid)%buffer_size ) then
            LOG_ERROR("SDM_boundary",*) 'Buffer for data movement is not enough: block id=',n2, ", num=",  tdsend_tot, tusend_tot, ", limit=", particle(pid)%buffer_size
            call PRC_abort
         end if

         !if( tdrecv_tot > particle(pid)%buffer_size .or. turecv_tot > particle(pid)%buffer_size ) then
         !   LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
         !   call PRC_abort
         !end if

         tdsend_acm(1)=1
         tusend_acm(1)=1
         do n = 2, nb2+1
            tdsend_acm(n) = tdsend_acm(n-1) + tdsend(n-1)
            tusend_acm(n) = tusend_acm(n-1) + tusend(n-1)
         enddo

         tdrecv_acm(1)=1
         turecv_acm(1)=1
         tduacm(1)=1
         do n = 2, nb2+1
            tdrecv_acm(n) = tdrecv_acm(n-1) + tdrecv(n-1)
            turecv_acm(n) = turecv_acm(n-1) + turecv(n-1)
            tduacm(n) = tduacm(n-1) + tdrecv(n-1) + turecv(n-1)
         enddo

         call PROF_rapend('comm_query_num', 3)

         do iloop = 1, nloop

         call PROF_rapstart('packing', 3)

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2

            sst_t = sst(n)
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1
            do_pack(1:2) = .true.
            if(k==1) then
               do_pack(1) = .false.
            endif
            if(k==nbz) then
               do_pack(2) = .false.
            endif

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               edge(1) = -QG*( (KE-KS+1)/2 ) -1
               edge(2) =  QG*( (KE-KS+2)/2 )
               call COMM_particle_packed_list( &
                  sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), tdsend(n2), tusend(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1) )

               if( k==1 ) then
                  call sdm_lower_boundary(sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), &
                     sd_rk(sst_t:sen_t) )
               endif
               if( k == nbz ) then
                  call sdm_upper_boundary(sdnum_t, tusend(n2), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), &
                     sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t) )
               endif

               offset(1) =  QG*( (KE-KS+1) )
               offset(2) = -QG*( (KE-KS+1) )
               call COMM_particle_pack( &
                  pid, I_SD_POS(1), &
                  sdnum_t, sd_rk(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
               offset(1) = 0
               offset(2) = 0
               call COMM_particle_pack( &
                  pid, I_SD_POS(2), &
                  sdnum_t, sd_ri(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
               offset(1) = 0
               offset(2) = 0
               call COMM_particle_pack( &
                  pid, I_SD_POS(3), &
                  sdnum_t, sd_rj(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
            endif

            if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
               call COMM_particle_pack( &
                  pid, I_SD_MULT, &
                  sdnum_t, sd_n(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
            endif

            if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
               call COMM_particle_pack( &
                  pid, I_SD_RADI, &
                  sdnum_t, sd_r(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
            endif

            do id = 1, MAX_SPEC_AERO

               if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_AERO(id), &
                     sdnum_t, sd_asl(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

            enddo

            if( SDM_FLAG_tracking ) then

               if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_ID, &
                     sdnum_t, sdtrackid%id(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_IRANK, &
                     sdnum_t, sdtrackid%irank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

               if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                  call COMM_particle_pack( &
                     pid, I_SD_PRANK, &
                     sdnum_t, sdtrackid%prank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
               endif

            endif

         enddo
         enddo
         enddo

         call PROF_rapend('packing', 3)

         !call PROF_rapstart('comm_particle', 3)
         !call COMM_particle(pid,nb,nbz,nbx*nby,tdsend,tusend,tdrecv,turecv, "Z", do_copy_buffer)
         !call PROF_rapend('comm_particle', 3)

         if( MP_do_precipitation .AND. DO_COMM_pos(1) == iloop ) then

            !$omp parallel do collapse(2) &
            !$omp private(n, n2, t, sst_t, sen_t, sdnum_t, ISB, IEB, JSB, JEB, i, j) &
            !$omp private(iareaB, SFLX_rainB)
            do j = jb, min(jb+jblock-1,nby)
            do i = ib, min(ib+iblock-1,nbx)
               n = i + (j-1)*nbx
               n2 = i - ib + 1 + (j-jb)*nbx2

               sst_t = sst(n)
               sen_t = sen2(n)
               sdnum_t = sen_t - sst_t + 1

               ISB = ISBA(n)
               IEB = IEBA(n)
               JSB = JSBA(n)
               JEB = JEBA(n)

               iareaB(:,:) = iarea(ISB:IEB,JSB:JEB)

               call sdm_sd2prec( IS, IE, JS, JE, iareaB(:,:), dt,                 & ! [IN]
                  sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), & ! [IN]
                  sd_n(sst_t:sen_t), sd_r(sst_t:sen_t),                           & ! [IN]
                  sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),                         & ! [INOUT]
                  SFLX_rainB(:,:) )                                                 ! [OUT]

               SFLX_rain(ISB:IEB,JSB:JEB) = SFLX_rainB(:,:)

            enddo
            enddo

         endif

         call PROF_rapstart('unpacking', 3)

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen(n)
            sdnum_t = sen_t - sst_t + 1

            use_sbuf(1:2) = .false.
            recv_acm(1) = tdrecv_acm(n2)
            recv_acm(2) = turecv_acm(n2)

            if(.not. do_copy_buffer) then
               if(k>=2) then
                  n3  = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
                  use_sbuf(1) = .true.
                  recv_acm(1) = tusend_acm(n3)
               endif
               if(k<=nbz-1) then
                  n3  = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
                  use_sbuf(2) = .true.
                  recv_acm(2) = tdsend_acm(n3)
               endif
            endif

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               call COMM_particle_accepted_list( &
                  sdnum_t, tdrecv(n2), turecv(n2), sd_rk(sst_t:sen_t), &
                  ilist3(tduacm(n2):tduacm(n2+1)-1) )
            endif

            if(tdrecv(n2)+turecv(n2)>0) then
               sdnum_t = max(sen2(n)-sst_t+1, ilist3(tduacm(n2+1)-1) )
            else
               sdnum_t = sen2(n)-sst_t+1
            endif
            sen_t = sst_t + sdnum_t - 1

            if( I_SD_POS(1) > 0 .AND. DO_COMM_pos(1) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(1), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_rk(sst_t:sen_t) )
            endif

            if( I_SD_POS(2) > 0 .AND. DO_COMM_pos(2) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(2), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_ri(sst_t:sen_t) )
            endif

            if( I_SD_POS(3) > 0 .AND. DO_COMM_pos(3) == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_POS(3), &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_rj(sst_t:sen_t) )
            endif

            if( I_SD_MULT > 0 .AND. DO_COMM_mult == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_MULT, &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_n(sst_t:sen_t) )
            endif

            if( I_SD_RADI > 0 .AND. DO_COMM_rad == iloop ) then
               call COMM_particle_unpack( &
                  pid, I_SD_RADI, &
                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                  sd_r(sst_t:sen_t) )
            endif

            do id = 1, MAX_SPEC_AERO
               if( I_SD_AERO(id) > 0 .AND. DO_COMM_aero(id) == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_AERO(id), &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sd_asl(sst_t:sen_t) )
               endif
            enddo

            if( SDM_FLAG_tracking ) then

               if( I_SD_ID > 0 .AND. DO_COMM_id == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_ID, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%id(sst_t:sen_t) )
               endif

               if( I_SD_IRANK > 0 .AND. DO_COMM_irank == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_IRANK, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%irank(sst_t:sen_t) )
               endif

               if( I_SD_PRANK > 0 .AND. DO_COMM_prank == iloop ) then
                  call COMM_particle_unpack( &
                     pid, I_SD_PRANK, &
                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist3(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
                     sdtrackid%prank(sst_t:sen_t) )
               endif

            endif

         enddo
         enddo
         enddo

         call PROF_rapend('unpacking', 3)

         enddo ! iloop

         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
         !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, offset)
         do k = 1, nbz
         do j = jb, min(jb+jblock-1,nby)
         do i = ib, min(ib+iblock-1,nbx)

            n  = i + (j-1)*nbx + (k-1)*nbx*nby
            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
            sst_t = sst(n)
            sen_t = sen(n)
            sdnum_t = sen_t - sst_t + 1

            if(tdrecv(n2)+turecv(n2)>0) then
               sdnum_t = max(sen2(n)-sst_t+1, ilist3(tduacm(n2+1)-1) )
            else
               sdnum_t = sen2(n)-sst_t+1
            endif
            sen2(n) = sst_t + sdnum_t - 1
            sen_t = sen2(n)

            do n3 = sen_t, sst(n), -1
               if( sd_rk(n3) /= INVALID ) then
                  sen2(n) = n3
                  exit
               endif
            enddo
            sen_t = sen2(n)
            sdnum_t = sen_t - sst_t + 1

            call get_particle_cell_index( KE+ KS-1, KS, KE, IE+IS-1, IS, IE, JE+JS-1, JS, JE, & ! [IN]
               sdnum_t, sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),           & ! [IN]
               idx(sst_t:sen_t) ) ! [OUT]

         enddo
         enddo
         enddo

      enddo
      enddo

      return
   end subroutine sdm_boundary_rp

!!$   !----------------------------------------------------------------------------
!!$   subroutine sdm_boundary_rp( &
!!$      pid, &
!!$      KS, KE, IS, IE, JS, JE, &
!!$      sd_num,sd_numasl, &
!!$      nb, nbz, nbx, nby, sst, sen, &
!!$      SDM_FLAG_tracking, &
!!$      MP_do_precipitation, &
!!$      IA1, JA1, ISBA, IEBA, JSBA, JEBA, iarea, dt, &
!!$      sen2, &
!!$      sd_rk, sd_ri,sd_rj, &
!!$      sd_n, sd_r,sd_asl,sdtrackid, idx, SFLX_rain )
!!$      use scale_prc, only:  &
!!$         PRC_abort
!!$      use scale_prc_cartesC, only: &
!!$         PRC_NUM_X,   &
!!$         PRC_NUM_Y,   &
!!$         PRC_NUM_XL,  &
!!$         PRC_NUM_YL
!!$      use m_sdm_common, only: &
!!$         RP_MP, &
!!$         IP_ND, &
!!$         IP_IDX, &
!!$         INVALID, tracking_id,MAX_SPEC_AERO
!!$      use m_sdm_idutil, only: &
!!$         get_particle_cell_index
!!$      use m_sdm_sd2fluid, only: &
!!$         sdm_sd2prec
!!$
!!$      integer, intent(in) :: pid
!!$      integer, intent(in) :: KS, KE
!!$      integer, intent(in) :: IS, IE
!!$      integer, intent(in) :: JS, JE
!!$      integer, intent(in) :: sd_num
!!$      integer, intent(in) :: sd_numasl
!!$      integer, intent(in) :: nb ! number of blocks
!!$      integer, intent(in) :: nbz, nbx, nby
!!$      integer, intent(in) :: sst(nb)
!!$      integer, intent(in) :: sen(nb)
!!$      logical, intent(in) :: SDM_FLAG_tracking
!!$      logical, intent(in) :: MP_do_precipitation
!!$      integer, intent(in) :: IA1, JA1
!!$      integer, intent(in) :: ISBA(nb), IEBA(nb)
!!$      integer, intent(in) :: JSBA(nb), JEBA(nb)
!!$      real(DP), intent(in) :: dt
!!$      real(RP), intent(in) :: iarea(IA1, JA1)
!!$      integer, intent(inout) :: sen2(nb)
!!$      real(RP_MP), intent(inout) :: sd_rk(1:sd_num)
!!$      real(RP_MP), intent(inout) :: sd_ri(1:sd_num)
!!$      real(RP_MP), intent(inout) :: sd_rj(1:sd_num)
!!$      integer(IP_ND), intent(inout) :: sd_n(1:sd_num)
!!$      real(RP_MP), intent(inout) :: sd_r(1:sd_num)
!!$      real(RP_MP), intent(inout) :: sd_asl(1:sd_num*sd_numasl)
!!$      type(tracking_id), intent(inout) :: sdtrackid
!!$      integer(IP_IDX), intent(out) :: idx(1:sd_num)
!!$      real(RP), intent(out) :: SFLX_rain(IA1,JA1)
!!$
!!$      integer :: ilist1(particle(pid)%buffer_size), ilist2(particle(pid)%buffer_size)
!!$
!!$      integer :: sdnum_t, sst_t, sen_t
!!$
!!$      integer :: twsend(nb), tesend(nb)
!!$      integer :: twrecv(nb), terecv(nb)
!!$      integer :: twsend_acm(nb+1), tesend_acm(nb+1)
!!$      integer :: twrecv_acm(nb+1), terecv_acm(nb+1), tweacm(nb+1)
!!$      integer :: twsend_tot, tesend_tot
!!$      integer :: twrecv_tot, terecv_tot
!!$
!!$      integer :: tssend(nb), tnsend(nb)
!!$      integer :: tsrecv(nb), tnrecv(nb)
!!$      integer :: tssend_acm(nb+1), tnsend_acm(nb+1)
!!$      integer :: tsrecv_acm(nb+1), tnrecv_acm(nb+1), tsnacm(nb+1)
!!$      integer :: tssend_tot, tnsend_tot
!!$      integer :: tsrecv_tot, tnrecv_tot
!!$
!!$      integer :: tdsend(nb), tusend(nb)
!!$      integer :: tdrecv(nb), turecv(nb)
!!$      integer :: tdsend_acm(nb+1), tusend_acm(nb+1)
!!$      integer :: tdrecv_acm(nb+1), turecv_acm(nb+1), tduacm(nb+1)
!!$      integer :: tdsend_tot, tusend_tot
!!$      integer :: tdrecv_tot, turecv_tot
!!$
!!$      integer :: n, n2, n3, i, j, k
!!$      integer :: id
!!$      integer :: t, nst, nen
!!$      logical :: do_pack(2)  ! option for packing
!!$      logical :: use_sbuf(2) ! option for unpacking
!!$      logical :: do_copy_buffer = .false. ! option for debug
!!$      integer :: recv_acm(2)
!!$      integer :: edge(2), offset(2)
!!$
!!$      integer :: ISB, IEB, JSB, JEB
!!$      real(RP) :: SFLX_rainB(IS:IE,JS:JE)
!!$      real(RP) :: iareaB(IS:IE,JS:JE)
!!$
!!$      integer :: kb, ib, jb, nbx2, nby2, nbz2, nb2
!!$      integer :: kblock, iblock, jblock
!!$
!!$      tag = 0
!!$
!!$      ! X-direction
!!$
!!$      if( PRC_NUM_X * PRC_NUM_XL >= 2 .or. nbx > 1) then
!!$
!!$         ! do blocking to save memory of working arrays
!!$         kblock=particle(pid)%nbz_bx
!!$         jblock=particle(pid)%nby_bx
!!$
!!$         do kb = 1, nbz, kblock
!!$         do jb = 1, nby, jblock
!!$
!!$            call PROF_rapstart('comm_query_num', 3)
!!$
!!$            nbz2 = min(kb+kblock-1,nbz) - kb + 1
!!$            nby2 = min(jb+jblock-1,nby) - jb + 1
!!$            nb2 = nbx*nby2*nbz2
!!$
!!$            twsend(1:nb2) = 0
!!$            tesend(1:nb2) = 0
!!$            twrecv(1:nb2) = 0
!!$            terecv(1:nb2) = 0
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
!!$            do i = 1, nbx
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do j = jb, min(jb+jblock-1,nby)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$               n2 = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen2(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$
!!$               edge(1) = IS-1
!!$               edge(2) = IE+1
!!$
!!$               call COMM_particle_packed_list_dim( &
!!$                  sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), &
!!$                  twsend(n2), tesend(n2) )
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call COMM_particle_query_num( nbz2*nby2, twsend(1:nbz2*nby2), tesend(nb2-nbz2*nby2+1:nb2), "X", & ! in
!!$               twrecv(1:nbz2*nby2), terecv(nb2-nbz2*nby2+1:nb2) ) ! out
!!$
!!$            do i = 1, nbx
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do j = jb, min(jb+jblock-1,nby)
!!$
!!$               n  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2
!!$               if(i/=1) then
!!$                  n2  = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
!!$                  twrecv(n) = tesend(n2)
!!$               endif
!!$               if(i/=nbx) then
!!$                  n2  = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
!!$                  terecv(n) = twsend(n2)
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            twsend_tot = sum(twsend(1:nb2))
!!$            tesend_tot = sum(tesend(1:nb2))
!!$
!!$            twrecv_tot = sum(twrecv(1:nb2))
!!$            terecv_tot = sum(terecv(1:nb2))
!!$
!!$            if( twsend_tot > particle(pid)%buffer_size .or. tesend_tot > particle(pid)%buffer_size ) then
!!$               LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
!!$               call PRC_abort
!!$            end if
!!$
!!$            if( twrecv_tot > particle(pid)%buffer_size .or. terecv_tot > particle(pid)%buffer_size ) then
!!$               LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
!!$               call PRC_abort
!!$            end if
!!$
!!$            twsend_acm(1)=1
!!$            tesend_acm(1)=1
!!$            do n = 2, nb2+1
!!$               twsend_acm(n) = twsend_acm(n-1) + twsend(n-1)
!!$               tesend_acm(n) = tesend_acm(n-1) + tesend(n-1)
!!$            enddo
!!$
!!$            twrecv_acm(1)=1
!!$            terecv_acm(1)=1
!!$            tweacm(1)=1
!!$            do n = 2, nb2+1
!!$               twrecv_acm(n) = twrecv_acm(n-1) + twrecv(n-1)
!!$               terecv_acm(n) = terecv_acm(n-1) + terecv(n-1)
!!$               tweacm(n) = tweacm(n-1) + twrecv(n-1) + terecv(n-1)
!!$            enddo
!!$
!!$            call PROF_rapend('comm_query_num', 3)
!!$
!!$            call PROF_rapstart('packing', 3)
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
!!$            do i = 1, nbx
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do j = jb, min(jb+jblock-1,nby)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen2(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$               do_pack(1:2) = .true.
!!$
!!$               edge(1) = IS-1
!!$               edge(2) = IE+1
!!$               call COMM_particle_packed_list( &
!!$                  sdnum_t, sd_ri(sst_t:sen_t), edge(1), edge(2), twsend(n2), tesend(n2), &
!!$                  ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1) )
!!$
!!$               if( I_SD_XI > 0 ) then
!!$                  offset(1) = -(IS-1)
!!$                  offset(2) = -(IE+1)
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_XI, &
!!$                     sdnum_t, sd_ri(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_ZK > 0 ) then
!!$                  offset(1) = 0
!!$                  offset(2) = 0
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_ZK, &
!!$                     sdnum_t, sd_rk(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_YJ > 0) then
!!$                  offset(1) = 0
!!$                  offset(2) = 0
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_YJ, &
!!$                     sdnum_t, sd_rj(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_MULT > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_MULT, &
!!$                     sdnum_t, sd_n(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               if( I_SD_RADI > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_RADI, &
!!$                     sdnum_t, sd_r(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                     ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               do id = 1, MAX_SPEC_AERO
!!$
!!$                  if( I_SD_AERO(id) > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_AERO(id), &
!!$                        sdnum_t, sd_asl(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$               enddo
!!$
!!$               if( SDM_FLAG_tracking ) then
!!$
!!$                  if( I_SD_ID > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_ID, &
!!$                        sdnum_t, sdtrackid%id(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$                  if( I_SD_IRANK > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_IRANK, &
!!$                        sdnum_t, sdtrackid%irank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$                  if( I_SD_PRANK > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_PRANK, &
!!$                        sdnum_t, sdtrackid%prank(sst_t:sen_t), twsend(n2), tesend(n2), twsend_acm(n2), tesend_acm(n2), &
!!$                        ilist1(twsend_acm(n2):twsend_acm(n2+1)-1), ilist2(tesend_acm(n2):tesend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call PROF_rapend('packing', 3)
!!$
!!$            call PROF_rapstart('comm_particle', 3)
!!$
!!$            call COMM_particle(pid,nb2,nbx,nby2*nbz2,twsend(1:nb2),tesend(1:nb2),twrecv(1:nb2),terecv(1:nb2), "X", do_copy_buffer)
!!$
!!$            call PROF_rapend('comm_particle', 3)
!!$
!!$            call PROF_rapstart('unpacking', 3)
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
!!$            do i = 1, nbx
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do j = jb, min(jb+jblock-1,nby)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$               n2  = j - jb + 1 + (k-kb)*nby2 + (i-1)*nby2*nbz2
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$
!!$               use_sbuf(1:2) = .false.
!!$               recv_acm(1) = twrecv_acm(n2)
!!$               recv_acm(2) = terecv_acm(n2)
!!$
!!$               if( .not. do_copy_buffer) then
!!$                  if(i>=2) then
!!$                     n3 = j - jb + 1 + (k-kb)*nby2 + (i-2)*nby2*nbz2
!!$                     use_sbuf(1) = .true.
!!$                     recv_acm(1) = tesend_acm(n3)
!!$                  endif
!!$                  if(i<=nbx-1) then
!!$                     n3 = j - jb + 1 + (k-kb)*nby2 + i*nby2*nbz2
!!$                     use_sbuf(2) = .true.
!!$                     recv_acm(2) = twsend_acm(n3)
!!$                  endif
!!$               endif
!!$
!!$               call COMM_particle_accepted_list( sdnum_t, twrecv(n2), terecv(n2), sd_rk(sst_t:sen_t), &
!!$                  ilist1(tweacm(n2):tweacm(n2+1)-1) )
!!$
!!$               if(twrecv(n2)+terecv(n2)>0) then
!!$                  sdnum_t = max(sen2(n)-sst_t+1, ilist1(tweacm(n2+1)-1) )
!!$               else
!!$                  sdnum_t = sen2(n)-sst_t+1
!!$               endif
!!$               sen2(n) = sst_t + sdnum_t - 1
!!$               sen_t = sen2(n)
!!$
!!$               if( I_SD_ZK > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_ZK, &
!!$                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                     sd_rk(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_XI > 0 ) then
!!$                  offset(1) = IE
!!$                  offset(2) = IS
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_XI, &
!!$                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), offset(1), offset(2), use_sbuf, &
!!$                     sd_ri(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_YJ > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_YJ, &
!!$                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                     sd_rj(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_MULT > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_MULT, &
!!$                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                     sd_n(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_RADI > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_RADI, &
!!$                     sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                     sd_r(sst_t:sen_t) )
!!$               endif
!!$
!!$               do id = 1, MAX_SPEC_AERO
!!$                  if( I_SD_AERO(id) > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_AERO(id), &
!!$                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                        sd_asl(sst_t:sen_t) )
!!$                  endif
!!$               enddo
!!$
!!$               if( SDM_FLAG_tracking ) then
!!$
!!$                  if( I_SD_ID > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_ID, &
!!$                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%id(sst_t:sen_t) )
!!$                  endif
!!$
!!$                  if( I_SD_IRANK > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_IRANK, &
!!$                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%irank(sst_t:sen_t) )
!!$                  endif
!!$
!!$                  if( I_SD_PRANK > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_PRANK, &
!!$                        sdnum_t, twrecv(n2), terecv(n2), recv_acm(1), recv_acm(2), ilist1(tweacm(n2):tweacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%prank(sst_t:sen_t) )
!!$                  endif
!!$
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call PROF_rapend('unpacking', 3)
!!$
!!$         enddo
!!$         enddo
!!$
!!$      else
!!$
!!$         !$omp parallel &
!!$         !$omp private(t,n,i, nst,nen)
!!$
!!$         t=1
!!$         !$ t = omp_get_thread_num()  + 1
!!$
!!$         ! sdnum
!!$         nst = sd_num/nt*(t-1) + 1
!!$         if( t==nt ) then
!!$            nen = sd_num
!!$         else
!!$            nen = sd_num/nt*t
!!$         endif
!!$
!!$         do n = nst, nen
!!$            if( sd_ri(n) == INVALID ) cycle
!!$
!!$            i = int(sd_ri(n)) + 1
!!$
!!$            if( i >= IE+1 ) then
!!$               sd_ri(n) = sd_ri(n) - IE+ IS-1
!!$            else if( i <= IS-1 ) then
!!$               call ieee_set_rounding_mode(ieee_down)
!!$               sd_ri(n) = sd_ri(n) - (IS-1) + IE
!!$               call ieee_set_rounding_mode(ieee_nearest)
!!$            end if
!!$         end do
!!$
!!$         !$omp end parallel
!!$
!!$      endif
!!$
!!$      ! Y-direction
!!$
!!$      if( PRC_NUM_Y * PRC_NUM_YL >= 2 .or. nby > 1) then
!!$
!!$         ! do blocking to save memory of working arrays
!!$         kblock=particle(pid)%nbz_by
!!$         iblock=particle(pid)%nbx_by
!!$
!!$         do kb = 1, nbz, kblock
!!$         do ib = 1, nbx, iblock
!!$
!!$            call PROF_rapstart('comm_query_num', 3)
!!$
!!$            nbz2 = min(kb+kblock-1,nbz) - kb + 1
!!$            nbx2 = min(ib+iblock-1,nbx) - ib + 1
!!$            nb2 = nbx2*nby*nbz2
!!$
!!$            tssend(1:nb2) = 0
!!$            tnsend(1:nb2) = 0
!!$            tsrecv(1:nb2) = 0
!!$            tnrecv(1:nb2) = 0
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
!!$            do j = 1, nby
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do i = ib, min(ib+iblock-1,nbx)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen2(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$
!!$               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
!!$               edge(1) = JS-1
!!$               edge(2) = JE+1
!!$               call COMM_particle_packed_list_dim( &
!!$                  sdnum_t, sd_rj(sst_t:sen_t), edge(1) , edge(2), &
!!$                  tssend(n2), tnsend(n2) )
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call COMM_particle_query_num( nbz2*nbx2, tssend(1:nbz2*nbx2), tnsend(nb2-nbz2*nbx2+1:nb2), "Y", & ! in
!!$               tsrecv(1:nbz2*nbx2), tnrecv(nb2-nbz2*nbx2+1:nb2) ) ! out
!!$
!!$            do j = 1, nby
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do i = ib, min(ib+iblock-1,nbx)
!!$
!!$               n  = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
!!$               if(j/=1) then
!!$                  n2 = i  - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
!!$                  tsrecv(n) = tnsend(n2)
!!$               endif
!!$               if(j/=nby) then
!!$                  n2 = i  - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
!!$                  tnrecv(n) = tssend(n2)
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            tssend_tot = sum(tssend(1:nb2))
!!$            tnsend_tot = sum(tnsend(1:nb2))
!!$
!!$            tsrecv_tot = sum(tsrecv(1:nb2))
!!$            tnrecv_tot = sum(tnrecv(1:nb2))
!!$
!!$            if( tssend_tot > particle(pid)%buffer_size .or. tnsend_tot > particle(pid)%buffer_size ) then
!!$               LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
!!$               call PRC_abort
!!$            end if
!!$
!!$            if( tsrecv_tot > particle(pid)%buffer_size .or. tnrecv_tot > particle(pid)%buffer_size ) then
!!$               LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
!!$               call PRC_abort
!!$            end if
!!$
!!$            tssend_acm(1)=1
!!$            tnsend_acm(1)=1
!!$            do n = 2, nb2+1
!!$               tssend_acm(n) = tssend_acm(n-1) + tssend(n-1)
!!$               tnsend_acm(n) = tnsend_acm(n-1) + tnsend(n-1)
!!$            enddo
!!$
!!$            tsrecv_acm(1)=1
!!$            tnrecv_acm(1)=1
!!$            tsnacm(1)=1
!!$            do n = 2, nb2+1
!!$               tsrecv_acm(n) = tsrecv_acm(n-1) + tsrecv(n-1)
!!$               tnrecv_acm(n) = tnrecv_acm(n-1) + tnrecv(n-1)
!!$               tsnacm(n) = tsnacm(n-1) + tsrecv(n-1) + tnrecv(n-1)
!!$            enddo
!!$
!!$            call PROF_rapend('comm_query_num', 3)
!!$
!!$            call PROF_rapstart('packing', 3)
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
!!$            do j = 1, nby
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do i = ib, min(ib+iblock-1,nbx)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen2(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$               do_pack(1:2) = .true.
!!$
!!$               edge(1) = JS-1
!!$               edge(2) = JE+1
!!$               call COMM_particle_packed_list( &
!!$                  sdnum_t, sd_rj(sst_t:sen_t), edge(1), edge(2), tssend(n2), tnsend(n2), &
!!$                  ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1) )
!!$
!!$               if( I_SD_YJ > 0) then
!!$                  offset(1) = -(JS-1)
!!$                  offset(2) = -(JE+1)
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_YJ, &
!!$                     sdnum_t, sd_rj(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_ZK > 0 ) then
!!$                  offset(1) = 0
!!$                  offset(2) = 0
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_ZK, &
!!$                     sdnum_t, sd_rk(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_XI > 0 ) then
!!$                  offset(1) = 0
!!$                  offset(2) = 0
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_XI, &
!!$                     sdnum_t, sd_ri(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$               endif
!!$
!!$               if( I_SD_MULT > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_MULT, &
!!$                     sdnum_t, sd_n(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               if( I_SD_RADI > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_RADI, &
!!$                     sdnum_t, sd_r(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                     ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               do id = 1, MAX_SPEC_AERO
!!$
!!$                  if( I_SD_AERO(id) > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_AERO(id), &
!!$                        sdnum_t, sd_asl(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$               enddo
!!$
!!$               if( SDM_FLAG_tracking ) then
!!$
!!$                  if( I_SD_ID > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_ID, &
!!$                        sdnum_t, sdtrackid%id(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$                  if( I_SD_IRANK > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_IRANK, &
!!$                        sdnum_t, sdtrackid%irank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$                  if( I_SD_PRANK > 0 ) then
!!$                     call COMM_particle_pack( &
!!$                        pid, I_SD_PRANK, &
!!$                        sdnum_t, sdtrackid%prank(sst_t:sen_t), tssend(n2), tnsend(n2), tssend_acm(n2), tnsend_acm(n2), &
!!$                        ilist1(tssend_acm(n2):tssend_acm(n2+1)-1), ilist2(tnsend_acm(n2):tnsend_acm(n2+1)-1), do_pack )
!!$                  endif
!!$
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call PROF_rapend('packing', 3)
!!$
!!$            ! communication
!!$            call PROF_rapstart('comm_particle', 3)
!!$
!!$            call COMM_particle(pid,nb2,nby,nbx2*nbz2,tssend(1:nb2),tnsend(1:nb2),tsrecv(1:nb2),tnrecv(1:nb2), "Y", do_copy_buffer)
!!$
!!$            call PROF_rapend('comm_particle', 3)
!!$
!!$            call PROF_rapstart('unpacking', 3)
!!$
!!$            !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$            !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, edge, offset)
!!$            do j = 1, nby
!!$            do k = kb, min(kb+kblock-1,nbz)
!!$            do i = ib, min(ib+iblock-1,nbx)
!!$
!!$               n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$               n2 = i - ib + 1 + (k-kb)*nbx2 + (j-1)*nbx2*nbz2
!!$               sst_t = sst(n)
!!$               sen_t = sen(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$
!!$               use_sbuf(1:2) = .false.
!!$               recv_acm(1) = tsrecv_acm(n2)
!!$               recv_acm(2) = tnrecv_acm(n2)
!!$
!!$               if(.not. do_copy_buffer) then
!!$                  if(j>=2) then
!!$                     n3 = i - ib + 1 + (k-kb)*nbx2 + (j-2)*nbx2*nbz2
!!$                     use_sbuf(1) = .true.
!!$                     recv_acm(1) = tnsend_acm(n3)
!!$                  endif
!!$                  if(j<=nby-1) then
!!$                     n3 = i - ib + 1 + (k-kb)*nbx2 + j*nbx2*nbz2
!!$                     use_sbuf(2) = .true.
!!$                     recv_acm(2) = tssend_acm(n3)
!!$                  endif
!!$               endif
!!$
!!$               call COMM_particle_accepted_list( sdnum_t, tsrecv(n2), tnrecv(n2), sd_rk(sst_t:sen_t), &
!!$                  ilist1(tsnacm(n2):tsnacm(n2+1)-1) )
!!$
!!$               if(tsrecv(n2)+tnrecv(n2)>0) then
!!$                  sdnum_t = max(sen2(n)-sst_t+1, ilist1(tsnacm(n2+1)-1) )
!!$               else
!!$                  sdnum_t = sen2(n)-sst_t+1
!!$               endif
!!$               sen2(n) = sst_t + sdnum_t - 1
!!$               sen_t = sen2(n)
!!$
!!$               if( I_SD_ZK > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_ZK, &
!!$                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                     sd_rk(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_XI > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_XI, &
!!$                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                     sd_ri(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_YJ > 0 ) then
!!$                  offset(1) = JE
!!$                  offset(2) = JS
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_YJ, &
!!$                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), offset(1), offset(2), use_sbuf, &
!!$                     sd_rj(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_MULT > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_MULT, &
!!$                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                     sd_n(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_RADI > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_RADI, &
!!$                     sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                     sd_r(sst_t:sen_t) )
!!$               endif
!!$
!!$               do id = 1, MAX_SPEC_AERO
!!$                  if( I_SD_AERO(id) > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_AERO(id), &
!!$                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                        sd_asl(sst_t:sen_t) )
!!$                  endif
!!$               enddo
!!$
!!$               if( SDM_FLAG_tracking ) then
!!$
!!$                  if( I_SD_ID > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_ID, &
!!$                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%id(sst_t:sen_t) )
!!$                  endif
!!$
!!$                  if( I_SD_IRANK > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_IRANK, &
!!$                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%irank(sst_t:sen_t) )
!!$                  endif
!!$
!!$                  if( I_SD_PRANK > 0 ) then
!!$                     call COMM_particle_unpack( &
!!$                        pid, I_SD_PRANK, &
!!$                        sdnum_t, tsrecv(n2), tnrecv(n2), recv_acm(1), recv_acm(2), ilist1(tsnacm(n2):tsnacm(n2+1)-1), use_sbuf, &
!!$                        sdtrackid%prank(sst_t:sen_t) )
!!$                  endif
!!$
!!$               endif
!!$
!!$            enddo
!!$            enddo
!!$            enddo
!!$
!!$            call PROF_rapend('unpacking', 3)
!!$
!!$         enddo
!!$         enddo
!!$
!!$      else if( PRC_NUM_Y * PRC_NUM_YL ==1 ) then
!!$
!!$         !$omp parallel &
!!$         !$omp private(t,n,j,nst,nen)
!!$
!!$         t=1
!!$         !$ t = omp_get_thread_num()  + 1
!!$
!!$         ! sdnum
!!$         nst = sd_num/nt*(t-1) + 1
!!$         if( t==nt ) then
!!$            nen = sd_num
!!$         else
!!$            nen = sd_num/nt*t
!!$         endif
!!$
!!$         do n = nst, nen
!!$            if( sd_rj(n) == INVALID ) cycle
!!$
!!$            j = int(sd_rj(n)) + 1
!!$
!!$            if( j >= JE+1 ) then
!!$               sd_rj(n) = sd_rj(n) - JE + JS-1
!!$            else if( j <= JS-1 ) then
!!$               !call ieee_set_rounding_mode(ieee_down)
!!$               sd_rj(n) = sd_rj(n) - (JS-1) + JE
!!$               !call ieee_set_rounding_mode(ieee_nearest)
!!$            end if
!!$         end do
!!$
!!$         !$omp end parallel
!!$
!!$      end if
!!$
!!$      ! Z-direction
!!$
!!$      ! do blocking to save memory of working arrays
!!$      iblock=particle(pid)%nbx_bz
!!$      jblock=particle(pid)%nby_bz
!!$
!!$      do jb = 1, nby, jblock
!!$      do ib = 1, nbx, iblock
!!$
!!$         call PROF_rapstart('comm_query_num', 3)
!!$
!!$         nbx2 = min(ib+iblock-1,nbx) - ib + 1
!!$         nby2 = min(jb+jblock-1,nby) - jb + 1
!!$         nb2 = nbx2*nby2*nbz
!!$
!!$         tdsend(1:nb2) = 0
!!$         tusend(1:nb2) = 0
!!$         tdrecv(1:nb2) = 0
!!$         turecv(1:nb2) = 0
!!$
!!$         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, edge)
!!$         do k = 1, nbz
!!$         do j = jb, min(jb+jblock-1,nby)
!!$         do i = ib, min(ib+iblock-1,nbx)
!!$
!!$            n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
!!$            sst_t = sst(n)
!!$            sen_t = sen2(n)
!!$            sdnum_t = sen_t - sst_t + 1
!!$
!!$            edge(1) = KS-1
!!$            edge(2) = KE+1
!!$            call COMM_particle_packed_list_dim( &
!!$               sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), &
!!$               tdsend(n2), tusend(n2) )
!!$
!!$         enddo
!!$         enddo
!!$         enddo
!!$
!!$         !call COMM_particle_query_num( nbx*nby, tdsend(1:nbx*nby), tusend(nb-nbx*nby+1:nb), "Z", & ! in
!!$         !   tdrecv(1:nbx*nby), turecv(nb-nbx*nby+1:nb) ) ! out
!!$
!!$         do k = 1, nbz
!!$         do j = jb, min(jb+jblock-1,nby)
!!$         do i = ib, min(ib+iblock-1,nbx)
!!$
!!$            n  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
!!$            if(k==1) then
!!$               tdrecv(n) = 0
!!$            else
!!$               n2 = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
!!$               tdrecv(n) = tusend(n2)
!!$            endif
!!$            if(k==nbz) then
!!$               turecv(n) = 0
!!$            else
!!$               n2 = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
!!$               turecv(n) = tdsend(n2)
!!$            endif
!!$
!!$         enddo
!!$         enddo
!!$         enddo
!!$
!!$         tdsend_tot = sum(tdsend(1:nb2))
!!$         tusend_tot = sum(tusend(1:nb2))
!!$
!!$         tdrecv_tot = sum(tdrecv(1:nb2))
!!$         turecv_tot = sum(turecv(1:nb2))
!!$
!!$         if( tdsend_tot > particle(pid)%buffer_size .or. tusend_tot > particle(pid)%buffer_size ) then
!!$            LOG_ERROR("sdm_boundary",*) 'Buffer for data movement is not enough.'
!!$            call PRC_abort
!!$         end if
!!$
!!$         tdsend_acm(1)=1
!!$         tusend_acm(1)=1
!!$         do n = 2, nb2+1
!!$            tdsend_acm(n) = tdsend_acm(n-1) + tdsend(n-1)
!!$            tusend_acm(n) = tusend_acm(n-1) + tusend(n-1)
!!$         enddo
!!$
!!$         tdrecv_acm(1)=1
!!$         turecv_acm(1)=1
!!$         tduacm(1)=1
!!$         do n = 2, nb2+1
!!$            tdrecv_acm(n) = tdrecv_acm(n-1) + tdrecv(n-1)
!!$            turecv_acm(n) = turecv_acm(n-1) + turecv(n-1)
!!$            tduacm(n) = tduacm(n-1) + tdrecv(n-1) + turecv(n-1)
!!$         enddo
!!$
!!$         call PROF_rapend('comm_query_num', 3)
!!$
!!$         call PROF_rapstart('packing', 3)
!!$
!!$         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$         !$omp private(n, n2, i, j, k, sst_t, sen_t, sdnum_t, id, do_pack, edge, offset)
!!$         do k = 1, nbz
!!$         do j = jb, min(jb+jblock-1,nby)
!!$         do i = ib, min(ib+iblock-1,nbx)
!!$
!!$            n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
!!$
!!$            sst_t = sst(n)
!!$            sen_t = sen2(n)
!!$            sdnum_t = sen_t - sst_t + 1
!!$            do_pack(1:2) = .true.
!!$            if(k==1) then
!!$               do_pack(1) = .false.
!!$            endif
!!$            if(k==nbz) then
!!$               do_pack(2) = .false.
!!$            endif
!!$
!!$            edge(1) = KS-1
!!$            edge(2) = KE+1
!!$            call COMM_particle_packed_list( &
!!$               sdnum_t, sd_rk(sst_t:sen_t), edge(1), edge(2), tdsend(n2), tusend(n2), &
!!$               ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1) )
!!$
!!$            if( k==1 ) then
!!$               call sdm_lower_boundary(sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), &
!!$                  sd_rk(sst_t:sen_t) )
!!$            endif
!!$            if( k == nbz ) then
!!$               call sdm_upper_boundary(sdnum_t, tusend(n2), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), &
!!$                  sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t) )
!!$            endif
!!$
!!$            if( I_SD_ZK > 0 ) then
!!$               offset(1) = -(KS-1)
!!$               offset(2) = -(KE+1)
!!$               call COMM_particle_pack( &
!!$                  pid, I_SD_ZK, &
!!$                  sdnum_t, sd_rk(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$            endif
!!$
!!$            if( I_SD_XI > 0 ) then
!!$               offset(1) = 0
!!$               offset(2) = 0
!!$               call COMM_particle_pack( &
!!$                  pid, I_SD_XI, &
!!$                  sdnum_t, sd_ri(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$            endif
!!$
!!$            if( I_SD_YJ > 0 ) then
!!$               offset(1) = 0
!!$               offset(2) = 0
!!$               call COMM_particle_pack( &
!!$                  pid, I_SD_YJ, &
!!$                  sdnum_t, sd_rj(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), offset(1), offset(2), INVALID, do_pack )
!!$            endif
!!$
!!$            if( I_SD_MULT > 0 ) then
!!$               call COMM_particle_pack( &
!!$                  pid, I_SD_MULT, &
!!$                  sdnum_t, sd_n(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$            endif
!!$
!!$            if( I_SD_RADI > 0 ) then
!!$               call COMM_particle_pack( &
!!$                  pid, I_SD_RADI, &
!!$                  sdnum_t, sd_r(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                  ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$            endif
!!$
!!$            do id = 1, MAX_SPEC_AERO
!!$
!!$               if( I_SD_AERO(id) > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_AERO(id), &
!!$                     sdnum_t, sd_asl(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$            enddo
!!$
!!$            if( SDM_FLAG_tracking ) then
!!$
!!$               if( I_SD_ID > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_ID, &
!!$                     sdnum_t, sdtrackid%id(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               if( I_SD_IRANK > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_IRANK, &
!!$                     sdnum_t, sdtrackid%irank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$               if( I_SD_PRANK > 0 ) then
!!$                  call COMM_particle_pack( &
!!$                     pid, I_SD_PRANK, &
!!$                     sdnum_t, sdtrackid%prank(sst_t:sen_t), tdsend(n2), tusend(n2), tdsend_acm(n2), tusend_acm(n2), &
!!$                     ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), ilist2(tusend_acm(n2):tusend_acm(n2+1)-1), do_pack )
!!$               endif
!!$
!!$            endif
!!$
!!$         enddo
!!$         enddo
!!$         enddo
!!$
!!$         call PROF_rapend('packing', 3)
!!$
!!$         !call PROF_rapstart('comm_particle', 3)
!!$         !call COMM_particle(pid,nb,nbz,nbx*nby,tdsend,tusend,tdrecv,turecv, "Z", do_copy_buffer)
!!$         !call PROF_rapend('comm_particle', 3)
!!$
!!$         if( MP_do_precipitation ) then
!!$
!!$            !$omp parallel do collapse(2) &
!!$            !$omp private(n, n2, t, sst_t, sen_t, sdnum_t, ISB, IEB, JSB, JEB, i, j) &
!!$            !$omp private(iareaB, SFLX_rainB)
!!$            do j = jb, min(jb+jblock-1,nby)
!!$            do i = ib, min(ib+iblock-1,nbx)
!!$               n = i + (j-1)*nbx
!!$               n2 = i - ib + 1 + (j-jb)*nbx2
!!$
!!$               sst_t = sst(n)
!!$               sen_t = sen2(n)
!!$               sdnum_t = sen_t - sst_t + 1
!!$
!!$               ISB = ISBA(n)
!!$               IEB = IEBA(n)
!!$               JSB = JSBA(n)
!!$               JEB = JEBA(n)
!!$
!!$               iareaB(:,:) = iarea(ISB:IEB,JSB:JEB)
!!$
!!$               call sdm_sd2prec( IS, IE, JS, JE, iareaB(:,:), dt,                 & ! [IN]
!!$                  sdnum_t, tdsend(n2), ilist1(tdsend_acm(n2):tdsend_acm(n2+1)-1), & ! [IN]
!!$                  sd_n(sst_t:sen_t), sd_r(sst_t:sen_t),                           & ! [IN]
!!$                  sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),                         & ! [INOUT]
!!$                  SFLX_rainB(:,:) )                                                 ! [OUT]
!!$
!!$               SFLX_rain(ISB:IEB,JSB:JEB) = SFLX_rainB(:,:)
!!$
!!$            enddo
!!$            enddo
!!$
!!$         endif
!!$
!!$         call PROF_rapstart('unpacking', 3)
!!$
!!$         !$omp parallel do collapse(3) OMP_SCHEDULE_SDM_ &
!!$         !$omp private(n, n2, n3, i, j, k, sst_t, sen_t, sdnum_t, id, use_sbuf, recv_acm, offset)
!!$         do k = 1, nbz
!!$         do j = jb, min(jb+jblock-1,nby)
!!$         do i = ib, min(ib+iblock-1,nbx)
!!$
!!$            n  = i + (j-1)*nbx + (k-1)*nbx*nby
!!$            n2  = i - ib + 1 + (j-jb)*nbx2 + (k-1)*nbx2*nby2
!!$            sst_t = sst(n)
!!$            sen_t = sen(n)
!!$            sdnum_t = sen_t - sst_t + 1
!!$
!!$            use_sbuf(1:2) = .false.
!!$            recv_acm(1) = tdrecv_acm(n2)
!!$            recv_acm(2) = turecv_acm(n2)
!!$
!!$            if(.not. do_copy_buffer) then
!!$               if(k>=2) then
!!$                  n3  = i - ib + 1 + (j-jb)*nbx2 + (k-2)*nbx2*nby2
!!$                  use_sbuf(1) = .true.
!!$                  recv_acm(1) = tusend_acm(n3)
!!$               endif
!!$               if(k<=nbz-1) then
!!$                  n3  = i - ib + 1 + (j-jb)*nbx2 + k*nbx2*nby2
!!$                  use_sbuf(2) = .true.
!!$                  recv_acm(2) = tdsend_acm(n3)
!!$               endif
!!$            endif
!!$
!!$            call COMM_particle_accepted_list( &
!!$               sdnum_t, tdrecv(n2), turecv(n2), sd_rk(sst_t:sen_t), &
!!$               ilist1(tduacm(n2):tduacm(n2+1)-1) )
!!$
!!$            if(tdrecv(n2)+turecv(n2)>0) then
!!$               sdnum_t = max(sen2(n)-sst_t+1, ilist1(tduacm(n2+1)-1) )
!!$            else
!!$               sdnum_t = sen2(n)-sst_t+1
!!$            endif
!!$            sen2(n) = sst_t + sdnum_t - 1
!!$            sen_t = sen2(n)
!!$
!!$            if( I_SD_ZK > 0 ) then
!!$               offset(1) = KE
!!$               offset(2) = KS
!!$               call COMM_particle_unpack( &
!!$                  pid, I_SD_ZK, &
!!$                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), offset(1), offset(2), use_sbuf, &
!!$                  sd_rk(sst_t:sen_t) )
!!$            endif
!!$
!!$            do n3 = sen_t, sst(n), -1
!!$               if( sd_rk(n3) /= INVALID ) then
!!$                  sen2(n) = n3
!!$                  exit
!!$               endif
!!$            enddo
!!$            sen_t = sen2(n)
!!$            sdnum_t = sen_t - sst_t + 1
!!$
!!$            if( I_SD_XI > 0 ) then
!!$               call COMM_particle_unpack( &
!!$                  pid, I_SD_XI, &
!!$                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                  sd_ri(sst_t:sen_t) )
!!$            endif
!!$
!!$            if( I_SD_YJ > 0 ) then
!!$               call COMM_particle_unpack( &
!!$                  pid, I_SD_YJ, &
!!$                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                  sd_rj(sst_t:sen_t) )
!!$            endif
!!$
!!$            call get_particle_cell_index( KE+ KS-1, KS, KE, IE+IS-1, IS, IE, JE+JS-1, JS, JE, & ! [IN]
!!$               sdnum_t, sd_rk(sst_t:sen_t), sd_ri(sst_t:sen_t), sd_rj(sst_t:sen_t),           & ! [IN]
!!$               idx(sst_t:sen_t) ) ! [OUT]
!!$
!!$            if( I_SD_MULT > 0 ) then
!!$               call COMM_particle_unpack( &
!!$                  pid, I_SD_MULT, &
!!$                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                  sd_n(sst_t:sen_t) )
!!$            endif
!!$
!!$            if( I_SD_RADI > 0 ) then
!!$               call COMM_particle_unpack( &
!!$                  pid, I_SD_RADI, &
!!$                  sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                  sd_r(sst_t:sen_t) )
!!$            endif
!!$
!!$            do id = 1, MAX_SPEC_AERO
!!$               if( I_SD_AERO(id) > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_AERO(id), &
!!$                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                     sd_asl(sst_t:sen_t) )
!!$               endif
!!$            enddo
!!$
!!$            if( SDM_FLAG_tracking ) then
!!$
!!$               if( I_SD_ID > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_ID, &
!!$                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                     sdtrackid%id(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_IRANK > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_IRANK, &
!!$                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                     sdtrackid%irank(sst_t:sen_t) )
!!$               endif
!!$
!!$               if( I_SD_PRANK > 0 ) then
!!$                  call COMM_particle_unpack( &
!!$                     pid, I_SD_PRANK, &
!!$                     sdnum_t, tdrecv(n2), turecv(n2), recv_acm(1), recv_acm(2), ilist1(tduacm(n2):tduacm(n2+1)-1), use_sbuf, &
!!$                     sdtrackid%prank(sst_t:sen_t) )
!!$               endif
!!$
!!$            endif
!!$
!!$         enddo
!!$         enddo
!!$         enddo
!!$
!!$         call PROF_rapend('unpacking', 3)
!!$
!!$      enddo
!!$      enddo
!!$
!!$      return
!!$   end subroutine sdm_boundary_rp

end module m_sdm_boundary
