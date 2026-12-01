!-------------------------------------------------------------------------------
!> module atmosphere / grid / cartesC / gconv
!!
!! @par Description
!!          Grid topology (3D/2D) conversion module for Cartesian-C grid
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module scale_atmos_grid_cartesC_gconv
   !-----------------------------------------------------------------------------
   !
   !++ used modules
   !
   use mpi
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
   public :: ATMOS_GRID_CARTESC_gconv_setup
   public :: ATMOS_GRID_CARTESC_gconv_finalize
   public :: gconv_3Dto2Dtopology
   public :: gconv_2Dto3Dtopology
   public :: gconv_3Dto2Dtopology_comm
   public :: gconv_3Dto2Dtopology_wait
   public :: gconv_2Dto3Dtopology_comm
   public :: gconv_2Dto3Dtopology_wait

   public :: gconv_alltoallv_setup
   public :: gconv_3Dto2Dtopology_pack
   public :: gconv_3Dto2Dtopology_unpack
   public :: gconv_2Dto3Dtopology_pack
   public :: gconv_2Dto3Dtopology_unpack

   !-----------------------------------------------------------------------------
   !
   !++ Public parameters & variables
   !
   !-----------------------------------------------------------------------------
   !
   !++ Private parameters & variables
   !
   integer, private               :: GCONV_vsize_max = 1              !< # limit of communication variables at once
   logical, private               :: GCONV_use_nonblocking = .false.  !< flag to use non blocking collectives

   real(RP), private, allocatable :: pack1(:,:)                       !< packing   buffer
   real(RP), private, allocatable :: pack2(:,:)                       !< unpacking buffer

   logical, private, allocatable  :: comm_z_boundary(:)               !< flag if communicating boundary data or not (default: false)
#ifdef DEBUG
   logical, private, allocatable  :: use_packbuf(:)                   !< flag if packing buffer is used or not
#endif
   integer,  private, allocatable :: request(:)                       !< request ID of each non blocking collective communication
   integer,  private, allocatable :: cntf_ij(:,:)                     !< count of data for sending to each processes: 3D to 2D conversion
   integer,  private, allocatable :: dspf_ij(:,:)                     !< cumulative distribution of count of data   : 3D to 2D conversion
   integer,  private, allocatable :: cntb_ij(:,:)                     !< count of data for sending to each processes: 2D to 3D conversion
   integer,  private, allocatable :: dspb_ij(:,:)                     !< cumulative distribution of count of data   : 2D to 3D conversion

   !-----------------------------------------------------------------------------

contains

   subroutine ATMOS_GRID_CARTESC_gconv_setup
      use scale_prc, only: &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_NUM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL

      integer :: ierr

      namelist / PARAM_ATMOS_GRID_CARTESC_GCONV / &
         GCONV_vsize_max, &
         GCONV_use_nonblocking

      LOG_NEWLINE
      LOG_INFO("ATMOS_GRID_CARTESC_gconv_setup_main",*) 'Setup'

      !--- read namelist
      rewind(IO_FID_CONF)
      read(IO_FID_CONF,nml=PARAM_ATMOS_GRID_CARTESC_GCONV,iostat=ierr)
      if( ierr < 0 ) then !--- missing
         LOG_INFO("ATMOS_GRID_CARTESC_gconv_setup",*) 'Not found namelist. Default used.'
      elseif( ierr > 0 ) then !--- fatal error
         LOG_ERROR("ATMOS_GRID_CARTESC_gconv_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_GRID_CARTESC_GCONV. Check!'
         call PRC_abort
      endif
      LOG_NML(PARAM_ATMOS_GRID_CARTESC_GCONV)

      allocate( cntf_ij(0:PRC_NUM_Z-1, GCONV_vsize_max) )
      allocate( dspf_ij(0:PRC_NUM_Z-1, GCONV_vsize_max) )
      allocate( cntb_ij(0:PRC_NUM_Z-1, GCONV_vsize_max) )
      allocate( dspb_ij(0:PRC_NUM_Z-1, GCONV_vsize_max) )

      allocate( comm_z_boundary(GCONV_vsize_max) )

#ifdef DEBUG
      allocate( use_packbuf(GCONV_vsize_max) )
      use_packbuf = .false.
#endif
      allocate( request(GCONV_vsize_max) )

      allocate( pack1(KA*IA*JA, GCONV_vsize_max) )
      allocate( pack2(KA*IA*JA, GCONV_vsize_max) )

   end subroutine ATMOS_GRID_CARTESC_gconv_setup

   subroutine ATMOS_GRID_CARTESC_gconv_finalize

      deallocate( cntf_ij )
      deallocate( dspf_ij )
      deallocate( cntb_ij )
      deallocate( dspb_ij )

#ifdef DEBUG
      deallocate( use_packbuf )
#endif
      deallocate( request )

      deallocate( pack1 )
      deallocate( pack2 )

   end subroutine ATMOS_GRID_CARTESC_gconv_finalize

   subroutine gconv_3Dto2Dtopology(A, vid, B, COMM_z_boundary_)
      use scale_prc, only: &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      use scale_comm_cartesC, only: &
         COMM_datatype
      implicit none

      real(RP), intent(in)           :: A(KA, IA, JA)
      integer,  intent(in)           :: vid
      real(RP), intent(out)          :: B(KAG, IAL, JAL)
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)
      integer :: ierr

      if( vid > GCONV_vsize_max ) then
         LOG_ERROR("gconv_3Dto2Dtopology_comm",*) 'vid exceeds max', vid, GCONV_vsize_max
         call PRC_abort
      endif

#ifdef DEBUG
      if ( use_packbuf(vid) ) then
         LOG_ERROR("gconv_3Dto2Dtopology_comm",*) 'packing buffer is already used', vid
         call PRC_abort
      end if
      use_packbuf(vid) = .true.
#endif

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary(vid) = COMM_z_boundary_
      else
         COMM_z_boundary(vid) = .false.
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_3Dto2Dtopology_pack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
         COMM_z_boundary(vid), &
         A, pack1(:,vid) )
      call PROF_rapend('GCONV_pack_unpack', 3)

      if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N .AND. ( .NOT. COMM_z_boundary(vid) ) ) then

         call PROF_rapstart('GCONV_alltoall', 3)
         call MPI_Alltoall(pack1(:,vid), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
            pack2(:,vid), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         call PROF_rapend('GCONV_alltoall', 3)

      else

         call gconv_alltoallv_setup( &
            KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
            PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
            PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
            PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
            COMM_z_boundary(vid), &
            cntf_ij(:,vid), dspf_ij(:,vid), cntb_ij(:,vid), dspb_ij(:,vid) )

         call PROF_rapstart('GCONV_alltoall', 3)
         call MPI_Alltoallv(pack1(:,vid), cntf_ij(:,vid), dspf_ij(:,vid), COMM_datatype, &
            pack2(:,vid), cntb_ij(:,vid), dspb_ij(:,vid), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         call PROF_rapend('GCONV_alltoall', 3)

      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_3Dto2Dtopology_unpack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
         COMM_z_boundary(vid), &
         pack2(:,vid), B )
      call PROF_rapend('GCONV_pack_unpack', 3)

#ifdef DEBUG
      use_packbuf(vid) = .false.
#endif

   end subroutine gconv_3Dto2Dtopology

   subroutine gconv_3Dto2Dtopology_comm(A, request, pack1, pack2, COMM_z_boundary_)
      use scale_prc, only: &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      use scale_comm_cartesC, only: &
         COMM_datatype
      implicit none

      real(RP), intent(in)           :: A(KA, IA, JA)
      integer,  intent(inout)           :: request
      real(RP), intent(inout)        :: pack1(KA*IA*JA), pack2(KA*IA*JA)
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)

      logical :: COMM_z_boundary
      integer :: ierr

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary = COMM_z_boundary_
      else
         COMM_z_boundary = .false.
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_3Dto2Dtopology_pack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
         COMM_z_boundary, &
         A, pack1(:) )
      call PROF_rapend('GCONV_pack_unpack', 3)

      if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N .AND. ( .NOT. COMM_z_boundary ) ) then

         call PROF_rapstart('GCONV_alltoall', 3)
         if( GCONV_use_nonblocking ) then
            call MPI_IAlltoall(pack1(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
               pack2(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, request, ierr)
         else
            call MPI_Alltoall(pack1(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
               pack2(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         endif
         call PROF_rapend('GCONV_alltoall', 3)

      else

         call gconv_alltoallv_setup( &
            KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
            PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
            PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
            PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
            COMM_z_boundary, &
            cntf_ij(:,1), dspf_ij(:,1), cntb_ij(:,1), dspb_ij(:,1) )

         call PROF_rapstart('GCONV_alltoall', 3)
         if( GCONV_use_nonblocking ) then
            call MPI_IAlltoallv(pack1(:), cntf_ij(:,1), dspf_ij(:,1), COMM_datatype, &
               pack2(:), cntb_ij(:,1), dspb_ij(:,1), COMM_datatype, PRC_LOCAL_COMM_Z, request, ierr)
         else
            call MPI_Alltoallv(pack1(:), cntf_ij(:,1), dspf_ij(:,1), COMM_datatype, &
               pack2(:), cntb_ij(:,1), dspb_ij(:,1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         endif
         call PROF_rapend('GCONV_alltoall', 3)

      endif

   end subroutine gconv_3Dto2Dtopology_comm

   subroutine gconv_3Dto2Dtopology_wait(request,pack2, B, COMM_z_boundary_)
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      implicit none
      integer,  intent(inout) :: request
      real(RP), intent(inout) :: pack2(KA*IA*JA)
      real(RP), intent(out)   :: B(KAG, IAL, JAL)
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)
      logical :: COMM_z_boundary
      integer :: ierr

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary = COMM_z_boundary_
      else
         COMM_z_boundary = .false.
      endif

      if( GCONV_use_nonblocking ) then
         call PROF_rapstart('GCONV_wait', 3)
         call MPI_Wait(request, MPI_STATUS_IGNORE, ierr)
         call PROF_rapend('GCONV_wait', 3)
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_3Dto2Dtopology_unpack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
         COMM_z_boundary, &
         pack2(:), B )
      call PROF_rapend('GCONV_pack_unpack', 3)

   end subroutine gconv_3Dto2Dtopology_wait

   subroutine gconv_2Dto3Dtopology(A, vid, B, COMM_z_boundary_)
      use scale_prc, only: &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      use scale_comm_cartesC, only: &
         COMM_datatype
      implicit none

      real(RP), intent(in)           :: A(KAG,IAL,JAL)
      integer,  intent(in)           :: vid
      real(RP), intent(out)          :: B(KA, IA, JA )
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)
      integer :: ierr

      if( vid > GCONV_vsize_max ) then
         LOG_ERROR("gconv_2Dto3Dtopology_comm",*) 'vid exceeds max', vid, GCONV_vsize_max
         call PRC_abort
      endif

#ifdef DEBUG
      if ( use_packbuf(vid) ) then
         LOG_ERROR("gconv_2Dto3Dtopology_comm",*) 'packing buffer is already used', vid
         call PRC_abort
      end if
      use_packbuf(vid) = .true.
#endif

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary(vid) = COMM_z_boundary_
      else
         COMM_z_boundary(vid) = .false.
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_2Dto3Dtopology_pack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
         COMM_z_boundary(vid), &
         A, pack1(:,vid) )
      call PROF_rapend('GCONV_pack_unpack', 3)

      if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N .AND. ( .NOT. COMM_z_boundary(vid) ) ) then

         call PROF_rapstart('GCONV_alltoall', 3)
         call MPI_Alltoall(pack1(:,vid), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
            pack2(:,vid), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         call PROF_rapend('GCONV_alltoall', 3)

      else

         call gconv_alltoallv_setup( &
            KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
            PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
            PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
            PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
            COMM_z_boundary(vid), &
            cntf_ij(:,vid), dspf_ij(:,vid), cntb_ij(:,vid), dspb_ij(:,vid) )

         call PROF_rapstart('GCONV_alltoall', 3)
         call MPI_Alltoallv(pack1(:,vid), cntb_ij(:,vid), dspb_ij(:,vid), COMM_datatype, &
            pack2(:,vid), cntf_ij(:,vid), dspf_ij(:,vid), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         call PROF_rapend('GCONV_alltoall', 3)

      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_2Dto3Dtopology_unpack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
         COMM_z_boundary(vid), &
         pack2(:,vid), B )
      call PROF_rapend('GCONV_pack_unpack', 3)

#ifdef DEBUG
      use_packbuf(vid) = .false.
#endif

   end subroutine gconv_2Dto3Dtopology

   subroutine gconv_2Dto3Dtopology_comm(A, request, pack1, pack2, COMM_z_boundary_)
      use scale_prc, only: &
         PRC_abort
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      use scale_comm_cartesC, only: &
         COMM_datatype
      implicit none

      real(RP), intent(in)           :: A(KAG,IAL,JAL)
      integer,  intent(inout)        :: request
      real(RP), intent(inout)        :: pack1(KA*IA*JA), pack2(KA*IA*JA)
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)
      logical :: COMM_z_boundary
      integer :: ierr

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary = COMM_z_boundary_
      else
         COMM_z_boundary = .false.
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_2Dto3Dtopology_pack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
         COMM_z_boundary, &
         A, pack1(:) )
      call PROF_rapend('GCONV_pack_unpack', 3)

      if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N .AND. ( .NOT. COMM_z_boundary ) ) then

         call PROF_rapstart('GCONV_alltoall', 3)
         if( GCONV_use_nonblocking ) then
            call MPI_IAlltoall(pack1(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
               pack2(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, request, ierr)
         else
            call MPI_Alltoall(pack1(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, &
               pack2(:), (KE-KS+1) * (IEL-ISL+1) * (JEL-JSL+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         endif
         call PROF_rapend('GCONV_alltoall', 3)

      else

         call gconv_alltoallv_setup( &
            KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
            PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
            PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
            PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
            COMM_z_boundary, &
            cntf_ij(:,1), dspf_ij(:,1), cntb_ij(:,1), dspb_ij(:,1) )

         call PROF_rapstart('GCONV_alltoall', 3)
         if( GCONV_use_nonblocking ) then
            call MPI_IAlltoallv(pack1(:), cntb_ij(:,1), dspb_ij(:,1), COMM_datatype, &
               pack2(:), cntf_ij(:,1), dspf_ij(:,1), COMM_datatype, PRC_LOCAL_COMM_Z, request, ierr)
         else
            call MPI_Alltoallv(pack1(:), cntb_ij(:,1), dspb_ij(:,1), COMM_datatype, &
               pack2(:), cntf_ij(:,1), dspf_ij(:,1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)
         endif
         call PROF_rapend('GCONV_alltoall', 3)

      endif

   end subroutine gconv_2Dto3Dtopology_comm

   subroutine gconv_2Dto3Dtopology_wait(request, pack2, B, COMM_z_boundary_)
      use scale_prc_cartesC, only: &
         PRC_HAS_W, &
         PRC_HAS_N, &
         PRC_HAS_E, &
         PRC_HAS_S, &
         PRC_HAS_W_2Dtopology, &
         PRC_HAS_N_2Dtopology, &
         PRC_HAS_E_2Dtopology, &
         PRC_HAS_S_2Dtopology, &
         PRC_LOCAL_COMM_Z, &
         PRC_NUM_XL, &
         PRC_NUM_YL
      implicit none
      integer,  intent(inout) :: request
      real(RP), intent(inout) :: pack2(KA*IA*JA)
      real(RP), intent(out)   :: B(KA, IA, JA )
      logical,  intent(in), optional :: COMM_z_boundary_ !< flag if communicating boundary data or not (default: false)
      logical :: COMM_z_boundary
      integer :: ierr

      if( present(COMM_z_boundary_) ) then
         COMM_z_boundary = COMM_z_boundary_
      else
         COMM_z_boundary = .false.
      endif

      if( GCONV_use_nonblocking ) then
         call PROF_rapstart('GCONV_wait', 3)
         call MPI_Wait(request, MPI_STATUS_IGNORE, ierr)
         call PROF_rapend('GCONV_wait', 3)
      endif

      call PROF_rapstart('GCONV_pack_unpack', 3)
      call gconv_2Dto3Dtopology_unpack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KAG, KSG, KEG, IAL, ISL, IEL, JAL, JSL, JEL, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
         COMM_z_boundary, &
         pack2(:), B )
      call PROF_rapend('GCONV_pack_unpack', 3)

   end subroutine gconv_2Dto3Dtopology_wait

   subroutine gconv_alltoallv_setup( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,          &
      KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
      PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL,    &
      PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S,  &
      PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology,  &
      PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology,  &
      COMM_z_boundary,                             &
      cntf_ij, dspf_ij, cntb_ij, dspb_ij           )
      implicit none
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      integer,  intent(in)  :: KA2, KS2, KE2
      integer,  intent(in)  :: IA2, IS2, IE2
      integer,  intent(in)  :: JA2, JS2, JE2
      integer,  intent(in)  :: PRC_LOCAL_COMM_Z
      integer,  intent(in)  :: PRC_NUM_XL, PRC_NUM_YL
      logical,  intent(in)  :: PRC_HAS_W
      logical,  intent(in)  :: PRC_HAS_N
      logical,  intent(in)  :: PRC_HAS_E
      logical,  intent(in)  :: PRC_HAS_S
      logical,  intent(in)  :: PRC_HAS_W_2Dtopology
      logical,  intent(in)  :: PRC_HAS_N_2Dtopology
      logical,  intent(in)  :: PRC_HAS_E_2Dtopology
      logical,  intent(in)  :: PRC_HAS_S_2Dtopology
      logical,  intent(in)  :: COMM_z_boundary

      integer, intent(out) :: cntf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer, intent(out) :: dspf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer, intent(out) :: cntb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer, intent(out) :: dspb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)

      integer :: KMAX, IMAX2, JMAX2
      integer :: KS3, KE3
      integer :: IS3, IE3, JS3, JE3

      integer :: cntf_i(0:PRC_NUM_XL-1)
      integer :: cntf_j(0:PRC_NUM_YL-1)
      integer :: dspf_i(0:PRC_NUM_XL-1)
      integer :: dspf_j(0:PRC_NUM_YL-1)
      integer :: cntb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)

      integer :: k, i, j, n, p, p1, p2
      integer :: rank
      integer :: ierr

      KMAX  = KE  - KS  + 1
      IMAX2 = IE2 - IS2 + 1
      JMAX2 = JE2 - JS2 + 1

      cntf_i = IMAX2
      if( PRC_HAS_W ) then
         IS3 = IS
      else
         IS3 = 1
         cntf_i(0) = cntf_i(0) + IS-1
      endif
      if( PRC_HAS_E ) then
         IE3 = IE
      else
         IE3 = IA
         cntf_i(PRC_NUM_XL-1) = cntf_i(PRC_NUM_XL-1) + IS-1
      endif

      dspf_i(0) = 0
      do p = 1, PRC_NUM_XL - 1
         dspf_i(p) = dspf_i(p-1) + cntf_i(p-1)
      enddo

      cntf_j = JMAX2
      if( PRC_HAS_S ) then
         JS3 = JS
      else
         JS3 = 1
         cntf_j(0) = cntf_j(0) + JS-1
      endif
      if( PRC_HAS_N ) then
         JE3 = JE
      else
         JE3 = JA
         cntf_j(PRC_NUM_YL-1) = cntf_j(PRC_NUM_YL-1) + JS-1
      endif
      dspf_j(0) = 0
      do p = 1, PRC_NUM_YL - 1
         dspf_j(p) = dspf_j(p-1) + cntf_j(p-1)
      enddo

      KS3 = KS
      KE3 = KE
      if( COMM_z_boundary ) then
         call MPI_comm_rank(PRC_LOCAL_COMM_Z,rank,ierr)
         if( rank == 0 ) then
            KS3 = 1
         else
            KS3 = KS
         endif
         if( rank == PRC_NUM_XL * PRC_NUM_YL - 1 ) then
            KE3 = KA
         else
            KE3 = KE
         endif
      endif

      do p2 = 0, PRC_NUM_YL-1
         do p1 = 0, PRC_NUM_XL-1
            cntf_ij(p1+p2*PRC_NUM_XL) = cntf_i(p1) * cntf_j(p2) * (KE3-KS3+1)
         enddo
      enddo
      dspf_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspf_ij(p) = dspf_ij(p-1) + cntf_ij(p-1)
      enddo

      if( PRC_HAS_W_2Dtopology ) then
         IS3 = IS2
      else
         IS3 = 1
      endif
      if( PRC_HAS_E_2Dtopology ) then
         IE3 = IE2
      else
         IE3 = IA2
      endif
      if( PRC_HAS_S_2Dtopology ) then
         JS3 = JS2
      else
         JS3 = 1
      endif
      if( PRC_HAS_N_2Dtopology ) then
         JE3 = JE2
      else
         JE3 = JA2
      endif

      cntb_k = KMAX
      KS3 = KS
      if( COMM_z_boundary ) then
         KS3 = 1
         cntb_k(0) = cntb_k(0) + KS-1
         cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) = cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) + KS-1
      endif
      dspb_k(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_k(p) = dspb_k(p-1) + cntb_k(p-1)
      enddo

      cntb_ij = (IE3-IS3+1)*(JE3-JS3+1)*cntb_k
      dspb_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_ij(p) = dspb_ij(p-1) + cntb_ij(p-1)
      enddo

   end subroutine gconv_alltoallv_setup

   subroutine gconv_3Dto2Dtopology_pack( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,          &
      KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
      PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL,    &
      PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S,  &
      COMM_z_boundary,                             &
      A, pack1                                     )
      implicit none
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      integer,  intent(in)  :: KA2, KS2, KE2
      integer,  intent(in)  :: IA2, IS2, IE2
      integer,  intent(in)  :: JA2, JS2, JE2
      integer,  intent(in)  :: PRC_LOCAL_COMM_Z
      integer,  intent(in)  :: PRC_NUM_XL, PRC_NUM_YL
      logical,  intent(in)  :: PRC_HAS_W
      logical,  intent(in)  :: PRC_HAS_N
      logical,  intent(in)  :: PRC_HAS_E
      logical,  intent(in)  :: PRC_HAS_S
      logical,  intent(in)  :: COMM_z_boundary
      real(RP), intent(in)  :: A(KA, IA, JA )
      real(RP), intent(out) :: pack1(KA*IA*JA)

      integer :: KMAX, IMAX2, JMAX2
      integer :: KS3, KE3
      integer :: IS3, IE3, JS3, JE3

      integer :: cntf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: cntf_i(0:PRC_NUM_XL-1)
      integer :: cntf_j(0:PRC_NUM_YL-1)
      integer :: dspf_i(0:PRC_NUM_XL-1)
      integer :: dspf_j(0:PRC_NUM_YL-1)

      integer :: k, i, j, n, p, p1, p2
      integer :: rank
      integer :: ierr

      KMAX  = KE  - KS  + 1
      IMAX2 = IE2 - IS2 + 1
      JMAX2 = JE2 - JS2 + 1

      cntf_i = IMAX2
      if( PRC_HAS_W ) then
         IS3 = IS
      else
         IS3 = 1
         cntf_i(0) = cntf_i(0) + IS-1
      endif
      if( PRC_HAS_E ) then
         IE3 = IE
      else
         IE3 = IA
         cntf_i(PRC_NUM_XL-1) = cntf_i(PRC_NUM_XL-1) + IS-1
      endif

      dspf_i(0) = 0
      do p = 1, PRC_NUM_XL - 1
         dspf_i(p) = dspf_i(p-1) + cntf_i(p-1)
      enddo

      cntf_j = JMAX2
      if( PRC_HAS_S ) then
         JS3 = JS
      else
         JS3 = 1
         cntf_j(0) = cntf_j(0) + JS-1
      endif
      if( PRC_HAS_N ) then
         JE3 = JE
      else
         JE3 = JA
         cntf_j(PRC_NUM_YL-1) = cntf_j(PRC_NUM_YL-1) + JS-1
      endif
      dspf_j(0) = 0
      do p = 1, PRC_NUM_YL - 1
         dspf_j(p) = dspf_j(p-1) + cntf_j(p-1)
      enddo

      KS3 = KS
      KE3 = KE
      if( COMM_z_boundary ) then
         call MPI_comm_rank(PRC_LOCAL_COMM_Z,rank,ierr)
         if( rank == 0 ) then
            KS3 = 1
         else
            KS3 = KS
         endif
         if( rank == PRC_NUM_XL * PRC_NUM_YL - 1 ) then
            KE3 = KA
         else
            KE3 = KE
         endif
      endif

      do p2 = 0, PRC_NUM_YL-1
         do p1 = 0, PRC_NUM_XL-1
            cntf_ij(p1+p2*PRC_NUM_XL) = cntf_i(p1) * cntf_j(p2) * (KE3-KS3+1)
         enddo
      enddo
      dspf_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspf_ij(p) = dspf_ij(p-1) + cntf_ij(p-1)
      enddo

      ! the bounds of j and i depend on p2 and p1, so only the j loop is parallel (a collapse over
      ! p2, p1 and j is not allowed by OpenMP, and ifx then skipped or overran the loop)
      do p2 = 0, PRC_NUM_YL-1
         do p1 = 0, PRC_NUM_XL-1
            !$omp parallel do private(n,k,i,j)
            do j = 1, cntf_j(p2)
               do i = 1, cntf_i(p1)
                  do k = KS3, KE3
                     n = 1 + (k-KS3) + (i-1) * (KE3-KS3+1) + (j-1) * (KE3-KS3+1) * cntf_i(p1) + dspf_ij(p1 + p2 * PRC_NUM_XL)
                     pack1(n) = A(k, IS3 + dspf_i(p1) + i - 1, JS3 + dspf_j(p2) + j - 1)
                  enddo
               enddo
            enddo
         enddo
      enddo

   end subroutine gconv_3Dto2Dtopology_pack

   subroutine gconv_3Dto2Dtopology_unpack( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,          &
      KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
      PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL,    &
      PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology,  &
      PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology,  &
      COMM_z_boundary,                             &
      pack2, B                                     )
      implicit none
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      integer,  intent(in)  :: KA2, KS2, KE2
      integer,  intent(in)  :: IA2, IS2, IE2
      integer,  intent(in)  :: JA2, JS2, JE2
      integer,  intent(in)  :: PRC_LOCAL_COMM_Z
      integer,  intent(in)  :: PRC_NUM_XL, PRC_NUM_YL
      logical,  intent(in)  :: PRC_HAS_W_2Dtopology
      logical,  intent(in)  :: PRC_HAS_N_2Dtopology
      logical,  intent(in)  :: PRC_HAS_E_2Dtopology
      logical,  intent(in)  :: PRC_HAS_S_2Dtopology
      logical,  intent(in)  :: COMM_z_boundary
      real(RP), intent(in)  :: pack2(KA*IA*JA)
      real(RP), intent(out) :: B(KA2,IA2,JA2)

      integer :: KMAX, IMAX2, JMAX2
      integer :: KS3, KE3
      integer :: IS3, IE3, JS3, JE3

      integer :: cntb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: cntb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)

      integer :: k, i, j, n, p, p1, p2
      integer :: ierr

      KMAX  = KE  - KS  + 1
      IMAX2 = IE2 - IS2 + 1
      JMAX2 = JE2 - JS2 + 1

      if( PRC_HAS_W_2Dtopology ) then
         IS3 = IS2
      else
         IS3 = 1
      endif
      if( PRC_HAS_E_2Dtopology ) then
         IE3 = IE2
      else
         IE3 = IA2
      endif
      if( PRC_HAS_S_2Dtopology ) then
         JS3 = JS2
      else
         JS3 = 1
      endif
      if( PRC_HAS_N_2Dtopology ) then
         JE3 = JE2
      else
         JE3 = JA2
      endif

      cntb_k = KMAX
      KS3 = KS
      if( COMM_z_boundary ) then
         KS3 = 1
         cntb_k(0) = cntb_k(0) + KS-1
         cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) = cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) + KS-1
      endif
      dspb_k(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_k(p) = dspb_k(p-1) + cntb_k(p-1)
      enddo

      cntb_ij = (IE3-IS3+1)*(JE3-JS3+1)*cntb_k
      dspb_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_ij(p) = dspb_ij(p-1) + cntb_ij(p-1)
      enddo

      !$omp parallel do private(n,k,i,j,p) collapse(3)
      do p = 0, PRC_NUM_XL * PRC_NUM_YL - 1
         do j = JS3, JE3
            do i = IS3, IE3
               do k = 1, cntb_k(p)
                  n = 1 + (k-1) + (i-IS3) * cntb_k(p) + (j-JS3) * cntb_k(p) * (IE3-IS3+1) &
                     + dspb_ij(p)
                  B(KS3 + dspb_k(p) + k - 1, i, j) = pack2(n)
               enddo
            enddo
         enddo
      enddo

   end subroutine gconv_3Dto2Dtopology_unpack

   subroutine gconv_2Dto3Dtopology_pack( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,          &
      KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
      PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL,    &
      PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology,  &
      PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology,  &
      COMM_z_boundary,                             &
      B, pack2                                     )
      implicit none
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      integer,  intent(in)  :: KA2, KS2, KE2
      integer,  intent(in)  :: IA2, IS2, IE2
      integer,  intent(in)  :: JA2, JS2, JE2
      integer,  intent(in)  :: PRC_LOCAL_COMM_Z
      integer,  intent(in)  :: PRC_NUM_XL, PRC_NUM_YL
      logical,  intent(in)  :: PRC_HAS_W_2Dtopology
      logical,  intent(in)  :: PRC_HAS_N_2Dtopology
      logical,  intent(in)  :: PRC_HAS_E_2Dtopology
      logical,  intent(in)  :: PRC_HAS_S_2Dtopology
      logical,  intent(in)  :: COMM_z_boundary
      real(RP), intent(in)  :: B(KA2,IA2,JA2)
      real(RP), intent(out) :: pack2(KA*IA*JA)

      integer :: KMAX, IMAX2, JMAX2
      integer :: KS3, KE3
      integer :: IS3, IE3, JS3, JE3

      integer :: cntb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspb_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: cntb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspb_k(0:PRC_NUM_XL*PRC_NUM_YL-1)

      integer :: k, i, j, n, p, p1, p2
      integer :: ierr

      KMAX  = KE  - KS  + 1
      IMAX2 = IE2 - IS2 + 1
      JMAX2 = JE2 - JS2 + 1

      if( PRC_HAS_W_2Dtopology ) then
         IS3 = IS2
      else
         IS3 = 1
      endif
      if( PRC_HAS_E_2Dtopology ) then
         IE3 = IE2
      else
         IE3 = IA2
      endif
      if( PRC_HAS_S_2Dtopology ) then
         JS3 = JS2
      else
         JS3 = 1
      endif
      if( PRC_HAS_N_2Dtopology ) then
         JE3 = JE2
      else
         JE3 = JA2
      endif

      cntb_k = KMAX
      KS3 = KS
      if( COMM_z_boundary ) then
         KS3 = 1
         cntb_k(0) = cntb_k(0) + KS-1
         cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) = cntb_k(PRC_NUM_XL*PRC_NUM_YL-1) + KS-1
      endif
      dspb_k(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_k(p) = dspb_k(p-1) + cntb_k(p-1)
      enddo

      cntb_ij = (IE3-IS3+1)*(JE3-JS3+1)*cntb_k
      dspb_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspb_ij(p) = dspb_ij(p-1) + cntb_ij(p-1)
      enddo

      !$omp parallel do private(n,k,i,j,p) collapse(3)
      do p = 0, PRC_NUM_XL * PRC_NUM_YL - 1
         do j = JS3, JE3
            do i = IS3, IE3
               do k = 1, cntb_k(p)
                  n = 1 + (k-1) + (i-IS3) * cntb_k(p) + (j-JS3) * cntb_k(p) * (IE3-IS3+1) &
                     + dspb_ij(p)
                  pack2(n) = B(KS3 + dspb_k(p) + k - 1, i, j)
               enddo
            enddo
         enddo
      enddo

   end subroutine gconv_2Dto3Dtopology_pack

   subroutine gconv_2Dto3Dtopology_unpack( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,          &
      KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
      PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL,    &
      PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S,  &
      COMM_z_boundary,                             &
      pack1, A                                     )
      implicit none
      integer,  intent(in)  :: KA, KS, KE
      integer,  intent(in)  :: IA, IS, IE
      integer,  intent(in)  :: JA, JS, JE
      integer,  intent(in)  :: KA2, KS2, KE2
      integer,  intent(in)  :: IA2, IS2, IE2
      integer,  intent(in)  :: JA2, JS2, JE2
      integer,  intent(in)  :: PRC_LOCAL_COMM_Z
      integer,  intent(in)  :: PRC_NUM_XL, PRC_NUM_YL
      logical,  intent(in)  :: PRC_HAS_W
      logical,  intent(in)  :: PRC_HAS_N
      logical,  intent(in)  :: PRC_HAS_E
      logical,  intent(in)  :: PRC_HAS_S
      logical,  intent(in)  :: COMM_z_boundary
      real(RP), intent(in)  :: pack1(KA*IA*JA)
      real(RP), intent(out) :: A(KA, IA, JA )

      integer :: KMAX, IMAX2, JMAX2
      integer :: KS3, KE3
      integer :: IS3, IE3, JS3, JE3

      integer :: cntf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: dspf_ij(0:PRC_NUM_XL*PRC_NUM_YL-1)
      integer :: cntf_i(0:PRC_NUM_XL-1)
      integer :: cntf_j(0:PRC_NUM_YL-1)
      integer :: dspf_i(0:PRC_NUM_XL-1)
      integer :: dspf_j(0:PRC_NUM_YL-1)

      integer :: k, i, j, n, p, p1, p2
      integer :: rank
      integer :: ierr

      KMAX  = KE  - KS  + 1
      IMAX2 = IE2 - IS2 + 1
      JMAX2 = JE2 - JS2 + 1

      cntf_i = IMAX2
      if( PRC_HAS_W ) then
         IS3 = IS
      else
         IS3 = 1
         cntf_i(0) = cntf_i(0) + IS-1
      endif
      if( PRC_HAS_E ) then
         IE3 = IE
      else
         IE3 = IA
         cntf_i(PRC_NUM_XL-1) = cntf_i(PRC_NUM_XL-1) + IS-1
      endif

      dspf_i(0) = 0
      do p = 1, PRC_NUM_XL - 1
         dspf_i(p) = dspf_i(p-1) + cntf_i(p-1)
      enddo

      cntf_j = JMAX2
      if( PRC_HAS_S ) then
         JS3 = JS
      else
         JS3 = 1
         cntf_j(0) = cntf_j(0) + JS-1
      endif
      if( PRC_HAS_N ) then
         JE3 = JE
      else
         JE3 = JA
         cntf_j(PRC_NUM_YL-1) = cntf_j(PRC_NUM_YL-1) + JS-1
      endif
      dspf_j(0) = 0
      do p = 1, PRC_NUM_YL - 1
         dspf_j(p) = dspf_j(p-1) + cntf_j(p-1)
      enddo

      KS3 = KS
      KE3 = KE
      if( COMM_z_boundary ) then
         call MPI_comm_rank(PRC_LOCAL_COMM_Z,rank,ierr)
         if( rank == 0 ) then
            KS3 = 1
         else
            KS3 = KS
         endif
         if( rank == PRC_NUM_XL * PRC_NUM_YL - 1 ) then
            KE3 = KA
         else
            KE3 = KE
         endif
      endif

      do p2 = 0, PRC_NUM_YL-1
         do p1 = 0, PRC_NUM_XL-1
            cntf_ij(p1+p2*PRC_NUM_XL) = cntf_i(p1) * cntf_j(p2) * (KE3-KS3+1)
         enddo
      enddo
      dspf_ij(0) = 0
      do p = 1, PRC_NUM_XL * PRC_NUM_YL - 1
         dspf_ij(p) = dspf_ij(p-1) + cntf_ij(p-1)
      enddo

      ! the bounds of j and i depend on p2 and p1, so only the j loop is parallel (a collapse over
      ! p2, p1 and j is not allowed by OpenMP, and ifx then skipped or overran the loop)
      do p2 = 0, PRC_NUM_YL-1
         do p1 = 0, PRC_NUM_XL-1
            !$omp parallel do private(n,k,i,j)
            do j = 1, cntf_j(p2)
               do i = 1, cntf_i(p1)
                  do k = KS3, KE3
                     n = 1 + (k-KS3) + (i-1) * (KE3-KS3+1) + (j-1) * (KE3-KS3+1) * cntf_i(p1) + dspf_ij(p1 + p2 * PRC_NUM_XL)
                     A(k, IS3 + dspf_i(p1) + i - 1, JS3 + dspf_j(p2) + j - 1) = pack1(n)
                  enddo
               enddo
            enddo
         enddo
      enddo

   end subroutine gconv_2Dto3Dtopology_unpack

 end module scale_atmos_grid_cartesC_gconv
