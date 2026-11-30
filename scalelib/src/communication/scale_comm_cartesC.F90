!-------------------------------------------------------------------------------
!> module COMMUNICATION
!!
!! @par Description
!!          MPI Communication module for Cartesian C-grid
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module scale_comm_cartesC
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use mpi
  use scale_precision
  use scale_io
  use scale_prof
  use scale_tracer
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
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: COMM_setup
  public :: COMM_regist
  public :: COMM_finalize
  public :: COMM_vars_init
  public :: COMM_vars8_init
  public :: COMM_vars
  public :: COMM_vars8
  public :: COMM_wait
  public :: COMM_gather
  public :: COMM_bcast
  public :: COMM_pack
  public :: COMM_unpack

  interface COMM_vars8_init
     module procedure COMM_vars8_init_single
     module procedure COMM_vars8_init_multiple
  end interface COMM_vars8_init

  interface COMM_vars
     module procedure COMM_vars_2D
     module procedure COMM_vars_3D
  end interface COMM_vars

  interface COMM_vars8
     module procedure COMM_vars8_2D
     module procedure COMM_vars8_3D
     module procedure COMM_vars8_3D_multiple
  end interface COMM_vars8

  interface COMM_wait
     module procedure COMM_wait_2D
     module procedure COMM_wait_3D
     module procedure COMM_wait_3D_multiple
  end interface COMM_WAIT

  interface COMM_gather
     module procedure COMM_gather_2D
     module procedure COMM_gather_3D
  end interface COMM_gather

  interface COMM_bcast
     module procedure COMM_bcast_SCR_SP
     module procedure COMM_bcast_SCR_DP
     module procedure COMM_bcast_1D_SP
     module procedure COMM_bcast_1D_DP
     module procedure COMM_bcast_2D_SP
     module procedure COMM_bcast_2D_DP
     module procedure COMM_bcast_3D_SP
     module procedure COMM_bcast_3D_DP
     module procedure COMM_bcast_4D_SP
     module procedure COMM_bcast_4D_DP
     module procedure COMM_bcast_INT_SCR
     module procedure COMM_bcast_INT_1D
     module procedure COMM_bcast_INT_2D
     module procedure COMM_bcast_LOGICAL_SCR
     module procedure COMM_bcast_CHARACTER
  end interface COMM_bcast

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public :: COMM_datatype   !< datatype of variable
  integer, public :: COMM_world      !< communication world ID

  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  integer,  private              :: COMM_vsize_max      !< # limit of communication variables at once
  integer,  private              :: COMM_vsize_max_pc   !< # limit of total communication variables for MPI PC

  logical,  private              :: COMM_USE_MPI_PC = .true.
#ifdef FJMPI_A64FX
  logical,  private              :: COMM_USE_FJMPI_PC = .false.
#endif

  type ginfo_t
     integer           :: KA, KS, KE, KHALO
     integer           :: IA, IS, IE, IHALO
     integer           :: JA, JS, JE, JHALO
     integer           :: nreq_max            !< # limit of communication request at once
     integer           :: size2D_NS           !< 2D data size (W/E    HALO, 4/8-direction comm.)
     integer           :: size2D_WE           !< 2D data size (N/S    HALO, 4/8-direction comm.)
     integer           :: size2D_4C           !< 2D data size (corner HALO,   8-direction comm.)
     integer           :: size1D_KL
     integer           :: size2D_UD
     integer           :: vars_id = 0         !< id of variables for persistent comm.
     integer           :: COMM_world          !< communicator for neighborhood communication
     integer           :: PRC_next(26)        !< Neighborhood ranks
     integer           :: COMM_vsize_max
     real(RP), pointer :: recvpack_D2P(:,:),  recvpack_U2P(:,:)                        !< packing packet (receive, from D  / U         )
     real(RP), pointer :: recvpack_W2P(:,:),  recvpack_WD2P(:,:),  recvpack_WU2P(:,:)  !< packing packet (receive, from W  / WD  / WU  )
     real(RP), pointer :: recvpack_E2P(:,:),  recvpack_ED2P(:,:),  recvpack_EU2P(:,:)  !< packing packet (receive, from E  / ED  / EU  )
     real(RP), pointer :: recvpack_S2P(:,:),  recvpack_SD2P(:,:),  recvpack_SU2P(:,:)  !< packing packet (receive, from S  / SD  / SU  )
     real(RP), pointer :: recvpack_N2P(:,:),  recvpack_ND2P(:,:),  recvpack_NU2P(:,:)  !< packing packet (receive, from N  / ND  / NU  )
     real(RP), pointer :: recvpack_SE2P(:,:), recvpack_SED2P(:,:), recvpack_SEU2P(:,:) !< packing packet (receive, from SE / SED / SEU )
     real(RP), pointer :: recvpack_SW2P(:,:), recvpack_SWD2P(:,:), recvpack_SWU2P(:,:) !< packing packet (receive, from SW / SWD / SWU )
     real(RP), pointer :: recvpack_NE2P(:,:), recvpack_NED2P(:,:), recvpack_NEU2P(:,:) !< packing packet (receive, from NE / NED / NEU )
     real(RP), pointer :: recvpack_NW2P(:,:), recvpack_NWD2P(:,:), recvpack_NWU2P(:,:) !< packing packet (receive, from NW / NWD / NWU )
     real(RP), pointer :: sendpack_P2D(:,:),  sendpack_P2U(:,:)                        !< packing packet (send,    to   D  / U         )
     real(RP), pointer :: sendpack_P2W(:,:),  sendpack_P2WD(:,:),  sendpack_P2WU(:,:)  !< packing packet (send,    to   W  / WD  / WU  )
     real(RP), pointer :: sendpack_P2E(:,:),  sendpack_P2ED(:,:),  sendpack_P2EU(:,:)  !< packing packet (send,    to   E  / ED  / EU  )
     real(RP), pointer :: sendpack_P2S(:,:),  sendpack_P2SD(:,:),  sendpack_P2SU(:,:)  !< packing packet (send,    to   S  / SD  / SU  )
     real(RP), pointer :: sendpack_P2N(:,:),  sendpack_P2ND(:,:),  sendpack_P2NU(:,:)  !< packing packet (send,    to   N  / ND  / NU  )
     real(RP), pointer :: sendpack_P2SE(:,:), sendpack_P2SED(:,:), sendpack_P2SEU(:,:) !< packing packet (send,    to   SE / SED / SEU )
     real(RP), pointer :: sendpack_P2SW(:,:), sendpack_P2SWD(:,:), sendpack_P2SWU(:,:) !< packing packet (send,    to   SW / SWD / SWU )
     real(RP), pointer :: sendpack_P2NE(:,:), sendpack_P2NED(:,:), sendpack_P2NEU(:,:) !< packing packet (send,    to   NE / NED / NEU )
     real(RP), pointer :: sendpack_P2NW(:,:), sendpack_P2NWD(:,:), sendpack_P2NWU(:,:) !< packing packet (send,    to   NW / NWD / NWU )
     integer,  pointer :: req_cnt (:)        !< request ID of each MPI send/recv
     integer,  pointer :: req_list(:,:)      !< request ID set of each variables
     integer,  pointer :: preq_cnt (:)       !< request ID of each MPI PC
     integer,  pointer :: preq_list(:,:)     !< request ID set of each variables for MPI PC
     integer,  pointer :: pseqid(:)          !< sequential ID of each variables for MPI PC
#ifdef DEBUG
     logical,  pointer :: use_packbuf(:)    !< using flag for packing buffer
#endif
  end type ginfo_t

  integer, private, parameter  :: COMM_gid_max = 20
  integer, private             :: COMM_gid
  type(ginfo_t), private, save :: ginfo(COMM_gid_max)

  logical, private :: initialized = .false.

  !-----------------------------------------------------------------------------
contains

  !-----------------------------------------------------------------------------
  !> Setup
  subroutine COMM_setup
    use scale_prc, only: &
       PRC_LOCAL_COMM_WORLD
    implicit none

    namelist / PARAM_COMM_CARTESC / &
       COMM_vsize_max, &
       COMM_vsize_max_pc, &
#ifdef FJMPI_A64FX
       COMM_USE_FJMPI_PC, &
#endif
       COMM_USE_MPI_PC

    integer :: ierr
    !---------------------------------------------------------------------------

    if ( initialized ) return

    LOG_NEWLINE
    LOG_INFO("COMM_setup",*) 'Setup'

    COMM_vsize_max = max( 10 + QA*2, 25 )
    COMM_vsize_max_pc = 50 + QA*2

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_COMM_CARTESC,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("COMM_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("COMM_setup",*) 'Not appropriate names in namelist PARAM_COMM_CARTESC. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_COMM_CARTESC)

    if ( RP == kind(0.D0) ) then
       COMM_datatype = MPI_DOUBLE_PRECISION
    elseif( RP == kind(0.0) ) then
       COMM_datatype = MPI_REAL
    else
       LOG_ERROR("COMM_setup",*) 'precision is not supportd'
       call PRC_abort
    endif

    COMM_world = PRC_LOCAL_COMM_WORLD

    LOG_NEWLINE
    LOG_INFO("COMM_setup",*) 'Communication information'
    LOG_INFO_CONT(*)         'Maximum number of vars for one communication: ', COMM_vsize_max

    COMM_gid = 0

    initialized = .true.

    return
  end subroutine COMM_setup

  !-----------------------------------------------------------------------------
  !> Regist grid
  subroutine COMM_regist( &
       KA, KS, KE, &
       IA, IS, IE, &
       JA, JS, JE, &
       IHALO, JHALO, &
       gid, &
       KHALO, &
       COMM_world_in, &
       PRC_next_in, &
       COMM_vsize_max_in )
    use scale_prc_cartesC, only: &
       PRC_next
    implicit none

    integer, intent(in)  :: KA, KS, KE
    integer, intent(in)  :: IA, IS, IE
    integer, intent(in)  :: JA, JS, JE
    integer, intent(in)  :: IHALO, JHALO
    integer, intent(out) :: gid
    integer, intent(in), optional :: KHALO
    integer, intent(in), optional :: COMM_world_in
    integer, intent(in), optional :: PRC_next_in(26)
    integer, intent(in), optional :: COMM_vsize_max_in
    integer :: IMAX, JMAX
    integer :: nreq_NS, nreq_WE, nreq_4C, nreq_UD
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, PRC_HAS_D, PRC_HAS_U
    integer :: svar, shalo, size

    if ( .not. initialized ) then
       LOG_ERROR("COMM_regist",*) 'COMM_setup must be called before calling COMM_regist'
       call PRC_abort
    end if

    COMM_gid = COMM_gid + 1
    if ( COMM_gid > COMM_gid_max ) then
       LOG_ERROR("COMM_regist",*) 'number of registed grid size exceeds the limit'
       call PRC_abort
    end if
    gid = COMM_gid

    if ( IA < IHALO * 3 ) then
       LOG_ERROR("COMM_regist",*) 'IA must be >= IHALO * 3'
       call PRC_abort
    end if
    if ( JA < JHALO * 3 ) then
       LOG_ERROR("COMM_regist",*) 'JA must be >= JHALO * 3'
       call PRC_abort
    end if

    if( present(KHALO) ) then
       if ( KA < KHALO * 3 ) then
          LOG_ERROR("COMM_regist",*) 'KA must be >= KHALO * 3'
          call PRC_abort
       end if
    endif

    IMAX = IE - IS + 1
    JMAX = JE - JS + 1

    ginfo(gid)%KA    = KA
    ginfo(gid)%IA    = IA
    ginfo(gid)%IS    = IS
    ginfo(gid)%IE    = IE
    ginfo(gid)%IHALO = IHALO
    ginfo(gid)%JA    = JA
    ginfo(gid)%JS    = JS
    ginfo(gid)%JE    = JE
    ginfo(gid)%JHALO = JHALO

    nreq_NS  = 2 !--- send x 1, recv x 1
    nreq_WE  = 2 !--- send x 1, recv x 1
    nreq_4C  = 2 !--- send x 1, recv x 1
    nreq_UD  = 2

    if ( COMM_USE_MPI_PC ) then
       ginfo(gid)%nreq_MAX = 3 * 2 * nreq_NS + 3 * 2 * nreq_WE + 3 * 4 * nreq_4C + 2 * nreq_UD + 1
    else
       ginfo(gid)%nreq_MAX = 3 * 2 * nreq_NS + 3 * 2 * nreq_WE + 3 * 4 * nreq_4C + 2 * nreq_UD
    end if

    ! neighborhood ranks
    if( present(COMM_world_in) ) then
       ginfo(gid)%COMM_world    = COMM_world_in
    else
       ginfo(gid)%COMM_world    = COMM_world
    endif
    if( present(PRC_next_in) ) then
       ginfo(gid)%PRC_next(1:26) = PRC_next_in(1:26)
    else
       ginfo(gid)%PRC_next(1:26) = PRC_next(1:26)
    endif

    if( present(COMM_vsize_max_in) ) then
       ginfo(gid)%COMM_vsize_max = COMM_vsize_max_in
    else
       ginfo(gid)%COMM_vsize_max = COMM_vsize_max
    endif

    ginfo(gid)%size2D_NS  = IMAX * JHALO
    ginfo(gid)%size2D_WE  = JMAX * IHALO
    ginfo(gid)%size2D_4C  =        IHALO * JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    if( PRC_HAS_D .OR. PRC_HAS_U ) then
       if( .NOT. present(KHALO) ) then
       LOG_ERROR("COMM_regist",*) 'KHALO shold be set to enable halo communication for 3D topology'
       call PRC_abort
       endif
    endif

    ginfo(gid)%KS    = 1
    ginfo(gid)%KE    = KA
    ginfo(gid)%KHALO = 0
    if( present(KHALO) ) then
       ginfo(gid)%KHALO = KHALO
       if( PRC_HAS_D ) ginfo(gid)%KS = KS
       if( PRC_HAS_U ) ginfo(gid)%KE = KE
    endif

    ginfo(gid)%size1D_KL = KA
    if( PRC_HAS_D ) ginfo(gid)%size1D_KL = ginfo(gid)%size1D_KL - (KS-1)
    if( PRC_HAS_U ) ginfo(gid)%size1D_KL = ginfo(gid)%size1D_KL - (KA-KE)

    size = ginfo(gid)%size2D_WE * ginfo(gid)%size1D_KL
    allocate( ginfo(gid)%recvpack_W2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2W(size, ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%recvpack_E2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2E(size, ginfo(gid)%COMM_vsize_max) )

    size = ginfo(gid)%size2D_NS * ginfo(gid)%size1D_KL
    allocate( ginfo(gid)%recvpack_S2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2S(size, ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%recvpack_N2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2N(size, ginfo(gid)%COMM_vsize_max) )

    size = ginfo(gid)%size2D_4C * ginfo(gid)%size1D_KL
    allocate( ginfo(gid)%recvpack_SE2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SE(size, ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%recvpack_SW2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SW(size, ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%recvpack_NE2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NE(size, ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%recvpack_NW2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NW(size, ginfo(gid)%COMM_vsize_max) )

    ginfo(gid)%size2D_UD = IMAX * JMAX
    if( PRC_HAS_D ) then
       size = ginfo(gid)%size2D_UD * KHALO
       allocate( ginfo(gid)%recvpack_D2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2D(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_WE * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_WD2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2WD(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_ED2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2ED(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_NS * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_SD2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SD(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_ND2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2ND(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_4C * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_SED2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SED(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_SWD2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SWD(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_NED2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NED(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_NWD2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NWD(size, ginfo(gid)%COMM_vsize_max) )
    endif

    if( PRC_HAS_U ) then
       size = ginfo(gid)%size2D_UD * KHALO
       allocate( ginfo(gid)%recvpack_U2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2U(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_WE * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_WU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2WU(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_EU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2EU(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_NS * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_SU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SU(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_NU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NU(size, ginfo(gid)%COMM_vsize_max) )

       size = ginfo(gid)%size2D_4C * ginfo(gid)%KHALO
       allocate( ginfo(gid)%recvpack_SEU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SEU(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_SWU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2SWU(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_NEU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NEU(size, ginfo(gid)%COMM_vsize_max) )
       allocate( ginfo(gid)%recvpack_NWU2P(size, ginfo(gid)%COMM_vsize_max), ginfo(gid)%sendpack_P2NWU(size, ginfo(gid)%COMM_vsize_max) )
    endif

#ifdef DEBUG
    allocate( ginfo(gid)%use_packbuf(ginfo(gid)%COMM_vsize_max) )
    ginfo(gid)%use_packbuf(:) = .false.
#endif

    allocate( ginfo(gid)%req_cnt (                     ginfo(gid)%COMM_vsize_max) )
    allocate( ginfo(gid)%req_list(ginfo(gid)%nreq_MAX, ginfo(gid)%COMM_vsize_max) )
    ginfo(gid)%req_cnt (:)   = -1
    ginfo(gid)%req_list(:,:) = MPI_REQUEST_NULL

    if ( COMM_USE_MPI_PC ) then
       ginfo(gid)%vars_id = 0
       allocate( ginfo(gid)%preq_cnt (                      COMM_vsize_max_pc) )
       allocate( ginfo(gid)%preq_list(ginfo(gid)%nreq_MAX+1,COMM_vsize_max_pc) )
       ginfo(gid)%preq_cnt (:)   = -1
       ginfo(gid)%preq_list(:,:) = MPI_REQUEST_NULL

       allocate( ginfo(gid)%pseqid(COMM_vsize_max_pc) )
    end if

    !svar = RP*KA*IA*JA
    if( PRC_HAS_D .OR. PRC_HAS_U ) then
       svar = RP*(KE-KS+1+KHALO*2)*(IE-IS+1+IHALO*2)*(JE-JS+1+JHALO*2)
       shalo = RP*( (KE-KS+1+KHALO*2)*(2*(IE-IS+1+IHALO*2)*JHALO+2*JMAX*IHALO) + 2*KHALO*IMAX*JMAX )
    else
       svar = RP*KA*(IE-IS+1+IHALO*2)*(JE-JS+1+JHALO*2)
       shalo = RP*KA*(2*(IE-IS+1+IHALO*2)*JHALO+2*JMAX*IHALO)
    endif

    LOG_NEWLINE
    LOG_INFO("COMM_regist",*) 'Register grid: id=', gid
    LOG_INFO_CONT(*)          'Data size of var (3D,including halo) [byte] : ', svar
    LOG_INFO_CONT(*)          'Data size of halo                    [byte] : ', shalo
    LOG_INFO_CONT(*)          'Ratio of halo against the whole 3D grid     : ', real(shalo) / real(svar)

    return
  end subroutine COMM_regist

  !-----------------------------------------------------------------------------
  !> Finalize
  subroutine COMM_finalize
    implicit none

    integer :: gid
    integer :: i, j, ierr
    logical :: PRC_HAS_D, PRC_HAS_U
    !---------------------------------------------------------------------------

    do gid = 1, COMM_gid
       deallocate( ginfo(gid)%recvpack_W2P,  ginfo(gid)%sendpack_P2W )
       deallocate( ginfo(gid)%recvpack_E2P,  ginfo(gid)%sendpack_P2E )
       deallocate( ginfo(gid)%recvpack_S2P,  ginfo(gid)%sendpack_P2S )
       deallocate( ginfo(gid)%recvpack_N2P,  ginfo(gid)%sendpack_P2N )
       deallocate( ginfo(gid)%recvpack_SE2P, ginfo(gid)%sendpack_P2SE )
       deallocate( ginfo(gid)%recvpack_SW2P, ginfo(gid)%sendpack_P2SW )
       deallocate( ginfo(gid)%recvpack_NE2P, ginfo(gid)%sendpack_P2NE )
       deallocate( ginfo(gid)%recvpack_NW2P, ginfo(gid)%sendpack_P2NW )

       PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
       if( PRC_HAS_D ) then
          deallocate( ginfo(gid)%recvpack_D2P,   ginfo(gid)%sendpack_P2D )
          deallocate( ginfo(gid)%recvpack_WD2P,  ginfo(gid)%sendpack_P2WD )
          deallocate( ginfo(gid)%recvpack_ED2P,  ginfo(gid)%sendpack_P2ED )
          deallocate( ginfo(gid)%recvpack_SD2P,  ginfo(gid)%sendpack_P2SD )
          deallocate( ginfo(gid)%recvpack_ND2P,  ginfo(gid)%sendpack_P2ND )
          deallocate( ginfo(gid)%recvpack_SED2P, ginfo(gid)%sendpack_P2SED )
          deallocate( ginfo(gid)%recvpack_SWD2P, ginfo(gid)%sendpack_P2SWD )
          deallocate( ginfo(gid)%recvpack_NED2P, ginfo(gid)%sendpack_P2NED )
          deallocate( ginfo(gid)%recvpack_NWD2P, ginfo(gid)%sendpack_P2NWD )
       endif
       PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL
       if( PRC_HAS_U ) then
          deallocate( ginfo(gid)%recvpack_U2P,   ginfo(gid)%sendpack_P2U )
          deallocate( ginfo(gid)%recvpack_WU2P,  ginfo(gid)%sendpack_P2WU )
          deallocate( ginfo(gid)%recvpack_EU2P,  ginfo(gid)%sendpack_P2EU )
          deallocate( ginfo(gid)%recvpack_SU2P,  ginfo(gid)%sendpack_P2SU )
          deallocate( ginfo(gid)%recvpack_NU2P,  ginfo(gid)%sendpack_P2NU )
          deallocate( ginfo(gid)%recvpack_SEU2P, ginfo(gid)%sendpack_P2SEU )
          deallocate( ginfo(gid)%recvpack_SWU2P, ginfo(gid)%sendpack_P2SWU )
          deallocate( ginfo(gid)%recvpack_NEU2P, ginfo(gid)%sendpack_P2NEU )
          deallocate( ginfo(gid)%recvpack_NWU2P, ginfo(gid)%sendpack_P2NWU )
       endif

#ifdef DEBUG
       deallocate( ginfo(gid)%use_packbuf )
#endif

       deallocate( ginfo(gid)%req_cnt )
       deallocate( ginfo(gid)%req_list )

       if ( COMM_USE_MPI_PC ) then
          do j = 1, COMM_vsize_max_pc
             do i = 1, ginfo(gid)%nreq_MAX+1
                if (ginfo(gid)%preq_list(i,j) .NE. MPI_REQUEST_NULL) &
                     call MPI_REQUEST_FREE(ginfo(gid)%preq_list(i,j), ierr)
             enddo
          enddo
          deallocate( ginfo(gid)%preq_cnt )
          deallocate( ginfo(gid)%preq_list )
          deallocate( ginfo(gid)%pseqid )
          ginfo(gid)%vars_id = 0
       end if

    end do

    COMM_gid = 0
    initialized = .false.

    return
  end subroutine COMM_finalize

  !-----------------------------------------------------------------------------
  !> Register variables
  subroutine COMM_vars_init( &
       varname, &
       var,     &
       vid,     &
       gid,     &
       recv_dir )
    implicit none

    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID
    integer,  intent(in), optional  :: gid
    logical,  intent(in), optional  :: recv_dir(26)
    integer :: gid_
    logical :: recv_dir_(26)
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars_init",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       LOG_ERROR("COMM_vars_init",*) 'vid exceeds max', vid, ginfo(gid_)%COMM_vsize_max, gid
       call PRC_abort
    end if

    if ( COMM_USE_MPI_PC ) then

       ginfo(gid_)%vars_id = ginfo(gid_)%vars_id + 1
       if ( ginfo(gid_)%vars_id > COMM_vsize_max_pc ) then
          LOG_ERROR("COMM_vars_init",*) 'number of variable for MPI PC exceeds max', ginfo(gid_)%vars_id, COMM_vsize_max_pc
          call PRC_abort
       end if

       recv_dir_ = .false.
       if( present(recv_dir) ) then
          recv_dir_ = recv_dir
       else
          ! default (only neighbor directions)
          recv_dir_(PRC_N) = .true.
          recv_dir_(PRC_E) = .true.
          recv_dir_(PRC_S) = .true.
          recv_dir_(PRC_W) = .true.
          recv_dir_(PRC_U) = .true.
          recv_dir_(PRC_D) = .true.
       endif
       ! invalid directions
       recv_dir_(PRC_NWD) = .false.
       recv_dir_(PRC_NED) = .false.
       recv_dir_(PRC_SWD) = .false.
       recv_dir_(PRC_SED) = .false.
       recv_dir_(PRC_NWU) = .false.
       recv_dir_(PRC_NEU) = .false.
       recv_dir_(PRC_SWU) = .false.
       recv_dir_(PRC_SEU) = .false.

       call PROF_rapstart('COMM_init_pers', 3)
       call vars_init_mpi_pc(var, gid_, ginfo(gid_)%vars_id, vid, recv_dir_)
       call PROF_rapend  ('COMM_init_pers', 3)

       vid = ginfo(gid_)%vars_id + ginfo(gid_)%COMM_vsize_max

       LOG_INFO("COMM_vars_init",'(1x,A,I3.3,A,I3.3,2A)') 'Initialize variable (grid ID = ', gid_, '): ID = ', vid, &
                                                                                       ', name = ', trim(varname)

    end if

    return
  end subroutine COMM_vars_init

  !-----------------------------------------------------------------------------
  !> Register variables
  subroutine COMM_vars8_init_single( &
       varname, &
       var,     &
       vid,     &
       gid      )
    implicit none

    character(len=*), intent(in)    :: varname    !< variable name
    real(RP),         intent(inout) :: var(:,:,:) !< variable array for register
    integer,          intent(inout) :: vid        !< variable ID
    integer,          intent(in), optional :: gid

    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars8_init",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       LOG_ERROR("COMM_vars8_init",*) 'vid exceeds max', vid, ginfo(gid_)%COMM_vsize_max
       call PRC_abort
    end if

    if ( COMM_USE_MPI_PC ) then

       ginfo(gid_)%vars_id = ginfo(gid_)%vars_id + 1
       if ( ginfo(gid_)%vars_id > COMM_vsize_max_pc ) then
          LOG_ERROR("COMM_vars8_init",*) 'number of variable for MPI PC exceeds max', ginfo(gid_)%vars_id, COMM_vsize_max_pc
          call PRC_abort
       end if

       call PROF_rapstart('COMM_init_pers', 3)
       call vars8_init_mpi_pc(var, gid_, ginfo(gid_)%vars_id, vid)
       call PROF_rapend  ('COMM_init_pers', 3)

       vid = ginfo(gid_)%vars_id + ginfo(gid_)%COMM_vsize_max

       LOG_INFO("COMM_vars8_init",'(1x,A,I3.3,A,I3.3,2A)') 'Initialize variable (grid ID = ', gid_, '): ID = ', vid, &
                                                                                       ', name = ', trim(varname)

    end if

    return
  end subroutine COMM_vars8_init_single

  !-----------------------------------------------------------------------------
  !> Register variables
  subroutine COMM_vars8_init_multiple( &
       varname, &
       var,     &
       vids,    &
       gid      )
    implicit none

    character(len=*), intent(in)    :: varname(:)    !< variable name
    real(RP),         intent(inout) :: var(:,:,:,:)  !< variable array for register
    integer,          intent(inout) :: vids(:)       !< variable ID
    integer,          intent(in), optional :: gid

    integer :: v
    integer :: vars_ids(size(vids))
    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars8_init",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    do v = 1, size(vids)
       if ( vids(v) > ginfo(gid_)%COMM_vsize_max ) then
          LOG_ERROR("COMM_vars8_init",*) 'vid exceeds max', vids(v), ginfo(gid_)%COMM_vsize_max
          call PRC_abort
       end if
    enddo

    if ( COMM_USE_MPI_PC ) then

       do v = 1, size(vids)
          ginfo(gid_)%vars_id = ginfo(gid_)%vars_id + 1
          if ( ginfo(gid_)%vars_id > COMM_vsize_max_pc ) then
             LOG_ERROR("COMM_vars8_init",*) 'number of variable for MPI PC exceeds max', ginfo(gid_)%vars_id, COMM_vsize_max_pc
             call PRC_abort
          end if
          vars_ids(v) = ginfo(gid_)%vars_id
       enddo

       call PROF_rapstart('COMM_init_pers', 3)
       call vars8_init_mpi_pc_multiple(var, gid_, vars_ids, vids)
       call PROF_rapend  ('COMM_init_pers', 3)

       vids = vars_ids + ginfo(gid_)%COMM_vsize_max
       do v = 1, size(vids)
          LOG_INFO("COMM_vars8_init",'(1x,A,I3.3,A,I3.3,2A)') 'Initialize variable (grid ID = ', gid_, '): ID = ', vids(v), &
                                                                                          ', name = ', trim(varname(v))
       enddo

    end if

    return
  end subroutine COMM_vars8_init_multiple

  !-----------------------------------------------------------------------------
  subroutine COMM_pack(var, vid, gid, recv_dir )
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication
    integer,  intent(in)    :: vid        !< request ID
    integer,  intent(in), optional :: gid
    logical,  intent(in), optional :: recv_dir(26)
    logical :: recv_dir_(26)
    integer :: gid_, vid_, seqid

    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif

    call pack_3D(var(:,:,:), gid_, seqid, recv_dir )

    return
 end subroutine COMM_pack

  subroutine COMM_unpack(var, vid, FILL_BND, gid, recv_dir )
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication
    integer,  intent(in)    :: vid        !< request ID
    logical, intent(in), optional :: FILL_BND
    integer,  intent(in), optional :: gid
    logical,  intent(in), optional :: recv_dir(26)
    logical :: recv_dir_(26)
    integer :: gid_, vid_, seqid

    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif

    call unpack_3D(var(:,:,:), gid_, seqid, recv_dir )

    return
 end subroutine COMM_unpack

  !-----------------------------------------------------------------------------
  subroutine COMM_vars_3D(var, vid, gid, recv_dir, pack )
    implicit none

    real(RP), intent(inout) :: var(:,:,:) !< atmospheric 3D variable to communication
    integer,  intent(in)    :: vid        !< request ID
    integer,  intent(in), optional :: gid
    logical,  intent(in), optional :: recv_dir(26)
    logical,  intent(in), optional :: pack
    logical :: recv_dir_(26)
    integer :: gid_, vid_, seqid
    logical :: pack_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars_3D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    recv_dir_ = .false.
    if( present(recv_dir) ) then
       recv_dir_ = recv_dir
    else
       ! default (only neighbor directions)
       recv_dir_(PRC_N) = .true.
       recv_dir_(PRC_E) = .true.
       recv_dir_(PRC_S) = .true.
       recv_dir_(PRC_W) = .true.
       recv_dir_(PRC_U) = .true.
       recv_dir_(PRC_D) = .true.
    endif
    ! invalid directions
    recv_dir_(PRC_NWD) = .false.
    recv_dir_(PRC_NED) = .false.
    recv_dir_(PRC_SWD) = .false.
    recv_dir_(PRC_SED) = .false.
    recv_dir_(PRC_NWU) = .false.
    recv_dir_(PRC_NEU) = .false.
    recv_dir_(PRC_SWU) = .false.
    recv_dir_(PRC_SEU) = .false.

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif


    pack_ = .true.
    if(present(pack)) pack_ = pack

    if( pack_ ) then

#ifdef DEBUG
    if ( ginfo(gid_)%use_packbuf(seqid) ) then
       LOG_ERROR("vars_3D_mpi",*) 'packing buffer is already used', seqid
       call PRC_abort
    end if
    ginfo(gid_)%use_packbuf(seqid) = .true.
#endif

    call PROF_rapstart('COMM_pack', 3)
    !$omp parallel
    call pack_3D(var(:,:,:), gid_, seqid, recv_dir_ )
    !$omp end parallel
    call PROF_rapend('COMM_pack', 3)

 endif

    if( vid > ginfo(gid_)%COMM_vsize_max ) then
       call PROF_rapstart('COMM_vars_pers', 3)
       call vars_3D_mpi_pc(gid_, vid_)
       call PROF_rapend('COMM_vars_pers', 3)
    else
       call PROF_rapstart('COMM_vars', 3)
       call vars_3D_mpi(gid_, vid_, recv_dir_)
       call PROF_rapend('COMM_vars', 3)
    endif

    return
  end subroutine COMM_vars_3D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars8_3D(var, vid, gid)
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: vid
    integer,  intent(in), optional :: gid

    logical :: recv_dir_(26)
    integer :: gid_, vid_, seqid
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars_3D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif

    recv_dir_ = .true.

#ifdef DEBUG
    if ( ginfo(gid_)%use_packbuf(seqid) ) then
       LOG_ERROR("vars_3D_mpi",*) 'packing buffer is already used', seqid
       call PRC_abort
    end if
    ginfo(gid_)%use_packbuf(seqid) = .true.
#endif

    call PROF_rapstart('COMM_pack', 3)
    !$omp parallel
    call pack_3D(var(:,:,:), gid_, seqid, recv_dir_ )
    !$omp end parallel
    call PROF_rapend('COMM_pack', 3)

    if( vid > ginfo(gid_)%COMM_vsize_max ) then
       call PROF_rapstart('COMM_vars_pers', 3)
       call vars_3D_mpi_pc(gid_, vid_)
       call PROF_rapend('COMM_vars_pers', 3)
    else
       call PROF_rapstart('COMM_vars', 3)
       call vars8_3D_mpi(gid_, vid_)
       call PROF_rapend('COMM_vars', 3)
    endif

    return
  end subroutine COMM_vars8_3D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars8_3D_multiple(var, vids, gid)
    implicit none

    real(RP), intent(inout) :: var(:,:,:,:)
    integer,  intent(in)    :: vids(:)
    integer,  intent(in), optional :: gid
    integer :: v, vid, vid_, seqid
    logical :: recv_dir_(26)
    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars_3D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

#ifdef DEBUG
    do v = 1, size(vids)
       vid = vids(v)
       if ( vid > ginfo(gid_)%COMM_vsize_max ) then
          vid_ = vid-ginfo(gid_)%COMM_vsize_max
          seqid = ginfo(gid_)%pseqid(vid_)
       else
          vid_ = vid
          seqid = vid_
       endif
       if ( ginfo(gid_)%use_packbuf(seqid) ) then
          LOG_ERROR("vars_3D_mpi",*) 'packing buffer is already used', seqid
          call PRC_abort
       endif
    enddo
    ginfo(gid_)%use_packbuf(seqid) = .true.
#endif

    recv_dir_ = .true.

    call PROF_rapstart('COMM_pack', 3)
    !$omp parallel private(v,vid,vid_,seqid)
    do v = 1, size(vids)
       vid = vids(v)
       if ( vid > ginfo(gid_)%COMM_vsize_max ) then
          vid_ = vid-ginfo(gid_)%COMM_vsize_max
          seqid = ginfo(gid_)%pseqid(vid_)
       else
          vid_ = vid
          seqid = vid_
       endif
       call pack_3D(var(:,:,:,v), gid_, seqid, recv_dir_ )
    enddo
    !$omp end parallel
    call PROF_rapend('COMM_pack', 3)

    vid = vids(1)
    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
    else
       vid_ = vid
    endif

    if( vid > ginfo(gid_)%COMM_vsize_max ) then
       call PROF_rapstart('COMM_vars_pers', 3)
       call vars_3D_mpi_pc(gid_, vid_)
       call PROF_rapend('COMM_vars_pers', 3)
    else
       call PROF_rapstart('COMM_vars', 3)
       call vars8_3D_mpi(gid_, vid_, size(vids))
       call PROF_rapend('COMM_vars', 3)
    endif

    return
  end subroutine COMM_vars8_3D_multiple

  !-----------------------------------------------------------------------------
  subroutine COMM_wait_3D(var, vid, FILL_BND, gid, recv_dir, unpack )
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer, intent(in)     :: vid
    logical, intent(in), optional :: FILL_BND
    integer, intent(in), optional :: gid
    logical,  intent(in), optional :: recv_dir(26)
    logical, intent(in), optional :: unpack
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: FILL_BND_
    integer :: gid_, vid_, seqid
    logical :: recv_dir_(26)
    logical :: unpack_
    !---------------------------------------------------------------------------

    FILL_BND_ = .true.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_wait_3D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    recv_dir_ = .true.
    if( present(recv_dir) ) then
       recv_dir_ = recv_dir
    endif

   if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       call PROF_rapstart('COMM_wait_pers', 3)
       call wait_3D_mpi_pc(gid_, vid_)
       call PROF_rapend  ('COMM_wait_pers', 3)
    else
       call PROF_rapstart('COMM_wait', 3)
       call wait_3D_mpi(gid_, vid_)
       call PROF_rapend  ('COMM_wait', 3)
    endif

    unpack_ = .true.
    if(present(unpack)) unpack_ = unpack

    if( unpack_ ) then

    call PROF_rapstart('COMM_unpack', 3)
    !$omp parallel
    call unpack_3D(var, gid_, seqid, recv_dir_)
    !$omp end parallel
    call PROF_rapend('COMM_unpack', 3)

#ifdef DEBUG
       ginfo(gid_)%use_packbuf(seqid) = .false.
#endif

    ! copy inner data to boundary
    PRC_HAS_W = ginfo(gid_)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid_)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid_)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid_)%PRC_next(PRC_S) /= MPI_PROC_NULL

    if ( .NOT. ( PRC_HAS_N .AND. PRC_HAS_S .AND. PRC_HAS_W .AND. PRC_HAS_E ) ) then
       if ( FILL_BND_ ) then
          !$omp parallel
          call copy_boundary_3D(var, gid_)
          !$omp end parallel
       end if
    end if

    endif

    return
  end subroutine COMM_wait_3D

  !-----------------------------------------------------------------------------
  subroutine COMM_wait_3D_multiple(var, vids, FILL_BND, gid)
    implicit none

    real(RP), intent(inout) :: var(:,:,:,:)
    integer, intent(in)     :: vids(:)
    logical, intent(in), optional :: FILL_BND
    integer, intent(in), optional :: gid

    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: FILL_BND_
    logical :: recv_dir_(26)
    integer :: v, vid, vid_, seqid
    integer :: gid_
    !---------------------------------------------------------------------------

    FILL_BND_ = .true.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_wait_3D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    recv_dir_ = .true.

    vid = vids(1)
    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       vid_ = vid-ginfo(gid_)%COMM_vsize_max
       seqid = ginfo(gid_)%pseqid(vid_)
    else
       vid_ = vid
       seqid = vid_
    endif

    if ( vid > ginfo(gid_)%COMM_vsize_max ) then
       call PROF_rapstart('COMM_wait_pers', 3)
       call wait_3D_mpi_pc(gid_, vid_)
       call PROF_rapend  ('COMM_wait_pers', 3)
    else
       call PROF_rapstart('COMM_wait', 3)
       call wait_3D_mpi(gid_, vid_)
       call PROF_rapend  ('COMM_wait', 3)
    endif

    call PROF_rapstart('COMM_unpack', 3)
    !$omp parallel private(v,vid,vid_,seqid)
    do v = 1, size(vids)
       vid = vids(v)
       if ( vid > ginfo(gid_)%COMM_vsize_max ) then
          vid_ = vid-ginfo(gid_)%COMM_vsize_max
          seqid = ginfo(gid_)%pseqid(vid_)
       else
          vid_ = vid
          seqid = vid_
       endif
       call unpack_3D(var(:,:,:,v), gid_, seqid, recv_dir_)
    enddo
    !$omp end parallel
    call PROF_rapend('COMM_unpack', 3)

#ifdef DEBUG
    do v = 1, size(vids)
       vid = vids(v)
       if ( vid > ginfo(gid_)%COMM_vsize_max ) then
          vid_ = vid-ginfo(gid_)%COMM_vsize_max
          seqid = ginfo(gid_)%pseqid(vid_)
       else
          vid_ = vid
          seqid = vid_
       endif
       ginfo(gid_)%use_packbuf(seqid) = .false.
    enddo
#endif

    ! copy inner data to boundary
    PRC_HAS_W = ginfo(gid_)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid_)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid_)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid_)%PRC_next(PRC_S) /= MPI_PROC_NULL

    if ( .NOT. ( PRC_HAS_N .AND. PRC_HAS_S .AND. PRC_HAS_W .AND. PRC_HAS_E ) ) then
       if ( FILL_BND_ ) then
          !$omp parallel private(v,vid,vid_,seqid)
          do v = 1, size(vids)
             call copy_boundary_3D(var(:,:,:,v), gid_)
          enddo
          !$omp end parallel
       end if
    end if

    return
  end subroutine COMM_wait_3D_multiple

  !-----------------------------------------------------------------------------
  subroutine COMM_vars_2D(var, vid, gid)
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: vid
    integer,  intent(in), optional :: gid

    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars_2D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    call PROF_rapstart('COMM_vars', 3)
    call vars_2D_mpi(var, gid_, vid)
    call PROF_rapend  ('COMM_vars', 3)

    return
  end subroutine COMM_vars_2D

  !-----------------------------------------------------------------------------
  subroutine COMM_vars8_2D(var, vid, gid)

    implicit none
    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: vid
    integer,  intent(in), optional :: gid

    integer :: gid_
    !---------------------------------------------------------------------------

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_vars8_2D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    call PROF_rapstart('COMM_vars', 3)
    call vars8_2D_mpi(var, gid_, vid)
    call PROF_rapend  ('COMM_vars', 3)

    return
  end subroutine COMM_vars8_2D

  !-----------------------------------------------------------------------------
  subroutine COMM_wait_2D(var, vid, FILL_BND, gid)
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: vid
    logical,  intent(in), optional :: FILL_BND
    integer,  intent(in), optional :: gid

    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: FILL_BND_
    integer :: gid_
    !---------------------------------------------------------------------------

    FILL_BND_ = .true.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    gid_ = 1
    if ( present(gid) ) gid_ = gid
    if ( gid_ > COMM_gid_max ) then
       LOG_ERROR("COMM_wait_2D",*) 'gid is invalid', gid_, COMM_gid_max
       call PRC_abort
    end if

    call PROF_rapstart('COMM_wait', 3)
    call wait_2D_mpi(var, gid_, vid)
    call PROF_rapend  ('COMM_wait', 3)

    PRC_HAS_W = ginfo(gid_)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid_)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid_)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid_)%PRC_next(PRC_S) /= MPI_PROC_NULL
    if( .NOT. ( PRC_HAS_N .AND. PRC_HAS_S .AND. PRC_HAS_W .AND. PRC_HAS_E ) ) then
       if ( FILL_BND_ ) then
          !$omp parallel
          call copy_boundary_2D(var, gid_)
          !$omp end parallel
       end if
    end if

    return
  end subroutine COMM_wait_2D

  !-----------------------------------------------------------------------------
  !> calculate horizontal mean (global total with communication) 2D
  subroutine COMM_horizontal_mean_2D( &
       IA, IS, IE, JA, JS, JE, &
       var,    &
       varmean )
    use scale_const, only: &
       CONST_UNDEF
    implicit none

    integer,  intent(in)  :: IA, IS, IE
    integer,  intent(in)  :: JA, JS, JE
    real(RP), intent(in)  :: var(IA,JA) !< 2D value

    real(RP), intent(out) :: varmean  !< horizontal mean

    real(DP) :: stat(2)
    real(DP) :: allstat(2)
    real(DP) :: zerosw

    integer :: ierr
    integer :: i, j
    !---------------------------------------------------------------------------

    stat(:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
       if ( abs(var(i,j)) < abs(CONST_UNDEF) ) then
          stat(1) = stat(1) + var(i,j)
          stat(2) = stat(2) + 1.0_DP
       endif
    enddo
    enddo

    ! All reduce
    ! [NOTE] always communicate globally
    call PROF_rapstart('COMM_Allreduce', 3)
    call MPI_Allreduce( stat,                 &
                        allstat,              &
                        2,                    &
                        MPI_DOUBLE_PRECISION, &
                        MPI_SUM,              &
                        COMM_world,           &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 3)

    zerosw = 0.5_DP - sign(0.5_DP, allstat(1) - 1.E-12_DP )
    varmean = allstat(1) / ( allstat(2) + zerosw ) * ( 1.0_DP - zerosw )
    !LOG_INFO("COMM_horizontal_mean_2D",*) varmean, allstat(1), allstat(2)

    return
  end subroutine COMM_horizontal_mean_2D

  !-----------------------------------------------------------------------------
  !> calculate horizontal mean (global total with communication) 3D
  subroutine COMM_horizontal_mean_3D( &
       KA, IA, IS, IE, JA, JS, JE, &
       var,    &
       varmean )
    use scale_const, only: &
       CONST_UNDEF
    implicit none

    integer,  intent(in)  :: KA
    integer,  intent(in)  :: IA, IS, IE
    integer,  intent(in)  :: JA, JS, JE
    real(RP), intent(in)  :: var(KA,IA,JA) !< 3D value

    real(RP), intent(out) :: varmean(KA)   !< horizontal mean

    real(DP) :: stat   (KA,2)
    real(DP) :: allstat(KA,2)
    real(DP) :: zerosw

    integer :: ierr
    integer :: k, i, j
    !---------------------------------------------------------------------------

    stat(:,:) = 0.0_DP
    do j = JS, JE
    do i = IS, IE
    do k = 1,  KA
       if ( abs(var(k,i,j)) < abs(CONST_UNDEF) ) then
          stat(k,1) = stat(k,1) + var(k,i,j)
          stat(k,2) = stat(k,2) + 1.0_DP
       endif
    enddo
    enddo
    enddo

    ! All reduce
    ! [NOTE] always communicate globally
    call PROF_rapstart('COMM_Allreduce', 3)
    call MPI_Allreduce( stat,                 &
                        allstat,              &
                        KA * 2,               &
                        MPI_DOUBLE_PRECISION, &
                        MPI_SUM,              &
                        COMM_world,           &
                        ierr                  )
    call PROF_rapend  ('COMM_Allreduce', 3)

    do k = 1, KA
       zerosw = 0.5_DP - sign(0.5_DP, allstat(k,2) - 1.E-12_DP )
       varmean(k) = allstat(k,1) / ( allstat(k,2) + zerosw ) * ( 1.0_DP - zerosw )
       !LOG_INFO("COMM_horizontal_mean_3D",*) k, varmean(k), allstatval(k), allstatcnt(k)
    enddo

    return
  end subroutine COMM_horizontal_mean_3D

  !-----------------------------------------------------------------------------
  !> Get data from whole process value in 2D field
  subroutine COMM_gather_2D( &
       IA, JA, &
       send, &
       recv  )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)  :: IA, JA      !< dimension size
    real(RP), intent(in)  :: send(IA,JA) !< send buffer

    real(RP), intent(out) :: recv(:,:,:) !< receive buffer (IA,JA,nprcs)

    integer :: sendcounts, recvcounts
    integer :: ierr
    !---------------------------------------------------------------------------

    sendcounts = IA * JA
    recvcounts = IA * JA

    call MPI_GATHER( send(:,:),      &
                     sendcounts,     &
                     COMM_datatype,  &
                     recv(:,:,:),    &
                     recvcounts,     &
                     COMM_datatype,  &
                     PRC_masterrank, &
                     COMM_world,     &
                     ierr            )

    return
  end subroutine COMM_gather_2D

  !-----------------------------------------------------------------------------
  !> Get data from whole process value in 3D field
  subroutine COMM_gather_3D( &
       KA, IA, JA, &
       send, &
       recv  )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)  :: KA, IA, JA     !< dimension size
    real(RP), intent(in)  :: send(KA,IA,JA) !< send buffer

    real(RP), intent(out) :: recv(:,:,:,:) !< receive buffer(KA,IA,JA,nprcs)

    integer :: sendcounts, recvcounts
    integer :: ierr
    !---------------------------------------------------------------------------

    sendcounts = KA * IA * JA
    recvcounts = KA * IA * JA

    call MPI_GATHER( send(:,:,:),    &
                     sendcounts,     &
                     COMM_datatype,  &
                     recv(:,:,:,:),  &
                     recvcounts,     &
                     COMM_datatype,  &
                     PRC_masterrank, &
                     COMM_world,     &
                     ierr            )

    return
  end subroutine COMM_gather_3D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar field
  subroutine COMM_bcast_SCR_SP( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    real(SP), intent(inout) :: var  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_SCR_SP
  subroutine COMM_bcast_SCR_DP( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    real(DP), intent(inout) :: var  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_SCR_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 1D field
  subroutine COMM_bcast_1D_SP( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA       !< dimension size

    real(SP), intent(inout) :: var(IA)  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA

    call MPI_BCAST( var(:),         &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_1D_SP
  subroutine COMM_bcast_1D_DP( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA       !< dimension size

    real(DP), intent(inout) :: var(IA)  !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA

    call MPI_BCAST( var(:),         &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_1D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 2D field
  subroutine COMM_bcast_2D_SP( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA, JA     !< dimension size

    real(SP), intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA * JA

    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_2D_SP
  subroutine COMM_bcast_2D_DP( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: IA, JA     !< dimension size

    real(DP), intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA * JA

    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_2D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 3D field
  subroutine COMM_bcast_3D_SP( KA, IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA    !< dimension size

    real(SP), intent(inout) :: var(KA,IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = KA * IA * JA

    call MPI_BCAST( var(:,:,:),     &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_3D_SP
  subroutine COMM_bcast_3D_DP( KA, IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA    !< dimension size

    real(DP), intent(inout) :: var(KA,IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = KA * IA * JA

    call MPI_BCAST( var(:,:,:),     &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_3D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 4D field
  subroutine COMM_bcast_4D_SP( KA, IA, JA, NT, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA, NT   !< dimension size

    real(SP), intent(inout) :: var(KA,IA,JA,NT) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = KA * IA * JA * NT
    if ( KA>0 .AND. IA>0 .AND. JA>0 .AND. NT>0 .AND. &
         counts < 0 ) then
       LOG_ERROR("COMM_bcast_4D",*) 'counts overflow'
       call PRC_abort
    end if

    call MPI_BCAST( var(:,:,:,:),   &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_4D_SP
  subroutine COMM_bcast_4D_DP( KA, IA, JA, NT, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer,  intent(in)    :: KA, IA, JA, NT   !< dimension size

    real(DP), intent(inout) :: var(KA,IA,JA,NT) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = KA * IA * JA * NT
    if ( KA>0 .AND. IA>0 .AND. JA>0 .AND. NT>0 .AND. &
         counts < 0 ) then
       LOG_ERROR("COMM_bcast_4D",*) 'counts overflow'
       call PRC_abort
    end if

    call MPI_BCAST( var(:,:,:,:),   &
                    counts,         &
                    COMM_datatype,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_4D_DP

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar (integer)
  subroutine COMM_bcast_INT_SCR( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(inout) :: var !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_INT_SCR

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 1D field (integer)
  subroutine COMM_bcast_INT_1D( IA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(in)    :: IA      !< dimension size
    integer, intent(inout) :: var(IA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA

    call MPI_BCAST( var(:),         &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_INT_1D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in 2D field (integer)
  subroutine COMM_bcast_INT_2D( IA, JA, var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    integer, intent(in)    :: IA, JA     !< dimension size

    integer, intent(inout) :: var(IA,JA) !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = IA * JA

    call MPI_BCAST( var(:,:),       &
                    counts,         &
                    MPI_INTEGER,    &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_INT_2D

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in scalar (logical)
  subroutine COMM_bcast_LOGICAL_SCR( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    logical, intent(inout) :: var   !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = 1

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_LOGICAL,    &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_LOGICAL_SCR

  !-----------------------------------------------------------------------------
  !> Broadcast data for whole process value in character
  subroutine COMM_bcast_CHARACTER( var )
    use scale_prc, only: &
       PRC_masterrank
    implicit none

    character(len=*), intent(inout) :: var   !< broadcast buffer

    integer :: counts
    integer :: ierr
    !---------------------------------------------------------------------------

    call PROF_rapstart('COMM_Bcast', 3)

    counts = len(var)

    call MPI_BCAST( var,            &
                    counts,         &
                    MPI_CHARACTER,  &
                    PRC_masterrank, &
                    COMM_world,     &
                    ierr            )

    call PROF_rapend('COMM_Bcast', 3)

    return
  end subroutine COMM_bcast_CHARACTER

!-------------------------------------------------------------------------------
! private routines
!-------------------------------------------------------------------------------
  subroutine vars_init_mpi_pc(var, gid, vid, seqid, recv_dir)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: vid
    integer,  intent(in) :: seqid
    logical,  intent(in) :: recv_dir(26)
    integer :: tag
    integer :: ierr
    integer :: vids(1), seqids(1)

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300

#ifdef FJMPI_A64FX
    if( .not. COMM_USE_FJMPI_PC ) then
#endif
       ! register whole array to inner table of MPI and/or lower library
       ! otherwise a lot of sub small segments would be registered
       !call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype,           &
       !   MPI_PROC_NULL, tag+ginfo(gid)%nreq_max+1, ginfo(gid)%COMM_world, &
       !   ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,vid), ierr )

       vids = vid
       seqids = seqid
       call vars_init_mpi_pc_(gid, vids, seqids, recv_dir )

#ifdef FJMPI_A64FX
    else
       vids = vid
       seqids = seqid
       call vars_init_fjmpi_pc_(gid, vids, seqids, recv_dir )
    endif
#endif

    return
  end subroutine vars_init_mpi_pc

  subroutine vars_init_mpi_pc_(gid, vids, seqids, recv_dir, nvar )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in) :: gid
    integer,  intent(in) :: vids(:)
    integer,  intent(in) :: seqids(:)
    logical,  intent(in) :: recv_dir(26)
    integer,  intent(in), optional :: nvar

    integer :: v, vid, vsize, seqid
    integer :: ireq, tag, tagc
    integer :: ierr
    logical :: flag

    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: nreq
    integer :: direction
    integer :: i

    vid = vids(1)
    seqid = seqids(1)
    vsize = size(seqids)

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_SE) ) then
             tagc = 10
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_SW) ) then
             tagc = 20
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_NE) ) then
             tagc = 30
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_NW) ) then
             tagc = 40
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From E
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call MPI_RECV_INIT( ginfo(gid)%recvpack_E2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From W
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call MPI_RECV_INIT( ginfo(gid)%recvpack_W2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call MPI_RECV_INIT( ginfo(gid)%recvpack_S2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! From N
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call MPI_RECV_INIT( ginfo(gid)%recvpack_N2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then
       if( recv_dir(PRC_D) ) then
          ! From D
          tagc = 100
          call MPI_RECV_INIT( ginfo(gid)%recvpack_D2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_U) ) then
          ! From U
          tagc = 200
          call MPI_RECV_INIT( ginfo(gid)%recvpack_U2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call MPI_RECV_INIT( ginfo(gid)%recvpack_ED2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call MPI_RECV_INIT( ginfo(gid)%recvpack_WD2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SD2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call MPI_RECV_INIT( ginfo(gid)%recvpack_ND2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call MPI_RECV_INIT( ginfo(gid)%recvpack_EU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call MPI_RECV_INIT( ginfo(gid)%recvpack_WU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    ! To U HALO
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_D) ) then
          tagc = 100
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2U(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To D HALO
    if( PRC_HAS_D ) then
       if( recv_dir(PRC_U) ) then
          tagc = 200
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2D(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then
          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call MPI_SEND_INIT( ginfo(gid)%sendpack_P2EU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2ND(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SD(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WD(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call MPI_SEND_INIT( ginfo(gid)%sendpack_P2ED(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2N(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2S(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if ( .not. PRC_TwoD ) then

       ! To W HALO
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2W(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2E(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SE) ) then
          tagc = 10
          ! To NW HALO
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .AND. ( .NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_W .AND. ( .NOT. PRC_HAS_S ) ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SW) ) then
          tagc = 20
          ! To NE HALO
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          if( PRC_HAS_N .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_S ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NE) ) then
          tagc = 30
          ! To SW HALO
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_W .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NW) ) then
          tagc = 40
          ! To SE HALO
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    end if

    ginfo(gid)%preq_cnt(vid) = ireq - 1
    do v = 1, size(vids)
       ginfo(gid)%pseqid(vids(v)) = seqids(v)
    enddo

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(vid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,vid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine vars_init_mpi_pc_

#ifdef FJMPI_A64FX
  subroutine vars_init_fjmpi_pc_(gid, vids, seqids, recv_dir, nvar )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in) :: gid
    integer,  intent(in) :: vids(:)
    integer,  intent(in) :: seqids(:)
    logical,  intent(in) :: recv_dir(26)
    integer,  intent(in), optional :: nvar

    integer :: v, vid, vsize, seqid
    integer :: ireq, tag, tagc
    integer :: ierr
    logical :: flag

    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: nreq
    integer :: direction
    integer :: i

    vid = vids(1)
    seqid = seqids(1)
    vsize = size(seqids)

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_SE) ) then
             tagc = 10
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_SW) ) then
             tagc = 20
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_NE) ) then
             tagc = 30
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_NW) ) then
             tagc = 40
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From E
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_E2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From W
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_W2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_S2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! From N
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_N2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then
       if( recv_dir(PRC_D) ) then
          ! From D
          tagc = 100
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_D2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_U) ) then
          ! From U
          tagc = 200
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_U2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_ED2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_WD2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SD2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_ND2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_EU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_WU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    ! To U HALO
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_D) ) then
          tagc = 100
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2U(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To D HALO
    if( PRC_HAS_D ) then
       if( recv_dir(PRC_U) ) then
          tagc = 200
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2D(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then
          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2WU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2EU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2ND(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SD(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2WD(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2ED(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2N(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2S(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if ( .not. PRC_TwoD ) then

       ! To W HALO
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2W(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2E(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SE) ) then
          tagc = 10
          ! To NW HALO
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .AND. ( .NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_W .AND. ( .NOT. PRC_HAS_S ) ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SW) ) then
          tagc = 20
          ! To NE HALO
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          if( PRC_HAS_N .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_S ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NE) ) then
          tagc = 30
          ! To SW HALO
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_W .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NW) ) then
          tagc = 40
          ! To SE HALO
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    end if

    ginfo(gid)%preq_cnt(vid) = ireq - 1
    do v = 1, size(vids)
       ginfo(gid)%pseqid(vids(v)) = seqids(v)
    enddo

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(vid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,vid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine vars_init_fjmpi_pc_
#endif

  subroutine vars8_init_mpi_pc(var, gid, vid, seqid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: vid
    integer,  intent(in) :: seqid

    integer :: tag
    integer :: ierr
    integer :: vids(1), seqids(1)

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300

#ifdef FJMPI_A64FX
    if( .not. COMM_USE_FJMPI_PC ) then
#endif
       ! register whole array to inner table of MPI and/or lower library
       ! otherwise a lot of sub small segments would be registered
       !call MPI_SEND_INIT( var(:,:,:), size(var), COMM_datatype,                 &
       !   MPI_PROC_NULL, tag+ginfo(gid)%nreq_max+1, ginfo(gid)%COMM_world, &
       !   ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,vid), ierr )

       vids = vid
       seqids = seqid
       call vars8_init_mpi_pc_(gid, vids, seqids)

#ifdef FJMPI_A64FX
    else
       vids = vid
       seqids = seqid
       call vars8_init_fjmpi_pc_(gid, vids, seqids)
    endif
#endif

    return
  end subroutine vars8_init_mpi_pc

  subroutine vars8_init_mpi_pc_multiple(var, gid, vids, seqids)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: vids(:)
    integer,  intent(in) :: seqids(:)

    integer :: vid
    integer :: tag
    integer :: ierr

    vid = vids(1)

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300

#ifdef FJMPI_A64FX
    if( .not. COMM_USE_FJMPI_PC ) then
#endif
       ! register whole array to inner table of MPI and/or lower library
       ! otherwise a lot of sub small segments would be registered
       !call MPI_SEND_INIT( var(:,:,:,:), size(var), COMM_datatype,                 &
       !   MPI_PROC_NULL, tag+ginfo(gid)%nreq_max+1, ginfo(gid)%COMM_world, &
       !   ginfo(gid)%preq_list(ginfo(gid)%nreq_max+1,vid), ierr )

       call vars8_init_mpi_pc_(gid, vids, seqids)
#ifdef FJMPI_A64FX
    else
       call vars8_init_fjmpi_pc_(gid, vids, seqids)
    endif
#endif

    return
  end subroutine vars8_init_mpi_pc_multiple

  subroutine vars8_init_mpi_pc_(gid, vids, seqids)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in) :: gid
    integer,  intent(in) :: vids(:)
    integer,  intent(in) :: seqids(:)

    integer :: v, vid, vsize, seqid
    integer :: ireq, tag, tagc
    integer :: ierr
    logical :: flag

    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: nreq
    integer :: direction
    integer :: i

    vid = vids(1)
    seqid = seqids(1)
    vsize = size(seqids)

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 10
          call MPI_RECV_INIT( ginfo(gid)%recvpack_SE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 20
          call MPI_RECV_INIT( ginfo(gid)%recvpack_SW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 30
          call MPI_RECV_INIT( ginfo(gid)%recvpack_NE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 40
          call MPI_RECV_INIT( ginfo(gid)%recvpack_NW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From E
       if ( PRC_HAS_E ) then
          tagc = 70
          call MPI_RECV_INIT( ginfo(gid)%recvpack_E2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
          tagc = 80
          call MPI_RECV_INIT( ginfo(gid)%recvpack_W2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       tagc = 50
       call MPI_RECV_INIT( ginfo(gid)%recvpack_S2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       tagc = 60
       call MPI_RECV_INIT( ginfo(gid)%recvpack_N2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then
       ! From D
       tagc = 100
       call MPI_RECV_INIT( ginfo(gid)%recvpack_D2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_U ) then
       ! From U
       tagc = 200
       call MPI_RECV_INIT( ginfo(gid)%recvpack_U2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SED)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 110
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SED2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 120
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SWD2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NED)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 130
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NED2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 140
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NWD2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 170
             call MPI_RECV_INIT( ginfo(gid)%recvpack_ED2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,   &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 180
             call MPI_RECV_INIT( ginfo(gid)%recvpack_WD2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,   &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 150
          call MPI_RECV_INIT( ginfo(gid)%recvpack_SD2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 160
          call MPI_RECV_INIT( ginfo(gid)%recvpack_ND2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 210
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SEU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 220
             call MPI_RECV_INIT( ginfo(gid)%recvpack_SWU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 230
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NEU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 240
             call MPI_RECV_INIT( ginfo(gid)%recvpack_NWU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 270
             call MPI_RECV_INIT( ginfo(gid)%recvpack_EU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 280
             call MPI_RECV_INIT( ginfo(gid)%recvpack_WU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 250
          call MPI_RECV_INIT( ginfo(gid)%recvpack_SU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 260
          call MPI_RECV_INIT( ginfo(gid)%recvpack_NU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    !--- To 8-Direction HALO communicate
    if( PRC_HAS_U ) then
       ! To U HALO
       tagc = 100
       call MPI_SEND_INIT( ginfo(gid)%sendpack_P2U(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then
       ! To D HALO
       tagc = 200
       call MPI_SEND_INIT( ginfo(gid)%sendpack_P2D(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 150
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 160
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 170
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 180
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2EU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             elseif( PRC_HAS_N ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NWU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             elseif( PRC_HAS_N ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NEU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             elseif( PRC_HAS_S ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SWU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             elseif( PRC_HAS_S ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SEU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 250
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2ND(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 260
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SD(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 270
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2WD(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 280
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2ED(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             elseif( PRC_HAS_N ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NWD(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_NED)
             elseif( PRC_HAS_N ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NED(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             elseif( PRC_HAS_S ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SWD(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SED)
             elseif( PRC_HAS_S ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SED(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       tagc = 50
       call MPI_SEND_INIT( ginfo(gid)%sendpack_P2N(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       tagc = 60
       call MPI_SEND_INIT( ginfo(gid)%sendpack_P2S(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    if ( .not. PRC_TwoD ) then
       ! To W HALO
       if ( PRC_HAS_W ) then
          tagc = 70
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2W(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          tagc = 80
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2E(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! To NW HALO
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_NW)
          elseif( PRC_HAS_N ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To NE HALO
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_NE)
          elseif( PRC_HAS_N ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SW HALO
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_SW)
          elseif( PRC_HAS_S ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SE HALO
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_SE)
          elseif( PRC_HAS_S ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    end if

    ginfo(gid)%preq_cnt(vid) = ireq - 1
    do v = 1, size(vids)
       ginfo(gid)%pseqid(vids(v)) = seqids(v)
    enddo

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(vid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,vid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine vars8_init_mpi_pc_

#ifdef FJMPI_A64FX
  subroutine vars8_init_fjmpi_pc_(gid, vids, seqids)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in) :: gid
    integer,  intent(in) :: vids(:)
    integer,  intent(in) :: seqids(:)

    integer :: v, vid, vsize, seqid
    integer :: ireq, tag, tagc
    integer :: ierr
    logical :: flag

    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: nreq
    integer :: direction
    integer :: i

    vid = vids(1)
    seqid = seqids(1)
    vsize = size(seqids)

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 10
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 20
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 30
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NE2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 40
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NW2P(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From E
       if ( PRC_HAS_E ) then
          tagc = 70
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_E2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
          tagc = 80
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_W2P(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       tagc = 50
       call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_S2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       tagc = 60
       call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_N2P(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then
       ! From D
       tagc = 100
       call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_D2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_U ) then
       ! From U
       tagc = 200
       call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_U2P(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SED)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 110
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SED2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 120
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SWD2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NED)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 130
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NED2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 140
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NWD2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 170
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_ED2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,   &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 180
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_WD2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,   &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 150
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SD2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 160
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_ND2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 210
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SEU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 220
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SWU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 230
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NEU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 240
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NWU2P(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 270
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_EU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 280
             call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_WU2P(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 250
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_SU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 260
          call FJMPI_PREQUEST_RECV_INIT( ginfo(gid)%recvpack_NU2P(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    !--- To 8-Direction HALO communicate
    if( PRC_HAS_U ) then
       ! To U HALO
       tagc = 100
       call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2U(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then
       ! To D HALO
       tagc = 200
       call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2D(:,seqid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 150
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 160
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SU(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 170
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2WU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 180
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2EU(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             elseif( PRC_HAS_N ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NWU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             elseif( PRC_HAS_N ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NEU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             elseif( PRC_HAS_S ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SWU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             elseif( PRC_HAS_S ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SEU(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 250
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2ND(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 260
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SD(:,seqid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 270
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2WD(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 280
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2ED(:,seqid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             elseif( PRC_HAS_N ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NWD(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_NED)
             elseif( PRC_HAS_N ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NED(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             elseif( PRC_HAS_S ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SWD(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SED)
             elseif( PRC_HAS_S ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SED(:,seqid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       tagc = 50
       call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2N(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       tagc = 60
       call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2S(:,seqid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
       ireq = ireq + 1
    endif
    if ( .not. PRC_TwoD ) then
       ! To W HALO
       if ( PRC_HAS_W ) then
          tagc = 70
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2W(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          tagc = 80
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2E(:,seqid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype, &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr     )
          ireq = ireq + 1
       endif
       ! To NW HALO
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_NW)
          elseif( PRC_HAS_N ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To NE HALO
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_NE)
          elseif( PRC_HAS_N ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2NE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SW HALO
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_SW)
          elseif( PRC_HAS_S ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SW(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SE HALO
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_SE)
          elseif( PRC_HAS_S ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call FJMPI_PREQUEST_SEND_INIT( ginfo(gid)%sendpack_P2SE(:,seqid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%preq_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    end if

    ginfo(gid)%preq_cnt(vid) = ireq - 1
    do v = 1, size(vids)
       ginfo(gid)%pseqid(vids(v)) = seqids(v)
    enddo

    ! to finish initial processes of MPI
    nreq = ginfo(gid)%preq_cnt(vid)
    do i = 1, 32
       call MPI_TESTALL( nreq, ginfo(gid)%preq_list(1:nreq,vid), &
                         flag, MPI_STATUSES_IGNORE, ierr         )
    enddo

    return
  end subroutine vars8_init_fjmpi_pc_
#endif

 subroutine vars_3D_mpi(gid, vid, recv_dir, nvar)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid
    logical,  intent(in)    :: recv_dir(26)
    integer,  intent(in), optional :: nvar
    integer :: vsize
    integer :: ireq, tag, tagc
    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: ierr
    integer :: direction
    integer :: j
    !---------------------------------------------------------------------------

    vsize = 1
    if( present(nvar) ) vsize = nvar

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    tag  = vid * 300
    ireq = 1

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_SE) ) then
             tagc = 10
             call MPI_IRECV( ginfo(gid)%recvpack_SE2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_SW) ) then
             tagc = 20
             call MPI_IRECV( ginfo(gid)%recvpack_SW2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          if( recv_dir(PRC_NE) ) then
             tagc = 30
             call MPI_IRECV( ginfo(gid)%recvpack_NE2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          if( recv_dir(PRC_NW) ) then
             tagc = 40
             call MPI_IRECV( ginfo(gid)%recvpack_NW2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From E
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call MPI_IRECV( ginfo(gid)%recvpack_E2P(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From W
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call MPI_IRECV( ginfo(gid)%recvpack_W2P(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call MPI_IRECV( ginfo(gid)%recvpack_S2P(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! From N
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call MPI_IRECV( ginfo(gid)%recvpack_N2P(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then
       if( recv_dir(PRC_D) ) then
          ! From D
          tagc = 100
          call MPI_IRECV( ginfo(gid)%recvpack_D2P(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_U) ) then
          ! From U
          tagc = 200
          call MPI_IRECV( ginfo(gid)%recvpack_U2P(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call MPI_IRECV( ginfo(gid)%recvpack_ED2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call MPI_IRECV( ginfo(gid)%recvpack_WD2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call MPI_IRECV( ginfo(gid)%recvpack_SD2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call MPI_IRECV( ginfo(gid)%recvpack_ND2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From E
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call MPI_IRECV( ginfo(gid)%recvpack_EU2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! From W
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call MPI_IRECV( ginfo(gid)%recvpack_WU2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call MPI_IRECV( ginfo(gid)%recvpack_SU2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! From N
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call MPI_IRECV( ginfo(gid)%recvpack_NU2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    endif

    ! To U HALO
    if( PRC_HAS_U ) then
       if( recv_dir(PRC_D) ) then
          tagc = 100
          call MPI_ISEND( ginfo(gid)%sendpack_P2U(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To D HALO
    if( PRC_HAS_D ) then
       if( recv_dir(PRC_U) ) then
          tagc = 200
          call MPI_ISEND( ginfo(gid)%sendpack_P2D(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SD) ) then
             tagc = 150
             call MPI_ISEND( ginfo(gid)%sendpack_P2NU(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_ND) ) then
             tagc = 160
             call MPI_ISEND( ginfo(gid)%sendpack_P2SU(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then
          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_ED) ) then
                tagc = 170
                call MPI_ISEND( ginfo(gid)%sendpack_P2WU(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WD) ) then
                tagc = 180
                call MPI_ISEND( ginfo(gid)%sendpack_P2EU(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          if( recv_dir(PRC_SU) ) then
             tagc = 250
             call MPI_ISEND( ginfo(gid)%sendpack_P2ND(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          if( recv_dir(PRC_NU) ) then
             tagc = 260
             call MPI_ISEND( ginfo(gid)%sendpack_P2SD(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             if( recv_dir(PRC_EU) ) then
                tagc = 270
                call MPI_ISEND( ginfo(gid)%sendpack_P2WD(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             if( recv_dir(PRC_WU) ) then
                tagc = 280
                call MPI_ISEND( ginfo(gid)%sendpack_P2ED(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                   ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
                ireq = ireq + 1
             endif
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       if( recv_dir(PRC_S) ) then
          tagc = 50
          call MPI_ISEND( ginfo(gid)%sendpack_P2N(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       if( recv_dir(PRC_N) ) then
          tagc = 60
          call MPI_ISEND( ginfo(gid)%sendpack_P2S(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    endif

    if ( .not. PRC_TwoD ) then

       ! To W HALO
       if ( PRC_HAS_W ) then
          if( recv_dir(PRC_E) ) then
             tagc = 70
             call MPI_ISEND( ginfo(gid)%sendpack_P2W(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          if( recv_dir(PRC_W) ) then
             tagc = 80
             call MPI_ISEND( ginfo(gid)%sendpack_P2E(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SE) ) then
          tagc = 10
          ! To NW HALO
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .AND. ( .NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_W .AND. ( .NOT. PRC_HAS_S ) ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_SW) ) then
          tagc = 20
          ! To NE HALO
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          if( PRC_HAS_N .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_S ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NE) ) then
          tagc = 30
          ! To SW HALO
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NW HALO
          if( PRC_HAS_W .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_E ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

       if( recv_dir(PRC_NW) ) then
          tagc = 40
          ! To SE HALO
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_E .AND. (.NOT. PRC_HAS_N ) ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
             call MPI_ISEND( ginfo(gid)%sendpack_P2NE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .AND. (.NOT. PRC_HAS_W ) ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
             call MPI_ISEND( ginfo(gid)%sendpack_P2SW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       endif

    end if

    ginfo(gid)%req_cnt(vid) = ireq - 1

    return
  end subroutine vars_3D_mpi

 subroutine vars8_3D_mpi(gid, vid, nvar)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid
    integer,  intent(in), optional :: nvar
    integer :: vsize
    integer :: ireq, tag, tagc
    integer :: KHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: ierr
    integer :: direction
    integer :: j
    !---------------------------------------------------------------------------

    vsize = 1
    if( present(nvar) ) vsize = nvar

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    tag  = vid * 300
    ireq = 1

    KHALO = ginfo(gid)%KHALO
    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 10
          call MPI_IRECV( ginfo(gid)%recvpack_SE2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          else if ( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 20
          call MPI_IRECV( ginfo(gid)%recvpack_SW2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 30
          call MPI_IRECV( ginfo(gid)%recvpack_NE2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          else if ( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          else if ( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 40
          call MPI_IRECV( ginfo(gid)%recvpack_NW2P(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,   &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From E
       if ( PRC_HAS_E ) then
          tagc = 70
          call MPI_IRECV( ginfo(gid)%recvpack_E2P(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
          tagc = 80
          call MPI_IRECV( ginfo(gid)%recvpack_W2P(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    end if
    ! From S
    if ( PRC_HAS_S ) then
       tagc = 50
       call MPI_IRECV( ginfo(gid)%recvpack_S2P(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       tagc = 60
       call MPI_IRECV( ginfo(gid)%recvpack_N2P(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then
       ! From D
       tagc = 100
       call MPI_IRECV( ginfo(gid)%recvpack_D2P(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    if( PRC_HAS_U ) then
       ! From U
       tagc = 200
       call MPI_IRECV( ginfo(gid)%recvpack_U2P(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_D ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SED)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 110
             call MPI_IRECV( ginfo(gid)%recvpack_SED2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SD)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 120
             call MPI_IRECV( ginfo(gid)%recvpack_SWD2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NED)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             tagc = 130
             call MPI_IRECV( ginfo(gid)%recvpack_NED2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_ND)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             tagc = 140
             call MPI_IRECV( ginfo(gid)%recvpack_NWD2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 170
             call MPI_IRECV( ginfo(gid)%recvpack_ED2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 180
             call MPI_IRECV( ginfo(gid)%recvpack_WD2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 150
          call MPI_IRECV( ginfo(gid)%recvpack_SD2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 160
          call MPI_IRECV( ginfo(gid)%recvpack_ND2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    if( PRC_HAS_U ) then

       !--- From 8-Direction HALO communicate
       if ( .not. PRC_TwoD ) then
          ! From SE
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if ( PRC_HAS_S .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 210
             call MPI_IRECV( ginfo(gid)%recvpack_SEU2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From SW
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if ( PRC_HAS_S .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             else if ( PRC_HAS_S ) then
                direction = ginfo(gid)%PRC_next(PRC_SU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 220
             call MPI_IRECV( ginfo(gid)%recvpack_SWU2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NE
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if ( PRC_HAS_N .AND. PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_E ) then
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             tagc = 230
             call MPI_IRECV( ginfo(gid)%recvpack_NEU2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From NW
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if ( PRC_HAS_N .AND. PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             else if ( PRC_HAS_N ) then
                direction = ginfo(gid)%PRC_next(PRC_NU)
             else if ( PRC_HAS_W ) then
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             tagc = 240
             call MPI_IRECV( ginfo(gid)%recvpack_NWU2P(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,   &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From E
          if ( PRC_HAS_E ) then
             tagc = 270
             call MPI_IRECV( ginfo(gid)%recvpack_EU2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! From W
          if ( PRC_HAS_W ) then
             tagc = 280
             call MPI_IRECV( ginfo(gid)%recvpack_WU2P(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if
       ! From S
       if ( PRC_HAS_S ) then
          tagc = 250
          call MPI_IRECV( ginfo(gid)%recvpack_SU2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! From N
       if ( PRC_HAS_N ) then
          tagc = 260
          call MPI_IRECV( ginfo(gid)%recvpack_NU2P(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

    endif

    if( PRC_HAS_U ) then
       ! To U HALO
       tagc = 100
       call MPI_ISEND( ginfo(gid)%sendpack_P2U(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_U), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    if( PRC_HAS_D ) then
       ! To D HALO
       tagc = 200
       call MPI_ISEND( ginfo(gid)%sendpack_P2D(:,vid), ginfo(gid)%size2D_UD*KHALO*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_D), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if( PRC_HAS_U ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 150
          call MPI_ISEND( ginfo(gid)%sendpack_P2NU(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_NU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 160
          call MPI_ISEND( ginfo(gid)%sendpack_P2SU(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 170
             call MPI_ISEND( ginfo(gid)%sendpack_P2WU(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 180
             call MPI_ISEND( ginfo(gid)%sendpack_P2EU(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_EU), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif

          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NWU)
             elseif( PRC_HAS_N ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2NWU(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_NEU)
             elseif( PRC_HAS_N ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_NU)
             elseif( PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2NEU(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SWU)
             elseif( PRC_HAS_S ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_W ) then
                tagc = 110
                direction = ginfo(gid)%PRC_next(PRC_WU)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2SWU(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 140
                direction = ginfo(gid)%PRC_next(PRC_SEU)
             elseif( PRC_HAS_S ) then
                tagc = 130
                direction = ginfo(gid)%PRC_next(PRC_SU)
             elseif( PRC_HAS_E ) then
                tagc = 120
                direction = ginfo(gid)%PRC_next(PRC_EU)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2SEU(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    if( PRC_HAS_D ) then

       ! To N HALO
       if ( PRC_HAS_N ) then
          tagc = 250
          call MPI_ISEND( ginfo(gid)%sendpack_P2ND(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_ND), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To S HALO
       if ( PRC_HAS_S ) then
          tagc = 260
          call MPI_ISEND( ginfo(gid)%sendpack_P2SD(:,vid), ginfo(gid)%size2D_NS*KHALO*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_SD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       if ( .not. PRC_TwoD ) then

          ! To W HALO
          if ( PRC_HAS_W ) then
             tagc = 270
             call MPI_ISEND( ginfo(gid)%sendpack_P2WD(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_WD), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To E HALO
          if ( PRC_HAS_E ) then
             tagc = 280
             call MPI_ISEND( ginfo(gid)%sendpack_P2ED(:,vid), ginfo(gid)%size2D_WE*KHALO*vsize, COMM_datatype,    &
                ginfo(gid)%PRC_next(PRC_ED), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif

          ! To NW HALO
          if( PRC_HAS_N .OR. PRC_HAS_W ) then
             if( PRC_HAS_N .AND. PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_NWD)
             elseif( PRC_HAS_N ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2NWD(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To NE HALO
          if( PRC_HAS_N .OR. PRC_HAS_E ) then
             if( PRC_HAS_N .AND. PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_NED)
             elseif( PRC_HAS_N ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_ND)
             elseif( PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2NED(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SW HALO
          if( PRC_HAS_S .OR. PRC_HAS_W ) then
             if( PRC_HAS_S .AND. PRC_HAS_W ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SWD)
             elseif( PRC_HAS_S ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_W ) then
                tagc = 210
                direction = ginfo(gid)%PRC_next(PRC_WD)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2SWD(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
          ! To SE HALO
          if( PRC_HAS_S .OR. PRC_HAS_E ) then
             if( PRC_HAS_S .AND. PRC_HAS_E ) then
                tagc = 240
                direction = ginfo(gid)%PRC_next(PRC_SED)
             elseif( PRC_HAS_S ) then
                tagc = 230
                direction = ginfo(gid)%PRC_next(PRC_SD)
             elseif( PRC_HAS_E ) then
                tagc = 220
                direction = ginfo(gid)%PRC_next(PRC_ED)
             endif
             call MPI_ISEND( ginfo(gid)%sendpack_P2SED(:,vid), ginfo(gid)%size2D_4C*KHALO*vsize, COMM_datatype,    &
                direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
             ireq = ireq + 1
          endif
       end if

    endif

    ! To N HALO
    if ( PRC_HAS_N ) then
       tagc = 50
       call MPI_ISEND( ginfo(gid)%sendpack_P2N(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_N), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif
    ! To S HALO
    if ( PRC_HAS_S ) then
       tagc = 60
       call MPI_ISEND( ginfo(gid)%sendpack_P2S(:,vid), ginfo(gid)%size2D_NS*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
          ginfo(gid)%PRC_next(PRC_S), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
       ireq = ireq + 1
    endif

    if ( .not. PRC_TwoD ) then

       ! To W HALO
       if ( PRC_HAS_W ) then
          tagc = 70
          call MPI_ISEND( ginfo(gid)%sendpack_P2W(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_W), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To E HALO
       if ( PRC_HAS_E ) then
          tagc = 80
          call MPI_ISEND( ginfo(gid)%sendpack_P2E(:,vid), ginfo(gid)%size2D_WE*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             ginfo(gid)%PRC_next(PRC_E), tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif

       ! To NW HALO
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_NW)
          elseif( PRC_HAS_N ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2NW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To NE HALO
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_NE)
          elseif( PRC_HAS_N ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2NE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SW HALO
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_SW)
          elseif( PRC_HAS_S ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2SW(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
       ! To SE HALO
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_SE)
          elseif( PRC_HAS_S ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2SE(:,vid), ginfo(gid)%size2D_4C*ginfo(gid)%size1D_KL*vsize, COMM_datatype,    &
             direction, tag+tagc, ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr )
          ireq = ireq + 1
       endif
    end if

    ginfo(gid)%req_cnt(vid) = ireq - 1

    return
  end subroutine vars8_3D_mpi

  subroutine vars_2D_mpi(var, gid, vid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid

    integer :: ireq, tag
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    integer :: ierr
    !---------------------------------------------------------------------------

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

#ifdef DEBUG
    if ( ginfo(gid)%use_packbuf(vid) ) then
       LOG_ERROR("vars_2D_mpi",*) 'packing buffer is already used', vid
       call PRC_abort
    end if
    ginfo(gid)%use_packbuf(vid) = .true.
#endif

    !--- From 4-Direction HALO communicate
    ! From S
    if ( PRC_HAS_S ) then
       call MPI_IRECV( ginfo(gid)%recvpack_S2P(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_S), tag+1, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       call MPI_IRECV( ginfo(gid)%recvpack_N2P(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_N), tag+2, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif

    if ( .not. PRC_TwoD ) then
       ! From E
       if ( PRC_HAS_E ) then
          call MPI_IRECV( ginfo(gid)%recvpack_E2P(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_E), tag+3, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
          call MPI_IRECV( ginfo(gid)%recvpack_W2P(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_W), tag+4, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
    end if

    !--- To 4-Direction HALO communicate
    call PROF_rapstart('COMM_pack', 3)
    !$omp parallel
    call pack_2D(var, gid, vid)
    !$omp end parallel
    call PROF_rapend('COMM_pack', 3)

    if ( .not. PRC_TwoD ) then

       ! To W HALO communicate
       if ( PRC_HAS_W ) then
          call MPI_ISEND( ginfo(gid)%sendpack_P2W(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_W), tag+3, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
       ! To E HALO communicate
       if ( PRC_HAS_E ) then
          call MPI_ISEND( ginfo(gid)%sendpack_P2E(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_E), tag+4, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
    end if

    ! To N HALO communicate
    if ( PRC_HAS_N ) then
       call MPI_ISEND( ginfo(gid)%sendpack_P2N(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_N), tag+1, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif
    ! To S HALO communicate
    if ( PRC_HAS_S ) then
       call MPI_ISEND( ginfo(gid)%sendpack_P2S(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_S), tag+2, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif

    ginfo(gid)%req_cnt(vid) = ireq - 1

    return
 end subroutine vars_2D_mpi

 subroutine vars8_2D_mpi(var, gid, vid)
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: ireq, tag, tagc
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    integer :: direction
    integer :: ierr
    integer :: j
    !---------------------------------------------------------------------------

    tag  = ( (gid - 1) * ginfo(gid)%COMM_vsize_max + vid ) * 300
    ireq = 1

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

#ifdef DEBUG
    if ( ginfo(gid)%use_packbuf(vid) ) then
       LOG_ERROR("vars8_2D_mpi",*) 'packing buffer is already used', vid
       call PRC_abort
    end if
    ginfo(gid)%use_packbuf(vid) = .true.
#endif

    !--- From 8-Direction HALO communicate
    if ( .not. PRC_TwoD ) then
       ! From SE
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_SE)
          elseif( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 10
          call MPI_IRECV( ginfo(gid)%recvpack_SE2P(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! From SW
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_SW)
          elseif( PRC_HAS_S ) then
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 20
          call MPI_IRECV( ginfo(gid)%recvpack_SW2P(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! From NE
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_NE)
          elseif( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_E ) then
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          tagc = 30
          call MPI_IRECV( ginfo(gid)%recvpack_NE2P(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! From NW
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_NW)
          elseif( PRC_HAS_N ) then
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_W ) then
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          tagc = 40
          call MPI_IRECV( ginfo(gid)%recvpack_NW2P(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! From E
       if ( PRC_HAS_E ) then
          tagc = 70
          call MPI_IRECV( ginfo(gid)%recvpack_E2P(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_E), tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
       ! From W
       if ( PRC_HAS_W ) then
          tagc = 80
          call MPI_IRECV( ginfo(gid)%recvpack_W2P(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_W), tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif

    end if

    ! From S
    if ( PRC_HAS_S ) then
       tagc = 50
       call MPI_IRECV( ginfo(gid)%recvpack_S2P(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_S), tag+tagc, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif
    ! From N
    if ( PRC_HAS_N ) then
       tagc = 60
       call MPI_IRECV( ginfo(gid)%recvpack_N2P(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_N), tag+tagc, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif

    !--- To 8-Direction HALO communicate
    call PROF_rapstart('COMM_pack', 3)
    !$omp parallel
    call pack_2D(var, gid, vid)
    !$omp end parallel
    call PROF_rapend('COMM_pack', 3)

    ! To N HALO communicate
    if ( PRC_HAS_N ) then
       tagc = 50
       call MPI_ISEND( ginfo(gid)%sendpack_P2N(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_N), tag+tagc, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif
    ! To S HALO communicate
    if ( PRC_HAS_S ) then
       tagc = 60
       call MPI_ISEND( ginfo(gid)%sendpack_P2S(:,vid), ginfo(gid)%size2D_NS, COMM_datatype, ginfo(gid)%PRC_next(PRC_S), tag+tagc, &
          ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
       ireq = ireq + 1
    endif

    if ( .not. PRC_TwoD ) then

       ! To W HALO communicate
       if ( PRC_HAS_W ) then
          tagc = 70
          call MPI_ISEND( ginfo(gid)%sendpack_P2W(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_W), tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif
       ! To E HALO communicate
       if ( PRC_HAS_E ) then
          tagc = 80
          call MPI_ISEND( ginfo(gid)%sendpack_P2E(:,vid), ginfo(gid)%size2D_WE, COMM_datatype, ginfo(gid)%PRC_next(PRC_E), tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr       )
          ireq = ireq + 1
       endif

       ! To NW HALO communicate
       if( PRC_HAS_N .OR. PRC_HAS_W ) then
          if ( PRC_HAS_N .AND. PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_NW)
          elseif( PRC_HAS_N ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2NW(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! To NE HALO communicate
       if( PRC_HAS_N .OR. PRC_HAS_E ) then
          if ( PRC_HAS_N .AND. PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_NE)
          elseif( PRC_HAS_N ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_N)
          elseif( PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2NE(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! To SW HALO communicate
       if( PRC_HAS_S .OR. PRC_HAS_W ) then
          if ( PRC_HAS_S .AND. PRC_HAS_W ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_SW)
          elseif( PRC_HAS_S ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_W ) then
             tagc = 10
             direction = ginfo(gid)%PRC_next(PRC_W)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2SW(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
       ! To SE HALO communicate
       if( PRC_HAS_S .OR. PRC_HAS_E ) then
          if ( PRC_HAS_S .AND. PRC_HAS_E ) then
             tagc = 40
             direction = ginfo(gid)%PRC_next(PRC_SE)
          elseif( PRC_HAS_S ) then
             tagc = 30
             direction = ginfo(gid)%PRC_next(PRC_S)
          elseif( PRC_HAS_E ) then
             tagc = 20
             direction = ginfo(gid)%PRC_next(PRC_E)
          endif
          call MPI_ISEND( ginfo(gid)%sendpack_P2SE(:,vid), ginfo(gid)%size2D_4C, COMM_datatype, direction, tag+tagc, &
             ginfo(gid)%COMM_world, ginfo(gid)%req_list(ireq,vid), ierr        )
          ireq = ireq + 1
       endif
    end if

    ginfo(gid)%req_cnt(vid) = ireq - 1

    return
  end subroutine vars8_2D_mpi

  subroutine vars_3D_mpi_pc(gid, vid)
    use scale_prc, only: &
       PRC_abort
    implicit none

    integer, intent(in)     :: gid
    integer, intent(in)     :: vid
    integer :: ierr
    !---------------------------------------------------------------------------

#ifdef FJMPI_A64FX
    if( .not. COMM_USE_FJMPI_PC ) then
#endif
       call MPI_STARTALL(ginfo(gid)%preq_cnt(vid), ginfo(gid)%preq_list(1:ginfo(gid)%preq_cnt(vid),vid), ierr)
#ifdef FJMPI_A64FX
    else
       call FJMPI_PREQUEST_STARTALL(ginfo(gid)%preq_cnt(vid), ginfo(gid)%preq_list(1:ginfo(gid)%preq_cnt(vid),vid), ierr)
    endif
#endif

    return
  end subroutine vars_3D_mpi_pc

  subroutine wait_3D_mpi(gid, vid)
    implicit none
    integer, intent(in)     :: gid
    integer, intent(in)     :: vid
    integer :: ierr
    !---------------------------------------------------------------------------

    !--- wait packets
    call MPI_WAITALL( ginfo(gid)%req_cnt (vid),                           &
                      ginfo(gid)%req_list(1:ginfo(gid)%req_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                &
                      ierr                                                )

    return
  end subroutine wait_3D_mpi

  subroutine wait_3D_mpi_pc(gid, vid)
    implicit none
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid
    integer :: ierr

    !--- wait packets
    call MPI_WAITALL( ginfo(gid)%preq_cnt (vid),                            &
                      ginfo(gid)%preq_list(1:ginfo(gid)%preq_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                  &
                      ierr                                                  )

    return
  end subroutine wait_3D_mpi_pc

  subroutine wait_2D_mpi(var, gid, vid)
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: ierr
    !---------------------------------------------------------------------------

    !--- wait packets
    call MPI_WAITALL( ginfo(gid)%req_cnt(vid),                            &
                      ginfo(gid)%req_list(1:ginfo(gid)%req_cnt(vid),vid), &
                      MPI_STATUSES_IGNORE,                                &
                      ierr                                                )

    call PROF_rapstart('COMM_unpack', 3)
    !$omp parallel
    call unpack_2D(var, gid, vid)
    !$omp end parallel
    call PROF_rapend('COMM_unpack', 3)

#ifdef DEBUG
    ginfo(gid)%use_packbuf(vid) = .false.
#endif

    return
  end subroutine wait_2D_mpi

  subroutine pack_3D( var, gid, vid, recv_dir )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_prc, only: &
       PRC_myrank
    implicit none

    real(RP), intent(in) :: var(:,:,:)
    integer,  intent(in) :: gid
    integer,  intent(in) :: vid
    logical,  intent(in) :: recv_dir(26)

    integer :: KA, KS, KE, KHALO
    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U

    integer :: k, i, j, n

    KA    = ginfo(gid)%KA
    KS    = ginfo(gid)%KS
    KE    = ginfo(gid)%KE
    KHALO = ginfo(gid)%KHALO
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    if ( .not. PRC_TwoD ) then

       if( PRC_HAS_W ) then
          if( recv_dir(PRC_E) ) then
             !--- packing packets to West
             !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
             do j = JS, JE
                do i = IS, IS+IHALO-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                           + (i-IS) * (KE-KS+1) &
                           + k - KS + 1
                      ginfo(gid)%sendpack_P2W(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_E ) then
          if( recv_dir(PRC_W) ) then
             !--- packing packets to East
             !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
             do j = JS, JE
                do i = IE-IHALO+1, IE
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IE+IHALO-1) * (KE-KS+1)         &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2E(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       !--- packing packets to South West
       if( PRC_HAS_S .AND. PRC_HAS_W ) then
          if( recv_dir(PRC_NE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS, JS+JHALO-1
                do i = IS, IS+IHALO-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IS) * (KE-KS+1)         &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_S ) then
          if( recv_dir(PRC_NW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS, JS+JHALO-1
                do i = IS-IHALO, IS-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IS+IHALO) * (KE-KS+1)          &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_W ) then
          if( recv_dir(PRC_SE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS-JHALO, JS-1
                do i = IS, IS+IHALO-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS+JHALO) * (KE-KS+1) * IHALO &
                         + (i-IS) * (KE-KS+1)        &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       !--- packing packets to South East
       if( PRC_HAS_S .AND. PRC_HAS_E ) then
          if( recv_dir(PRC_NW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS, JS+JHALO-1
                do i = IE-IHALO+1, IE
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IE+IHALO-1) * (KE-KS+1) &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_S ) then
          if( recv_dir(PRC_NE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS, JS+JHALO-1
                do i = IE+1, IE+IHALO
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IE-1) * (KE-KS+1)       &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_E ) then
          if( recv_dir(PRC_SW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS-JHALO, JS-1
                do i = IE-IHALO+1, IE
                   !$omp simd
                   do k = KS, KE
                      n = (j-1) * (KE-KS+1) * IHALO  &
                         + (i-IE+IHALO-1) * (KE-KS+1) &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       !--- packing packets to North West
       if( PRC_HAS_N .AND. PRC_HAS_W ) then
          if( recv_dir(PRC_SE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE-JHALO+1, JE
                do i = IS, IS+IHALO-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE+JHALO-1) * (KE-KS+1) * IHALO &
                         + (i-IS) * (KE-KS+1)                 &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_N ) then
          if( recv_dir(PRC_SW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE-JHALO+1, JE
                do i = IS-IHALO, IS-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE+JHALO-1) * (KE-KS+1) * IHALO &
                         + (i-1) * (KE-KS+1)                  &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_W ) then
          if( recv_dir(PRC_NE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE+1, JE+JHALO
                do i = IS, IS+IHALO-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE-1) * (KE-KS+1) * IHALO &
                         + (i-IS) * (KE-KS+1)           &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NW(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       !--- packing packets to North East
       if( PRC_HAS_N .AND. PRC_HAS_E ) then
          if( recv_dir(PRC_SW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE-JHALO+1, JE
                do i = IE-IHALO+1, IE
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE+JHALO-1) * (KE-KS+1) * IHALO &
                         + (i-IE+IHALO-1) * (KE-KS+1)         &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_N ) then
          if( recv_dir(PRC_SE) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE-JHALO+1, JE
                do i = IE+1, IE+IHALO
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE+JHALO-1) * (KE-KS+1) * IHALO &
                         + (i-IE-1) * (KE-KS+1)               &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       elseif( PRC_HAS_E ) then
          if( recv_dir(PRC_NW) ) then
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE+1, JE+JHALO
                do i = IE-IHALO+1, IE
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE-1) * (KE-KS+1) * IHALO &
                         + (i-IE+IHALO-1) * (KE-KS+1)   &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2NE(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif
    endif

    if( PRC_HAS_S ) then
       if( recv_dir(PRC_N) ) then
          !--- packing packets to South
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS, JS+JHALO-1
             do i = IS, IE
                !$omp simd
                do k = KS, KE
                   n = (j-JS) * (KE-KS+1) * (IE-IS+1) &
                      + (i-IS) * (KE-KS+1)             &
                      + k - KS + 1
                   !n = (i-IS) * (KE-KS+1) * JHALO &
                   !   + (j-JS) * (KE-KS+1)             &
                   !   + k - KS + 1
                   ginfo(gid)%sendpack_P2S(n,vid) = var(k,i,j)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_N ) then
       if( recv_dir(PRC_S) ) then
          !--- packing packets to North
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JE-JHALO+1, JE
             do i = IS, IE
                !$omp simd
                do k = KS, KE
                   n = (j-JE+JHALO-1) * (KE-KS+1) * (IE-IS+1) &
                      + (i-IS) * (KE-KS+1)                     &
                      + k - KS + 1
                   !n = (i-IS) * (KE-KS+1) * JHALO &
                   !   + (j-JE+JHALO-1) * (KE-KS+1)             &
                   !   + k - KS + 1
                   ginfo(gid)%sendpack_P2N(n,vid) = var(k,i,j)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_D ) then
       if( recv_dir(PRC_U) ) then
          !--- packing packets to Down
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS, JE
             do k = KS, KS+KHALO-1
             !$omp simd
             do i = IS, IE
                !n = (j-JS) * KHALO * (IE-IS+1) &
                !      + (i-IS) * KHALO             &
                !      + k - KS + 1
                n = (j-JS) * KHALO * (IE-IS+1) &
                   + (k-KS) * (IE-IS+1) &
                   + i - IS + 1
                ginfo(gid)%sendpack_P2D(n,vid) = var(k,i,j)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_U ) then
       if( recv_dir(PRC_D) ) then
          !--- packing packets to Up
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS, JE
             do k = KE-KHALO+1, KE
             !$omp simd
             do i = IS, IE
                !n = (j-JS) * KHALO * (IE-IS+1) &
                !      + (i-IS) * KHALO             &
                !      + k - KE + KHALO
                n = (j-JS) * KHALO * (IE-IS+1) &
                   + (k-KE+KHALO-1) * (IE-IS+1) &
                   + i - IS + 1
                ginfo(gid)%sendpack_P2U(n,vid) = var(k,i,j)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_D ) then

       if ( .not. PRC_TwoD ) then

          if( PRC_HAS_W ) then
             if( recv_dir(PRC_EU) ) then
                !--- packing packets to West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS) * KHALO         &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2WD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_E ) then
             if( recv_dir(PRC_WU) ) then
                !--- packing packets to East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS)         * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO         &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2ED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to South West
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             if( recv_dir(PRC_NEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS) * KHALO         &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_S ) then
             if( recv_dir(PRC_NWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO          &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_W ) then
             if( recv_dir(PRC_SEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IS) * KHALO        &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to South East
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             if( recv_dir(PRC_NWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_S ) then
             if( recv_dir(PRC_NEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IE-1) * KHALO       &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_E ) then
             if( recv_dir(PRC_SWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JS+JHALO) * KHALO * IHALO  &
                            + (i-IE+IHALO-1) * KHALO &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2SED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to North West
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             if( recv_dir(PRC_SEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IS) * KHALO                 &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_N ) then
             if( recv_dir(PRC_SWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO                  &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_W ) then
             if( recv_dir(PRC_NEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IS) * KHALO           &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NWD(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to North East
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             if( recv_dir(PRC_SWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO         &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_N ) then
             if( recv_dir(PRC_SEU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IE-1) * KHALO               &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_E ) then
             if( recv_dir(PRC_NWU) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KS, KS+KHALO-1
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO   &
                            + k - KS + 1
                         ginfo(gid)%sendpack_P2NED(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

       endif

       if( PRC_HAS_S ) then
          if( recv_dir(PRC_NU) ) then
             !--- packing packets to South
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JS, JS+JHALO-1
                   !OCL NOSIMD
                   do k = KS, KS+KHALO-1
                      !n = (j-JS) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO             &
                      !   + k - KS + 1
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JS) * KHALO        &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2SD(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N ) then
          if( recv_dir(PRC_SU) ) then
             !--- packing packets to North
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JE-JHALO+1, JE
                   !OCL NOSIMD
                   do k = KS, KS+KHALO-1
                      !n = (j-JE+JHALO-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO                     &
                      !   + k - KS + 1
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JE+JHALO-1) * KHALO        &
                         + k - KS + 1
                      ginfo(gid)%sendpack_P2ND(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif
    endif

    if( PRC_HAS_U ) then

       if ( .not. PRC_TwoD ) then

          if( PRC_HAS_W ) then
             if( recv_dir(PRC_ED) ) then
                !--- packing packets to West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS) * KHALO         &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2WU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_E ) then
             if( recv_dir(PRC_WD) ) then
                !--- packing packets to East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS)         * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO         &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2EU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to South West
          if( PRC_HAS_S .AND. PRC_HAS_W ) then
             if( recv_dir(PRC_NED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS) * KHALO         &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_S ) then
             if( recv_dir(PRC_NWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO          &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_W ) then
             if( recv_dir(PRC_SED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IS) * KHALO        &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to South East
          if( PRC_HAS_S .AND. PRC_HAS_E ) then
             if( recv_dir(PRC_NWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_S ) then
             if( recv_dir(PRC_NED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JS+JHALO-1
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IE-1) * KHALO       &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_E ) then
             if( recv_dir(PRC_SWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JS+JHALO) * KHALO * IHALO  &
                            + (i-IE+IHALO-1) * KHALO &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2SEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to North West
          if( PRC_HAS_N .AND. PRC_HAS_W ) then
             if( recv_dir(PRC_SED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IS) * KHALO                 &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_N ) then
             if( recv_dir(PRC_SWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO                  &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_W ) then
             if( recv_dir(PRC_NED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IS, IS+IHALO-1
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IS) * KHALO           &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NWU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          !--- packing packets to North East
          if( PRC_HAS_N .AND. PRC_HAS_E ) then
             if( recv_dir(PRC_SWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO         &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_N ) then
             if( recv_dir(PRC_SED) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE-JHALO+1, JE
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE+JHALO-1) * KHALO * IHALO &
                            + (i-IE-1) * KHALO               &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          elseif( PRC_HAS_E ) then
             if( recv_dir(PRC_NWD) ) then
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IE-IHALO+1, IE
                      !OCL NOSIMD
                      do k = KE-KHALO+1, KE
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IE+IHALO-1) * KHALO   &
                            + k - KE + KHALO
                         ginfo(gid)%sendpack_P2NEU(n,vid) = var(k,i,j)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

       endif

       if( PRC_HAS_S ) then
          if( recv_dir(PRC_ND) ) then
             !--- packing packets to South
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JS, JS+JHALO-1
                   !OCL NOSIMD
                   do k = KE-KHALO+1, KE
                      !n = (j-JS) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO                     &
                      !   + k - KE + KHALO
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JS) * KHALO             &
                         + k - KE + KHALO
                      ginfo(gid)%sendpack_P2SU(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N ) then
          if( recv_dir(PRC_SD) ) then
             !--- packing packets to North
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JE-JHALO+1, JE
                   !OCL NOSIMD
                   do k = KE-KHALO+1, KE
                      !n = (j-JE+JHALO-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO                     &
                      !   + k - KE + KHALO
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JE+JHALO-1) * KHALO        &
                         + k - KE + KHALO
                      ginfo(gid)%sendpack_P2NU(n,vid) = var(k,i,j)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif
    endif

    return
  end subroutine pack_3D

  subroutine pack_2D(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(in) :: var(:,:)
    integer,  intent(in) :: vid
    integer,  intent(in) :: gid

    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S

    integer :: i, j, n

    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

    !--- To 8-Direction HALO communicate

    if( .not. PRC_TwoD ) then

       if( PRC_HAS_W ) then
          !--- packing packets to West
          !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = IS, IS+IHALO-1
                n = (j-JS) * IHALO &
                   + (i-IS) + 1
                ginfo(gid)%sendpack_P2W(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_E ) then
          !--- packing packets to East
          !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = IE-IHALO+1, IE
                n = (j-JS)         * IHALO &
                   + (i-IE+IHALO-1) + 1
                ginfo(gid)%sendpack_P2E(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       !--- packing packets to South West
       if( PRC_HAS_S .AND. PRC_HAS_W ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JS, JS+JHALO-1
             do i = IS, IS+IHALO-1
                n = (j-JS) * IHALO &
                   + (i-IS) + 1
                ginfo(gid)%sendpack_P2SW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_S ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JS, JS+JHALO-1
             do i = 1, IS-1
                n = (j-JS) * IHALO &
                   + (i-1) + 1
                ginfo(gid)%sendpack_P2SW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_W ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = 1, JS-1
             do i = IS, IS+IHALO-1
                n = (j-1) * IHALO &
                   + (i-IS) + 1
                ginfo(gid)%sendpack_P2SW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       !--- packing packets to South East
       if( PRC_HAS_S .AND. PRC_HAS_E ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JS, JS+JHALO-1
             do i = IE-IHALO+1, IE
                n = (j-JS) * IHALO &
                   + (i-IE+IHALO-1) + 1
                ginfo(gid)%sendpack_P2SE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_S ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JS, JS+JHALO-1
             do i = IE+1, IE+IHALO
                n = (j-JS) * IHALO &
                   + (i-IE-1) + 1
                ginfo(gid)%sendpack_P2SE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_E ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = 1, JS-1
             do i = IE-IHALO+1, IE
                n = (j-1) * IHALO &
                   + (i-IE+IHALO-1) + 1
                ginfo(gid)%sendpack_P2SE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       !--- packing packets to North West
       if( PRC_HAS_N .AND. PRC_HAS_W ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE-JHALO+1, JE
             do i = IS, IS+IHALO-1
                n = (j-JE+JHALO-1) * IHALO &
                   + (i-IS) + 1
                ginfo(gid)%sendpack_P2NW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_N ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE-JHALO+1, JE
             do i = 1, IS-1
                n = (j-JE+JHALO-1) * IHALO &
                   + (i-1) + 1
                ginfo(gid)%sendpack_P2NW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_W ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE+1, JE+JHALO
             do i = IS, IS+IHALO-1
                n = (j-JE-1) * IHALO &
                   + (i-IS) + 1
                ginfo(gid)%sendpack_P2NW(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       !--- packing packets to North East
       if( PRC_HAS_N .AND. PRC_HAS_E ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE-JHALO+1, JE
             do i = IE-IHALO+1, IE
                n = (j-JE+JHALO-1) * IHALO &
                   + (i-IE+IHALO-1) + 1
                ginfo(gid)%sendpack_P2NE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_N ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE-JHALO+1, JE
             do i = IE+1, IE+IHALO
                n = (j-JE+JHALO-1) * IHALO &
                   + (i-IE-1) + 1
                ginfo(gid)%sendpack_P2NE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       elseif( PRC_HAS_E ) then
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE+1, JE+JHALO
             do i = IE-IHALO+1, IE
                n = (j-JE-1) * IHALO &
                   + (i-IE+IHALO-1) + 1
                ginfo(gid)%sendpack_P2NE(n,vid) = var(i,j)
             enddo
          enddo
          !$omp end do nowait
       endif

    endif

    if( PRC_HAS_S ) then
       !--- packing packets to South
       !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
       do j = JS, JS+JHALO-1
          do i = IS, IE
             n = (j-JS) * (IE-IS+1) &
                + (i-IS) + 1
             ginfo(gid)%sendpack_P2S(n,vid) = var(i,j)
          enddo
       enddo
       !$omp end do nowait
    endif

    if( PRC_HAS_N ) then
       !--- packing packets to North
       !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
       do j = JE-JHALO+1, JE
          do i = IS, IE
             n = (j-JE+JHALO-1) * (IE-IS+1) &
                + (i-IS) + 1
             ginfo(gid)%sendpack_P2N(n,vid) = var(i,j)
          enddo
       enddo
       !$omp end do
    endif

    return
  end subroutine pack_2D

  subroutine unpack_3D(var, gid, vid, recv_dir )
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_prc, only: &
       PRC_myrank
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid
    logical,  intent(in)    :: recv_dir(26)

    integer :: KS, KE, KHALO
    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    logical :: PRC_HAS_D, PRC_HAS_U
    integer :: i, j, k, n

    !---------------------------------------------------------------------------

    KS    = ginfo(gid)%KS
    KE    = ginfo(gid)%KE
    KHALO = ginfo(gid)%KHALO
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL
    PRC_HAS_D = ginfo(gid)%PRC_next(PRC_D) /= MPI_PROC_NULL
    PRC_HAS_U = ginfo(gid)%PRC_next(PRC_U) /= MPI_PROC_NULL

    if ( .not. PRC_TwoD ) then

       if( PRC_HAS_E ) then
          if( recv_dir(PRC_E) ) then
             !--- unpacking packets from East
             !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
             do j = JS, JE
                do i = IE+1, IE+IHALO
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IE-1) * (KE-KS+1)         &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_E2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_W ) then
          if( recv_dir(PRC_W) ) then
             !--- unpacking packets from West
             !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
             do j = JS, JE
                do i = IS-IHALO, IS-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS) * (KE-KS+1) * IHALO &
                         + (i-IS+IHALO) * (KE-KS+1)          &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_W2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_S .or. PRC_HAS_W ) then
          if( recv_dir(PRC_SW) ) then
             !--- unpacking packets to South West
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS-JHALO, JS-1
                do i = IS-IHALO, IS-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS+JHALO) * (KE-KS+1) * IHALO &
                         + (i-IS+IHALO) * (KE-KS+1)         &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_SW2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_S .or. PRC_HAS_E ) then
          if( recv_dir(PRC_SE) ) then
             !--- unpacking packets to South East
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JS-JHALO, JS-1
                do i = IE+1, IE+IHALO
                   !$omp simd
                   do k = KS, KE
                      n = (j-JS+JHALO) * (KE-KS+1) * IHALO &
                         + (i-IE-1) * (KE-KS+1)      &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_SE2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N .or. PRC_HAS_W ) then
          if( recv_dir(PRC_NW) ) then
             !--- unpacking packets to North West
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE+1, JE+JHALO
                do i = IS-IHALO, IS-1
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE-1) * (KE-KS+1) * IHALO &
                         + (i-IS+IHALO) * (KE-KS+1)            &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_NW2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N .or. PRC_HAS_E ) then
          if( recv_dir(PRC_NE) ) then
             !--- unpacking packets to North East
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do j = JE+1, JE+JHALO
                do i = IE+1, IE+IHALO
                   !$omp simd
                   do k = KS, KE
                      n = (j-JE-1) * (KE-KS+1) * IHALO &
                         + (i-IE-1) * (KE-KS+1)         &
                         + k - KS + 1
                      var(k,i,j) = ginfo(gid)%recvpack_NE2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

    endif

    if( PRC_HAS_S ) then
       if( recv_dir(PRC_S) ) then
          !--- unpacking packets to South
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS-JHALO, JS-1
             do i = IS, IE
                !$omp simd
                do k = KS, KE
                   n = (j-JS+JHALO) * (KE-KS+1) * (IE-IS+1) &
                      + (i-IS) * (KE-KS+1)            &
                      + k - KS + 1
                   !n = (i-IS) * (KE-KS+1) * JHALO &
                   !   + (j-JS+JHALO) * (KE-KS+1)            &
                   !   + k - KS + 1
                   var(k,i,j) = ginfo(gid)%recvpack_S2P(n,vid)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_N ) then
       if( recv_dir(PRC_N) ) then
          !--- unpacking packets to North
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JE+1, JE+JHALO
             do i = IS, IE
                !$omp simd
                do k = KS, KE
                   n = (j-JE-1) * (KE-KS+1) * (IE-IS+1) &
                      + (i-IS) * (KE-KS+1)               &
                      + k - KS + 1
                   !n = (i-IS) * (KE-KS+1) * JHALO &
                   !   + (j-JE-1) * (KE-KS+1)            &
                   !   + k - KS + 1
                   var(k,i,j) = ginfo(gid)%recvpack_N2P(n,vid)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_D ) then
       if( recv_dir(PRC_D) ) then
          !--- unpacking packets to Down
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS, JE
             do k = KS-KHALO, KS-1
                !$omp simd
                do i = IS, IE
                   !n = (j-JS) * KHALO * (IE-IS+1) &
                   !   + (i-IS) * KHALO             &
                   !   + k
                   n = (j-JS) * KHALO * (IE-IS+1) &
                      + (k-KS+KHALO) * (IE-IS+1)             &
                      + i-IS+1
                   var(k,i,j) = ginfo(gid)%recvpack_D2P(n,vid)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_U ) then
       if( recv_dir(PRC_U) ) then
          !--- unpacking packets to Up
          !$omp do private(k,i,j,n) collapse(2) OMP_SCHEDULE_
          do j = JS, JE
             do k = KE+1, KE+KHALO
                !$omp simd
                do i = IS, IE
                   !n = (j-JS) * KHALO * (IE-IS+1) &
                   !   + (i-IS) * KHALO             &
                   !   + k - KE
                   n = (j-JS) * KHALO * (IE-IS+1) &
                      + (k-KE-1) * (IE-IS+1)             &
                      + i - IS + 1
                   var(k,i,j) = ginfo(gid)%recvpack_U2P(n,vid)
                enddo
             enddo
          enddo
          !$omp end do nowait
       endif
    endif

    if( PRC_HAS_D ) then

       if ( .not. PRC_TwoD ) then

          if( PRC_HAS_E ) then
             if( recv_dir(PRC_ED) ) then
                !--- unpacking packets from East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JS)   * KHALO * IHALO &
                            + (i-IE-1) * KHALO         &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_ED2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_W ) then
             if( recv_dir(PRC_WD) ) then
                !--- unpacking packets from West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO          &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_WD2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_S .or. PRC_HAS_W ) then
             if( recv_dir(PRC_SWD) ) then
                !--- unpacking packets to South West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO         &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_SWD2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_S .or. PRC_HAS_E ) then
             if( recv_dir(PRC_SED) ) then
                !--- unpacking packets to South East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IE-1) * KHALO      &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_SED2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_N .or. PRC_HAS_W ) then
             if( recv_dir(PRC_NWD) ) then
                !--- unpacking packets to North West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO            &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_NWD2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_N .or. PRC_HAS_E ) then
             if( recv_dir(PRC_NED) ) then
                !--- unpacking packets to North East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KS-KHALO, KS-1
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IE-1) * KHALO         &
                            + k-KS+KHALO+1
                         var(k,i,j) = ginfo(gid)%recvpack_NED2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

       endif

       if( PRC_HAS_S ) then
          if( recv_dir(PRC_SD) ) then
             !--- unpacking packets to South
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JS-JHALO, JS-1
                   !OCL NOSIMD
                   do k = KS-KHALO, KS-1
                      !n = (j-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO            &
                      !   + k
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JS+JHALO) * KHALO         &
                         + k-KS+KHALO+1
                      var(k,i,j) = ginfo(gid)%recvpack_SD2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N ) then
          if( recv_dir(PRC_ND) ) then
             !--- unpacking packets to North
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JE+1, JE+JHALO
                   !OCL NOSIMD
                   do k = KS-KHALO, KS-1
                      !n = (j-JE-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO               &
                      !   + k
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JE-1) * KHALO         &
                         + k-KS+KHALO+1
                      var(k,i,j) = ginfo(gid)%recvpack_ND2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

    endif

    if( PRC_HAS_U ) then

       if ( .not. PRC_TwoD ) then

          if( PRC_HAS_E ) then
             if( recv_dir(PRC_EU) ) then
                !--- unpacking packets from East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JS)   * KHALO * IHALO &
                            + (i-IE-1) * KHALO         &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_EU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_W ) then
             if( recv_dir(PRC_WU) ) then
                !--- unpacking packets from West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS, JE
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JS) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO          &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_WU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_S .or. PRC_HAS_W ) then
             if( recv_dir(PRC_SWU) ) then
                !--- unpacking packets to South West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO         &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_SWU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_S .or. PRC_HAS_E ) then
             if( recv_dir(PRC_SEU) ) then
                !--- unpacking packets to South East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JS-JHALO, JS-1
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JS+JHALO) * KHALO * IHALO &
                            + (i-IE-1) * KHALO      &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_SEU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_N .or. PRC_HAS_W ) then
             if( recv_dir(PRC_NWU) ) then
                !--- unpacking packets to North West
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IS-IHALO, IS-1
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IS+IHALO) * KHALO            &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_NWU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

          if( PRC_HAS_N .or. PRC_HAS_E ) then
             if( recv_dir(PRC_NEU) ) then
                !--- unpacking packets to North East
                !$omp do private(k,i,j,n) OMP_SCHEDULE_
                do j = JE+1, JE+JHALO
                   do i = IE+1, IE+IHALO
                      !OCL NOSIMD
                      do k = KE+1, KE+KHALO
                         n = (j-JE-1) * KHALO * IHALO &
                            + (i-IE-1) * KHALO         &
                            + k - KE
                         var(k,i,j) = ginfo(gid)%recvpack_NEU2P(n,vid)
                      enddo
                   enddo
                enddo
                !$omp end do nowait
             endif
          endif

       endif

       if( PRC_HAS_S ) then
          if( recv_dir(PRC_SU) ) then
             !--- unpacking packets to South
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JS-JHALO, JS-1
                   !OCL NOSIMD
                   do k = KE+1, KE+KHALO
                      !n = (j-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO            &
                      !   + k - KE
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JS+JHALO) * KHALO            &
                         + k - KE
                      var(k,i,j) = ginfo(gid)%recvpack_SU2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

       if( PRC_HAS_N ) then
          if( recv_dir(PRC_NU) ) then
             !--- unpacking packets to North
             !$omp do private(k,i,j,n) OMP_SCHEDULE_
             do i = IS, IE
                do j = JE+1, JE+JHALO
                   !OCL NOSIMD
                   do k = KE+1, KE+KHALO
                      !n = (j-JE-1) * KHALO * (IE-IS+1) &
                      !   + (i-IS) * KHALO               &
                      !   + k - KE
                      n = (i-IS) * KHALO * JHALO &
                         + (j-JE-1) * KHALO            &
                         + k - KE
                      var(k,i,j) = ginfo(gid)%recvpack_NU2P(n,vid)
                   enddo
                enddo
             enddo
             !$omp end do nowait
          endif
       endif

    endif

    return
  end subroutine unpack_3D

  subroutine unpack_2D(var, gid, vid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid
    integer,  intent(in)    :: vid

    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S

    integer :: i, j, n
    !---------------------------------------------------------------------------

    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

    if ( .not. PRC_TwoD ) then

       if( PRC_HAS_E ) then
          !--- unpacking packets from East
          !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = IE+1, IE+IHALO
                n = (j-JS)   * IHALO &
                   + (i-IE-1) + 1
                var(i,j) = ginfo(gid)%recvpack_E2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_W ) then
          !--- unpacking packets from West
          !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = 1, IS-1
                n = (j-JS) * IHALO &
                   + (i-1) + 1
                var(i,j) = ginfo(gid)%recvpack_W2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_S .or. PRC_HAS_W ) then
          !--- unpacking packets to South West
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = 1, JS-1
             do i = 1, IS-1
                n = (j-1) * IHALO &
                   + (i-1) + 1
                var(i,j) = ginfo(gid)%recvpack_SW2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_S .or. PRC_HAS_E ) then
          !--- unpacking packets to South East
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = 1, JS-1
             do i = IE+1, IE+IHALO
                n = (j-1) * IHALO &
                   + (i-IE-1) + 1
                var(i,j) = ginfo(gid)%recvpack_SE2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_N .or. PRC_HAS_W ) then
          !--- unpacking packets to North West
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE+1, JE+JHALO
             do i = 1, IS-1
                n = (j-JE-1) * IHALO &
                   + (i-1) + 1
                var(i,j) = ginfo(gid)%recvpack_NW2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( PRC_HAS_N .or. PRC_HAS_E ) then
          !--- unpacking packets to North East
          !$omp do private(i,j,n) OMP_SCHEDULE_
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                n = (j-JE-1) * IHALO &
                   + (i-IE-1) + 1
                var(i,j) = ginfo(gid)%recvpack_NE2P(n,vid)
             enddo
          enddo
          !$omp end do nowait
       endif

    endif

    if( PRC_HAS_S ) then
       !--- unpacking packets to South
       !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
       do j = 1, JS-1
          do i = IS, IE
             n = (j-1) * (IE-IS+1) &
                + (i-IS) + 1
             var(i,j) = ginfo(gid)%recvpack_S2P(n,vid)
          enddo
       enddo
       !$omp end do nowait
    endif

    if( PRC_HAS_N ) then
       !--- unpacking packets to North
       !$omp do private(i,j,n) OMP_SCHEDULE_ collapse(2)
       do j = JE+1, JE+JHALO
          do i = IS, IE
             n = (j-JE-1) * (IE-IS+1) &
                + (i-IS) + 1
             var(i,j) = ginfo(gid)%recvpack_N2P(n,vid)
          enddo
       enddo
       !$omp end do
    endif

    return
  end subroutine unpack_2D

  subroutine copy_boundary_3D(var, gid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:,:)
    integer,  intent(in)    :: gid

    integer :: KA
    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    integer :: k, i, j
    !---------------------------------------------------------------------------

    KA    = ginfo(gid)%KA
    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

    !--- copy inner data to HALO(North)
    if ( .NOT. PRC_HAS_N ) then
       do j = JE+1, JE+JHALO
          !$omp do
          do i = IS, IE
             do k = 1, KA
                var(k,i,j) = var(k,i,JE)
             enddo
          enddo
          !$omp end do nowait
       enddo
    endif

    !--- copy inner data to HALO(South)
    if ( .NOT. PRC_HAS_S ) then
       do j = JS-JHALO, JS-1
          !$omp do
          do i = IS, IE
             do k = 1, KA
                var(k,i,j) = var(k,i,JS)
             enddo
          enddo
          !$omp end do nowait
       enddo
    endif

    if ( .not. PRC_TwoD ) then

       !--- copy inner data to HALO(East)
       if ( .NOT. PRC_HAS_E ) then
          !$omp do
          do j = JS, JE
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,IE,j)
                enddo
             enddo
          enddo
          !$omp end do nowait
       end if

       !--- copy inner data to HALO(West)
       if ( .NOT. PRC_HAS_W ) then
          !$omp do
          do j = JS, JE
             do i = IS-IHALO, IS-1
                var(:,i,j) = var(:,IS,j)
             enddo
          enddo
          !$omp end do nowait
       end if

       !--- copy inner data to HALO(NorthWest)
       if ( .NOT. PRC_HAS_N .AND. &
          .NOT. PRC_HAS_W ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,IS,JE)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_N ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,i,JE)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_W ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,IS,j)
                enddo
             enddo
          enddo
       endif

       !--- copy inner data to HALO(SouthWest)
       if ( .NOT. PRC_HAS_S .AND. &
          .NOT. PRC_HAS_W ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,IS,JS)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_S ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,i,JS)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_W ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                do k = 1, KA
                   var(k,i,j) = var(k,IS,j)
                enddo
             enddo
          enddo
       endif

       !--- copy inner data to HALO(NorthEast)
       if ( .NOT. PRC_HAS_N .AND. &
          .NOT. PRC_HAS_E ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,IE,JE)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_N ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,i,JE)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_E ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,IE,j)
                enddo
             enddo
          enddo
       endif

       !--- copy inner data to HALO(SouthEast)
       if ( .NOT. PRC_HAS_S .AND. &
          .NOT. PRC_HAS_E ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,IE,JS)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_S ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,i,JS)
                enddo
             enddo
          enddo
       elseif( .NOT. PRC_HAS_E ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                do k = 1, KA
                   var(k,i,j) = var(k,IE,j)
                enddo
             enddo
          enddo
       endif

    end if

    return
  end subroutine copy_boundary_3D

  subroutine copy_boundary_2D(var, gid)
    use scale_prc_cartesC, only: &
       PRC_TwoD
    implicit none

    real(RP), intent(inout) :: var(:,:)
    integer,  intent(in)    :: gid

    integer :: IS, IE, IHALO
    integer :: JS, JE, JHALO
    logical :: PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S
    integer :: i, j
    !---------------------------------------------------------------------------

    IS    = ginfo(gid)%IS
    IE    = ginfo(gid)%IE
    IHALO = ginfo(gid)%IHALO
    JS    = ginfo(gid)%JS
    JE    = ginfo(gid)%JE
    JHALO = ginfo(gid)%JHALO

    PRC_HAS_W = ginfo(gid)%PRC_next(PRC_W) /= MPI_PROC_NULL
    PRC_HAS_N = ginfo(gid)%PRC_next(PRC_N) /= MPI_PROC_NULL
    PRC_HAS_E = ginfo(gid)%PRC_next(PRC_E) /= MPI_PROC_NULL
    PRC_HAS_S = ginfo(gid)%PRC_next(PRC_S) /= MPI_PROC_NULL

    !--- copy inner data to HALO(North)
    if( .NOT. PRC_HAS_N ) then
       do j = JE+1, JE+JHALO
          !$omp do
          do i = IS, IE
             var(i,j) = var(i,JE)
          enddo
          !$omp end do nowait
       enddo
    endif

    !--- copy inner data to HALO(South)
    if( .NOT. PRC_HAS_S ) then
       do j = JS-JHALO, JS-1
          !$omp do
          do i = IS, IE
             var(i,j) = var(i,JS)
          enddo
          !$omp end do nowait
       enddo
    endif

    if ( .not. PRC_TwoD ) then

       if( .NOT. PRC_HAS_E ) then
          !$omp do
          do j = JS, JE
             do i = IE+1, IE+IHALO
                var(i,j) = var(IE,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       if( .NOT. PRC_HAS_W ) then
          !$omp do
          do j = JS, JE
             do i = IS-IHALO, IS-1
                var(i,j) = var(IS,j)
             enddo
          enddo
          !$omp end do nowait
       endif

       !--- copy inner data to HALO(NorthWest)
       if( .NOT. PRC_HAS_N .AND. .NOT. PRC_HAS_W ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                var(i,j) = var(IS,JE)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_N ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                var(i,j) = var(i,JE)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_W ) then
          do j = JE+1, JE+JHALO
             do i = IS-IHALO, IS-1
                var(i,j) = var(IS,j)
             enddo
          enddo
       endif

       !--- copy inner data to HALO(SouthWest)
       if( .NOT. PRC_HAS_S .AND. .NOT. PRC_HAS_W ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                var(i,j) = var(IS,JS)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_S ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                var(i,j) = var(i,JS)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_W ) then
          do j = JS-IHALO, JS-1
             do i = IS-IHALO, IS-1
                var(i,j) = var(IS,j)
             enddo
          enddo
       endif

       !--- copy inner data to HALO(NorthEast)
       if( .NOT. PRC_HAS_N .AND. .NOT. PRC_HAS_E ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                var(i,j) = var(IE,JE)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_N ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                var(i,j) = var(i,JE)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_E ) then
          do j = JE+1, JE+JHALO
             do i = IE+1, IE+IHALO
                var(i,j) = var(IE,j)
             enddo
          enddo
       endif

       !--- copy inner data to HALO(SouthEast)
       if( .NOT. PRC_HAS_S .AND. .NOT. PRC_HAS_E ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                var(i,j) = var(IE,JS)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_S ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                var(i,j) = var(i,JS)
             enddo
          enddo
       elseif( .NOT. PRC_HAS_E ) then
          do j = JS-IHALO, JS-1
             do i = IE+1, IE+IHALO
                var(i,j) = var(IE,j)
             enddo
          enddo
       endif

    end if

    return
  end subroutine copy_boundary_2D

end module scale_comm_cartesC
