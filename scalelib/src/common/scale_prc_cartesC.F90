!-------------------------------------------------------------------------------
!> module process / cartesC
!!
!! @par Description
!!          MPI process management module for Cartesian-C grid
!!
!! @author Team SCALE
!!
!<
#include "scalelib.h"
module scale_prc_cartesC
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use mpi
  use scale_precision
  use scale_io
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: PRC_CARTESC_setup
  public :: PRC_CARTESC_finalize

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  integer, public, parameter   :: PRC_W  = 1       !< [node direction] west
  integer, public, parameter   :: PRC_N  = 2       !< [node direction] north
  integer, public, parameter   :: PRC_E  = 3       !< [node direction] east
  integer, public, parameter   :: PRC_S  = 4       !< [node direction] south
  integer, public, parameter   :: PRC_NW = 5       !< [node direction] northwest
  integer, public, parameter   :: PRC_NE = 6       !< [node direction] northeast
  integer, public, parameter   :: PRC_SW = 7       !< [node direction] southwest
  integer, public, parameter   :: PRC_SE = 8       !< [node direction] southeast

  integer, public, parameter   :: PRC_D   = 9       !< [node direction]           down
  integer, public, parameter   :: PRC_WD  = 10      !< [node direction] west      down
  integer, public, parameter   :: PRC_ND  = 11      !< [node direction] north     down
  integer, public, parameter   :: PRC_ED  = 12      !< [node direction] east      down
  integer, public, parameter   :: PRC_SD  = 13      !< [node direction] south     down
  integer, public, parameter   :: PRC_NWD = 14      !< [node direction] northwest down
  integer, public, parameter   :: PRC_NED = 15      !< [node direction] northeast down
  integer, public, parameter   :: PRC_SWD = 16      !< [node direction] southwest down
  integer, public, parameter   :: PRC_SED = 17      !< [node direction] southeast down

  integer, public, parameter   :: PRC_U   = 18      !< [node direction]           up
  integer, public, parameter   :: PRC_WU  = 19      !< [node direction] west      up
  integer, public, parameter   :: PRC_NU  = 20      !< [node direction] north     up
  integer, public, parameter   :: PRC_EU  = 21      !< [node direction] east      up
  integer, public, parameter   :: PRC_SU  = 22      !< [node direction] south     up
  integer, public, parameter   :: PRC_NWU = 23      !< [node direction] northwest up
  integer, public, parameter   :: PRC_NEU = 24      !< [node direction] northeast up
  integer, public, parameter   :: PRC_SWU = 25      !< [node direction] southwest up
  integer, public, parameter   :: PRC_SEU = 26      !< [node direction] southeast up

  integer, public              :: PRC_NUM_X  = 1    !< x length of 3D processor topology
  integer, public              :: PRC_NUM_Y  = 1    !< y length of 3D processor topology
  integer, public              :: PRC_NUM_Z  = 1    !< z length of 3D processor topology

  integer, public, allocatable :: PRC_2Drank(:,:)   !< node index in 3D topology
  integer, public              :: PRC_next(26) = -1 !< node ID of 26 neighbour process

  logical, public              :: PRC_HAS_W
  logical, public              :: PRC_HAS_N
  logical, public              :: PRC_HAS_E
  logical, public              :: PRC_HAS_S
  logical, public              :: PRC_HAS_D
  logical, public              :: PRC_HAS_U

  logical, public              :: PRC_PERIODIC_X   = .true.  !< periodic condition or not (X)?
  logical, public              :: PRC_PERIODIC_Y   = .true.  !< periodic condition or not (Y)?
  logical, public              :: PRC_PERIODIC_Z   = .false. !< periodic condition or not (Z)?

  logical, public              :: PRC_TwoD         = .false. !< 2D experiment

  integer, public              :: PRC_LOCAL_COMM_Z           !< sub communicator for z direction
  integer, public              :: PRC_LOCAL_COMM_X           !< sub communicator for x direction
  integer, public              :: PRC_LOCAL_COMM_Y           !< sub communicator for y direction
  integer, public              :: PRC_LOCAL_COMM_H           !< sub communicator for horizontal directions

  integer, public              :: PRC_NUM_XL  = 1            !< x length of local 2D processor topology
  integer, public              :: PRC_NUM_YL  = 1            !< y length of local 2D processor topology
  integer, public              :: PRC_next_2Dtopology(26)    !< node ID of 8 neighborhood processes in PRC_LOCAL_COMM_WORLD
  logical, public              :: PRC_HAS_W_2Dtopology
  logical, public              :: PRC_HAS_N_2Dtopology
  logical, public              :: PRC_HAS_E_2Dtopology
  logical, public              :: PRC_HAS_S_2Dtopology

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
  !> Setup Processor topology
  subroutine PRC_CARTESC_setup
    use scale_prc, only: &
       PRC_abort,                &
       PRC_masterrank,           &
       PRC_mpi_alive,            &
       PRC_ABORT_COMM_WORLD,     &
       PRC_UNIVERSAL_COMM_WORLD, &
       PRC_UNIVERSAL_nprocs,     &
       PRC_UNIVERSAL_myrank,     &
       PRC_UNIVERSAL_IsMaster,   &
       PRC_GLOBAL_COMM_WORLD,    &
       PRC_GLOBAL_nprocs,        &
       PRC_GLOBAL_myrank,        &
       PRC_GLOBAL_IsMaster,      &
       PRC_LOCAL_COMM_WORLD,     &
       PRC_nprocs,               &
       PRC_myrank,               &
       PRC_IsMaster
    implicit none

    logical :: PRC_CART_REORDER = .false. !< flag for rank reordering over the cartesian map

    namelist / PARAM_PRC_CARTESC / &
       PRC_NUM_X,      &
       PRC_NUM_Y,      &
       PRC_NUM_Z,      &
       PRC_PERIODIC_X, &
       PRC_PERIODIC_Y, &
       PRC_CART_REORDER, &
       PRC_NUM_XL,      &
       PRC_NUM_YL

    logical :: period     (3)
    integer :: divide     (3)
    integer :: coords_W   (3)
    integer :: coords_N   (3)
    integer :: coords_E   (3)
    integer :: coords_S   (3)
    integer :: coords_D   (3)
    integer :: coords_U   (3)
    integer :: next_coords(3)
    logical :: remain_dims(3)
    integer :: iptbl
    integer :: next(26)

    integer :: ierr
    integer :: p
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("PRC_CARTESC_setup",*) 'Setup'

    if ( IO_L ) then
       LOG_NEWLINE
       LOG_PROGRESS(*) 'start making Cartesian topology'
       LOG_NEWLINE
       LOG_INFO("PRC_CARTESC_setup",*) 'Process information '
       LOG_INFO_CONT('(1x,A,I12)')     'UNIVERSAL_COMM_WORLD        : ', PRC_UNIVERSAL_COMM_WORLD
       LOG_INFO_CONT('(1x,A,I12)')     'total process [UNIVERSAL]   : ', PRC_UNIVERSAL_nprocs
       LOG_INFO_CONT('(1x,A,I12)')     'my process ID [UNIVERSAL]   : ', PRC_UNIVERSAL_myrank
       LOG_INFO_CONT('(1x,A,L12)')     'master rank?  [UNIVERSAL]   : ', PRC_UNIVERSAL_IsMaster
       LOG_INFO_CONT('(1x,A,I12)')     'GLOBAL_COMM_WORLD           : ', PRC_GLOBAL_COMM_WORLD
       LOG_INFO_CONT('(1x,A,I12)')     'total process [GLOBAL]      : ', PRC_GLOBAL_nprocs
       LOG_INFO_CONT('(1x,A,I12)')     'my process ID [GLOBAL]      : ', PRC_GLOBAL_myrank
       LOG_INFO_CONT('(1x,A,L12)')     'master rank?  [GLOBAL]      : ', PRC_GLOBAL_IsMaster
       LOG_INFO_CONT('(1x,A,I12)')     'LOCAL_COMM_WORLD            : ', PRC_LOCAL_COMM_WORLD
       LOG_INFO_CONT('(1x,A,I12)')     'total process [LOCAL]       : ', PRC_nprocs
       LOG_INFO_CONT('(1x,A,I12)')     'my process ID [LOCAL]       : ', PRC_myrank
       LOG_INFO_CONT('(1x,A,L12)')     'master rank?  [LOCAL]       : ', PRC_IsMaster
       LOG_INFO_CONT('(1x,A,I12)')     'ABORT_COMM_WORLD            : ', PRC_ABORT_COMM_WORLD
       LOG_INFO_CONT('(1x,A,I12)')     'master rank ID [each world] : ', PRC_masterrank
    endif

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_PRC_CARTESC,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("PRC_CARTESC_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("PRC_CARTESC_setup",*) 'Not appropriate names in namelist PARAM_PRC_CARTESC. Check!'
       call PRC_abort
    endif
    if( IO_NML ) write(IO_FID_NML,nml=PARAM_PRC_CARTESC)

    LOG_NEWLINE
    LOG_INFO("PRC_CARTESC_setup",*) 'Process allocation '
    LOG_INFO_CONT(*)                'No. of Node   :', PRC_NUM_X," x ",PRC_NUM_Y, " x ", PRC_NUM_Z

    if ( PRC_NUM_X*PRC_NUM_Y*PRC_NUM_Z /= PRC_nprocs ) then
       LOG_ERROR("PRC_CARTESC_setup",*) 'total number of node does not match that requested. Check!'
       call PRC_abort
    endif

    if ( mod(PRC_nprocs,PRC_NUM_X) /= 0 ) then
       LOG_ERROR("PRC_CARTESC_setup",*) 'number of requested node cannot devide to 2D. Check!'
       call PRC_abort
    endif

    ! set communication topology
    allocate( PRC_2Drank(-1:PRC_nprocs-1,3) )
    PRC_2Drank(:,:) = -1

    do p = 0, PRC_nprocs-1
       PRC_2Drank(p,3) = mod(p,PRC_NUM_Z)
       PRC_2Drank(p,1) = mod(p-PRC_2Drank(p,3),PRC_NUM_Z*PRC_NUM_X) / PRC_NUM_Z
       PRC_2Drank(p,2) = (p-PRC_2Drank(p,3)-PRC_2Drank(p,1)*PRC_NUM_Z)/(PRC_NUM_Z*PRC_NUM_X)
    enddo

    divide(1) = PRC_NUM_Y
    divide(2) = PRC_NUM_X
    divide(3) = PRC_NUM_Z
    period(1) = PRC_PERIODIC_Y
    period(2) = PRC_PERIODIC_X
    period(3) = PRC_PERIODIC_Z
    if ( PRC_mpi_alive ) then
       call MPI_CART_CREATE(PRC_LOCAL_COMM_WORLD,3,divide,period,PRC_CART_REORDER,iptbl,ierr)
       call MPI_CART_SHIFT(iptbl,0,1,PRC_next(PRC_S),PRC_next(PRC_N),ierr) ! next rank search South/North
       call MPI_CART_SHIFT(iptbl,1,1,PRC_next(PRC_W),PRC_next(PRC_E),ierr) ! next rank search West/East
       call MPI_CART_SHIFT(iptbl,2,1,PRC_next(PRC_D),PRC_next(PRC_U),ierr) ! next rank search Down/Up

       ! create sub communicators
       remain_dims(1) = .false.
       remain_dims(2) = .false.
       remain_dims(3) = .true.
       call MPI_CART_SUB(iptbl,remain_dims,PRC_LOCAL_COMM_Z,ierr)

       remain_dims(1) = .false.
       remain_dims(2) = .true.
       remain_dims(3) = .false.
       call MPI_CART_SUB(iptbl,remain_dims,PRC_LOCAL_COMM_X,ierr)

       remain_dims(1) = .true.
       remain_dims(2) = .false.
       remain_dims(3) = .false.
       call MPI_CART_SUB(iptbl,remain_dims,PRC_LOCAL_COMM_Y,ierr)

       remain_dims(1) = .true.
       remain_dims(2) = .true.
       remain_dims(3) = .false.
       call MPI_CART_SUB(iptbl,remain_dims,PRC_LOCAL_COMM_H,ierr)

       ! get neighbor_coordinates
       PRC_HAS_W = PRC_next(PRC_W) /= MPI_PROC_NULL
       if( PRC_HAS_W ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_W),3,coords_W,ierr)
       PRC_HAS_N = PRC_next(PRC_N) /= MPI_PROC_NULL
       if( PRC_HAS_N ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_N),3,coords_N,ierr)
       PRC_HAS_E = PRC_next(PRC_E) /= MPI_PROC_NULL
       if( PRC_HAS_E ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_E),3,coords_E,ierr)
       PRC_HAS_S = PRC_next(PRC_S) /= MPI_PROC_NULL
       if( PRC_HAS_S ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_S),3,coords_S,ierr)
       PRC_HAS_D = PRC_next(PRC_D) /= MPI_PROC_NULL
       if( PRC_HAS_D ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_D),3,coords_D,ierr)
       PRC_HAS_U = PRC_next(PRC_U) /= MPI_PROC_NULL
       if( PRC_HAS_U ) call MPI_CART_COORDS(iptbl,PRC_next(PRC_U),3,coords_U,ierr)

       ! next rank search NorthWest
       if (      .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_NW) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_W(3) ! coords_N(3) = coords_W(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NW), ierr)
       endif
       ! next rank search NorthEast
       if (      .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_NE) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_E(3) ! coords_N(3) = coords_E(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NE), ierr)
       endif
       ! next rank search SouthWest
       if (      .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_SW) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_W(3) ! coords_S(3) = coords_W(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SW), ierr)
       endif
       ! next rank search SouthEast
       if (      .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_SE) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_E(3) ! coords_S(3) = coords_E(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SE), ierr)
       endif

       ! next rank search NorthWest
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_WD) = MPI_PROC_NULL
       else
          next_coords(1) = coords_D(1) ! coords_W(1) = coords_D(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_WD), ierr)
       endif
       ! next rank search NorthEast
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_N ) then
          PRC_next(PRC_ND) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_N(2) ! coords_N(2) = coords_D(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_ND), ierr)
       endif
       ! next rank search SouthWest
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_ED) = MPI_PROC_NULL
       else
          next_coords(1) = coords_D(1) ! coords_E(1) = coords_D(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_ED), ierr)
       endif
       ! next rank search SouthEast
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_S ) then
          PRC_next(PRC_SD) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_S(2) ! coords_S(2) = coords_D(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SD), ierr)
       endif

       ! next rank search NorthWest
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_WU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_U(1) ! coords_W(1) = coords_D(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_WU), ierr)
       endif
       ! next rank search NorthEast
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_N ) then
          PRC_next(PRC_NU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_N(2) ! coords_N(2) = coords_D(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NU), ierr)
       endif
       ! next rank search SouthWest
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_EU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_U(1) ! coords_E(1) = coords_D(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_EU), ierr)
       endif
       ! next rank search SouthEast
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_S ) then
          PRC_next(PRC_SU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_S(2) ! coords_S(2) = coords_D(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SU), ierr)
       endif

       ! next rank search NorthWest Down
       if(       .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_NWD) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NWD), ierr)
       endif
       ! next rank search NorthEast Down
       if(       .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_NED) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NED), ierr)
       endif
       ! next rank search SouthWest Down
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_SWD) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SWD), ierr)
       endif
       ! next rank search SouthEast Down
       if (      .NOT. PRC_HAS_D &
            .OR. .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_SED) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_D(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SED), ierr)
       endif

       ! next rank search NorthWest Up
       if(       .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_NWU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NWU), ierr)
       endif
       ! next rank search NorthEast Up
       if(       .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_N &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_NEU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_N(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_NEU), ierr)
       endif
       ! next rank search SouthWest Up
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_W ) then
          PRC_next(PRC_SWU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_W(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SWU), ierr)
       endif
       ! next rank search SouthEast Up
       if (      .NOT. PRC_HAS_U &
            .OR. .NOT. PRC_HAS_S &
            .OR. .NOT. PRC_HAS_E ) then
          PRC_next(PRC_SEU) = MPI_PROC_NULL
       else
          next_coords(1) = coords_S(1)
          next_coords(2) = coords_E(2)
          next_coords(3) = coords_U(3)
          call MPI_CART_RANK(iptbl, next_coords, PRC_next(PRC_SEU), ierr)
       endif

       call MPI_COMM_FREE(iptbl,ierr)
    endif

    next(:) = max(PRC_next(:),-1) ! avoid if MPI_PROC_NULL < -1

    LOG_INFO("PRC_CARTESC_setup",*) 'Node 3D topology :'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       'NWD(',next(PRC_NWD),',',PRC_2Drank(next(PRC_NWD),1),',',PRC_2Drank(next(PRC_NWD),2),')', &
    ' - ND(',next(PRC_ND) ,',',PRC_2Drank(next(PRC_ND) ,1),',',PRC_2Drank(next(PRC_ND) ,2),')', &
    ' - NED(',next(PRC_NED),',',PRC_2Drank(next(PRC_NED),1),',',PRC_2Drank(next(PRC_NED),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' WD(',next(PRC_WD),',',PRC_2Drank(next(PRC_WD),1),',',PRC_2Drank(next(PRC_WD),2),')', &
    ' -  D(',next(PRC_D) ,',',PRC_2Drank(next(PRC_D), 1),',',PRC_2Drank(next(PRC_D), 2),')', &
    ' -  ED(',next(PRC_ED),',',PRC_2Drank(next(PRC_ED),1),',',PRC_2Drank(next(PRC_ED),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       'SWD(',next(PRC_SWD),',',PRC_2Drank(next(PRC_SWD),1),',',PRC_2Drank(next(PRC_SWD),2),')', &
    ' - SD(',next(PRC_SD) ,',',PRC_2Drank(next(PRC_SD) ,1),',',PRC_2Drank(next(PRC_SD) ,2),')', &
    ' - SED(',next(PRC_SED),',',PRC_2Drank(next(PRC_SED),1),',',PRC_2Drank(next(PRC_SED),2),')'

    LOG_NEWLINE
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' NW(',next(PRC_NW),',',PRC_2Drank(next(PRC_NW),1),',',PRC_2Drank(next(PRC_NW),2),')', &
    ' -  N(',next(PRC_N) ,',',PRC_2Drank(next(PRC_N) ,1),',',PRC_2Drank(next(PRC_N) ,2),')', &
    ' -  NE(',next(PRC_NE),',',PRC_2Drank(next(PRC_NE),1),',',PRC_2Drank(next(PRC_NE),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       '  W(',next(PRC_W),',',PRC_2Drank(next(PRC_W),1),',',PRC_2Drank(next(PRC_W),2),')', &
    ' -  P(',PRC_myrank ,',',PRC_2Drank(PRC_myrank, 1),',',PRC_2Drank(PRC_myrank, 2),')', &
    ' -   E(',next(PRC_E),',',PRC_2Drank(next(PRC_E),1),',',PRC_2Drank(next(PRC_E),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' SW(',next(PRC_SW),',',PRC_2Drank(next(PRC_SW),1),',',PRC_2Drank(next(PRC_SW),2),')', &
    ' -  S(',next(PRC_S) ,',',PRC_2Drank(next(PRC_S) ,1),',',PRC_2Drank(next(PRC_S) ,2),')', &
    ' -  SE(',next(PRC_SE),',',PRC_2Drank(next(PRC_SE),1),',',PRC_2Drank(next(PRC_SE),2),')'

    LOG_NEWLINE
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       'NWU(',next(PRC_NWU),',',PRC_2Drank(next(PRC_NWU),1),',',PRC_2Drank(next(PRC_NWU),2),')', &
    ' - NU(',next(PRC_NU) ,',',PRC_2Drank(next(PRC_NU) ,1),',',PRC_2Drank(next(PRC_NU) ,2),')', &
    ' - NEU(',next(PRC_NEU),',',PRC_2Drank(next(PRC_NEU),1),',',PRC_2Drank(next(PRC_NEU),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' WU(',next(PRC_WU),',',PRC_2Drank(next(PRC_WU),1),',',PRC_2Drank(next(PRC_WU),2),')', &
    ' -  U(',next(PRC_U) ,',',PRC_2Drank(next(PRC_U), 1),',',PRC_2Drank(next(PRC_U), 2),')', &
    ' -  EU(',next(PRC_EU),',',PRC_2Drank(next(PRC_EU),1),',',PRC_2Drank(next(PRC_EU),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       'SWU(',next(PRC_SWU),',',PRC_2Drank(next(PRC_SWU),1),',',PRC_2Drank(next(PRC_SWU),2),')', &
    ' - SU(',next(PRC_SU) ,',',PRC_2Drank(next(PRC_SU) ,1),',',PRC_2Drank(next(PRC_SU) ,2),')', &
    ' - SEU(',next(PRC_SEU),',',PRC_2Drank(next(PRC_SEU),1),',',PRC_2Drank(next(PRC_SEU),2),')'

    LOG_NEWLINE
    LOG_INFO("PRC_CARTESC_setup",*) 'Process allocation in local 2D topology'
    LOG_INFO_CONT(*)                'No. of Node   :', PRC_NUM_XL," x ",PRC_NUM_YL

    if( PRC_NUM_XL * PRC_NUM_YL /= PRC_NUM_Z ) then
       LOG_ERROR("PRC_CARTESC_setup",*) 'number of nodes in vertical direction does not match that requested. Check!'
       call PRC_abort
    endif

    PRC_next_2Dtopology = MPI_PROC_NULL
    call PRC_CARTESC_2Dtopology_setup( &
       PRC_LOCAL_COMM_WORLD, &
       PRC_next, &
       PRC_LOCAL_COMM_Z, &
       PRC_NUM_XL, PRC_NUM_YL, &
       PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
       PRC_next_2Dtopology(1:8), PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology &
       )

    next(:) = max(PRC_next_2Dtopology(:),-1) ! avoid if MPI_PROC_NULL < -1

    LOG_INFO("PRC_CARTESC_2D_topology_setup",*) 'Node 2D topology :'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' NW(',next(PRC_NW),',',PRC_2Drank(next(PRC_NW),1),',',PRC_2Drank(next(PRC_NW),2),')', &
    ' -  N(',next(PRC_N) ,',',PRC_2Drank(next(PRC_N) ,1),',',PRC_2Drank(next(PRC_N) ,2),')', &
    ' -  NE(',next(PRC_NE),',',PRC_2Drank(next(PRC_NE),1),',',PRC_2Drank(next(PRC_NE),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       '  W(',next(PRC_W),',',PRC_2Drank(next(PRC_W),1),',',PRC_2Drank(next(PRC_W),2),')', &
    ' -  P(',PRC_myrank ,',',PRC_2Drank(PRC_myrank, 1),',',PRC_2Drank(PRC_myrank, 2),')', &
    ' -   E(',next(PRC_E),',',PRC_2Drank(next(PRC_E),1),',',PRC_2Drank(next(PRC_E),2),')'
    LOG_INFO_CONT('(1x,A)') '              |                       |                        |'
    LOG_INFO_CONT('(1x,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A,A,I5,A,I5,A,I5,A)') &
       ' SW(',next(PRC_SW),',',PRC_2Drank(next(PRC_SW),1),',',PRC_2Drank(next(PRC_SW),2),')', &
    ' -  S(',next(PRC_S) ,',',PRC_2Drank(next(PRC_S) ,1),',',PRC_2Drank(next(PRC_S) ,2),')', &
    ' -  SE(',next(PRC_SE),',',PRC_2Drank(next(PRC_SE),1),',',PRC_2Drank(next(PRC_SE),2),')'

    return
  end subroutine PRC_CARTESC_setup

  !> Setup Processor topology
  subroutine PRC_CARTESC_finalize
    implicit none
    integer :: ierr
    !---------------------------------------------------------------------------

    PRC_next(:) = -1
    PRC_PERIODIC_X = .true.
    PRC_PERIODIC_Y = .true.
    PRC_TwoD       = .false.

    deallocate( PRC_2Drank )

    return
  end subroutine PRC_CARTESC_finalize

    subroutine PRC_CARTESC_2Dtopology_setup( &
      PRC_LOCAL_COMM_WORLD, &
      PRC_next, &
      PRC_LOCAL_COMM_Z, &
      PRC_NUM_X_LOCAL, PRC_NUM_Y_LOCAL, &
      PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
      PRC_next_2Dtopology, PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology &
      )
    use scale_prc, only: &
       PRC_abort
      implicit none
      integer, intent(in)  :: PRC_LOCAL_COMM_WORLD
      integer, intent(in)  :: PRC_next(26)            !< node ID of 26 neighborhood processes in PRC_LOCAL_COMM_WORLD
      integer, intent(in)  :: PRC_LOCAL_COMM_Z        !< local communicator
      integer, intent(in)  :: PRC_NUM_X_LOCAL         !< number of processes in x direction in PRC_LOCAL_COMM_Z
      integer, intent(in)  :: PRC_NUM_Y_LOCAL         !< number of processes in x direction in PRC_LOCAL_COMM_Z
      logical, intent(in)  :: PRC_HAS_W
      logical, intent(in)  :: PRC_HAS_N
      logical, intent(in)  :: PRC_HAS_E
      logical, intent(in)  :: PRC_HAS_S
      integer, intent(out) :: PRC_next_2Dtopology(8)  !< node ID of 8 neighborhood processes in PRC_LOCAL_COMM_WORLD
      logical, intent(out) :: PRC_HAS_W_2Dtopology
      logical, intent(out) :: PRC_HAS_N_2Dtopology
      logical, intent(out) :: PRC_HAS_E_2Dtopology
      logical, intent(out) :: PRC_HAS_S_2Dtopology

      integer, allocatable :: PRC_next_zall(:,:)
      integer, allocatable :: PRC_ranks(:)
      integer, allocatable :: PRC_neighbors(:,:)

      integer :: next(8)
      integer :: PRC_myrank
      integer :: rank, rankx
      integer :: k, i, j, p1, p2
      integer :: ierr, p

      call MPI_comm_rank(PRC_LOCAL_COMM_WORLD,PRC_myrank,ierr)
      call MPI_comm_size(PRC_LOCAL_COMM_Z, PRC_NUM_Z,  ierr)

      allocate( PRC_next_zall(8, PRC_NUM_Z) )
      PRC_next_zall = -1

      allocate( PRC_ranks(PRC_NUM_Z) )
      PRC_ranks = -1

      allocate( PRC_neighbors(PRC_NUM_X_LOCAL * 3, PRC_NUM_Y_LOCAL * 3) )
      PRC_neighbors = -1

      call MPI_allgather(PRC_myrank,    1, MPI_INTEGER, PRC_ranks,     1, MPI_INTEGER, PRC_LOCAL_COMM_Z, ierr)
      call MPI_allgather(PRC_next(1:8), 8, MPI_INTEGER, PRC_next_zall, 8, MPI_INTEGER, PRC_LOCAL_COMM_Z, ierr)

      do p2 = 0, PRC_NUM_Y_LOCAL - 1
         do p1 = 0, PRC_NUM_X_LOCAL - 1
            i = 1 + p1 + PRC_NUM_X_LOCAL
            j = 1 + p2 + PRC_NUM_Y_LOCAL
            k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
            PRC_neighbors(i,j) = PRC_ranks(k)
         enddo
      enddo

      if( PRC_HAS_W ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1
               j = 1 + p2 + PRC_NUM_Y_LOCAL
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_W, k)
            enddo
         enddo
      endif

      if( PRC_HAS_N ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1 + PRC_NUM_X_LOCAL
               j = 1 + p2 + PRC_NUM_Y_LOCAL * 2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_N, k)
            enddo
         enddo
      endif

      if( PRC_HAS_E ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1 + PRC_NUM_X_LOCAL * 2
               j = 1 + p2 + PRC_NUM_Y_LOCAL
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_E, k)
            enddo
         enddo
      endif

      if( PRC_HAS_S ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1 + PRC_NUM_X_LOCAL
               j = 1 + p2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_S, k)
            enddo
         enddo
      endif

      if( PRC_HAS_N .AND. PRC_HAS_W ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1
               j = 1 + p2 + PRC_NUM_Y_LOCAL * 2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_NW, k)
            enddo
         enddo
      endif

      if( PRC_HAS_N .AND. PRC_HAS_E ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1 + PRC_NUM_X_LOCAL * 2
               j = 1 + p2 + PRC_NUM_Y_LOCAL * 2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_NE, k)
            enddo
         enddo
      endif

      if( PRC_HAS_S .AND. PRC_HAS_W ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1
               j = 1 + p2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_SW, k)
            enddo
         enddo
      endif

      if( PRC_HAS_S .AND. PRC_HAS_E ) then
         do p2 = 0, PRC_NUM_Y_LOCAL - 1
            do p1 = 0, PRC_NUM_X_LOCAL - 1
               i = 1 + p1 + PRC_NUM_X_LOCAL * 2
               j = 1 + p2
               k = 1 + p1 + p2 * PRC_NUM_X_LOCAL
               PRC_neighbors(i,j) = PRC_next_zall(PRC_SE, k)
            enddo
         enddo
      endif

      call MPI_comm_rank(PRC_LOCAL_COMM_Z,rank,ierr)

      rankx = mod(rank,PRC_NUM_X_LOCAL)
      i = PRC_NUM_X_LOCAL + 1 + rankx
      j = PRC_NUM_Y_LOCAL + 1 + (rank-rankx) / PRC_NUM_X_LOCAL

      PRC_next_2Dtopology(PRC_W)  = PRC_neighbors(i-1,j  )
      PRC_next_2Dtopology(PRC_N)  = PRC_neighbors(i,  j+1)
      PRC_next_2Dtopology(PRC_E)  = PRC_neighbors(i+1,j  )
      PRC_next_2Dtopology(PRC_S)  = PRC_neighbors(i,  j-1)
      PRC_next_2Dtopology(PRC_NW) = PRC_neighbors(i-1,j+1)
      PRC_next_2Dtopology(PRC_NE) = PRC_neighbors(i+1,j+1)
      PRC_next_2Dtopology(PRC_SW) = PRC_neighbors(i-1,j-1)
      PRC_next_2Dtopology(PRC_SE) = PRC_neighbors(i+1,j-1)

      PRC_HAS_W_2Dtopology = .false.
      PRC_HAS_N_2Dtopology = .false.
      PRC_HAS_E_2Dtopology = .false.
      PRC_HAS_S_2Dtopology = .false.
      if( PRC_next_2Dtopology(PRC_W) /= -1 ) then
         PRC_HAS_W_2Dtopology = .true.
      endif
      if( PRC_next_2Dtopology(PRC_N) /= -1 ) then
         PRC_HAS_N_2Dtopology = .true.
      endif
      if( PRC_next_2Dtopology(PRC_E) /= -1 ) then
         PRC_HAS_E_2Dtopology = .true.
      endif
      if( PRC_next_2Dtopology(PRC_S) /= -1 ) then
         PRC_HAS_S_2Dtopology = .true.
      endif

      deallocate( PRC_next_zall )
      deallocate( PRC_ranks )
      deallocate( PRC_neighbors )

   end subroutine PRC_CARTESC_2Dtopology_setup

end module scale_prc_cartesC
