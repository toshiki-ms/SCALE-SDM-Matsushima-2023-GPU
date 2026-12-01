!-------------------------------------------------------------------------------
!> module USER
!!
!! @par Description
!!          User defined module
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module mod_user
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_atmos_grid_cartesC_index
  use scale_tracer
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: USER_tracer_setup
  public :: USER_setup
  public :: USER_finalize
  public :: USER_mkinit
  public :: USER_calc_tendency
  public :: USER_update

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  logical, private :: USER_do = .true. !< do user step?

  real(RP), private :: FLUX_CX         =  5000.0_RP
  real(RP), private :: FLUX_CY         =  5000.0_RP
  real(RP), private :: FORCING_SWITCH  =  3600.0_RP
  real(RP), private :: U_star          =    0.28_RP
  real(RP), private :: U_min           =  1.0E-2_RP
  real(RP), private :: Cm_max          =   784.0_RP
  real(RP), private :: Sigma           =  1700.0_RP
  real(RP), private :: H_dis           =   200.0_RP
  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Tracer setup
  subroutine USER_tracer_setup
    implicit none
    !---------------------------------------------------------------------------

    return
  end subroutine USER_tracer_setup

  !-----------------------------------------------------------------------------
  !> Setup before setup of other components
  subroutine USER_setup
    use scale_prc, only: &
       PRC_abort
    implicit none

    namelist / PARAM_USER / &
       USER_do

    integer :: ierr
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("USER_setup",*) 'Setup'

    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_USER,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("USER_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("USER_setup",*) 'Not appropriate names in namelist PARAM_USER. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_USER)

    return
  end subroutine USER_setup

  !-----------------------------------------------------------------------------
  !> Finalization
  subroutine USER_finalize
    implicit none
    !---------------------------------------------------------------------------

    return
  end subroutine USER_finalize

  !-----------------------------------------------------------------------------
  !> Make initial state
  subroutine USER_mkinit
    implicit none
    !---------------------------------------------------------------------------

    return
  end subroutine USER_mkinit

  !-----------------------------------------------------------------------------
  !> Calculate tendency
  !! Surface fluxes of the SCMS case added to the physics tendencies. The horizontal shape of the
  !! fluxes (del) and the vertical distribution (DZ) depend only on the grid and are computed once.
  !! All arrays are on the device in the GPU (OpenACC) build: one kernel per call on the default queue.
  subroutine USER_calc_tendency
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_HAS_D, &
       PRC_LOCAL_COMM_Z, &
       PRC_NUM_Z
    use scale_comm_cartesC, only: &
       COMM_datatype
    use scale_atmos_hydrometeor, only: &
       I_QV
    use scale_atmos_grid_cartesC, only: &
       RCDZ => ATMOS_GRID_CARTESC_RCDZ, &
       FZ   => ATMOS_GRID_CARTESC_FZ,   &
       CX   => ATMOS_GRID_CARTESC_CX,   &
       CY   => ATMOS_GRID_CARTESC_CY
    use mod_admin_time, only: &
       do_phy_sf => TIME_DOATMOS_PHY_SF
    use mod_atmos_vars, only: &
       DENS => DENS_av,    &
       MOMX => MOMX_av,    &
       MOMY => MOMY_av,    &
       RHOT => RHOT_av,    &
       DENS_tp, &
       MOMX_tp, &
       MOMY_tp, &
       RHOT_tp, &
       RHOQ_tp
    use scale_time, only: &
       NOWSEC => TIME_NOWSEC
    implicit none

    real(RP), allocatable, save :: DEL(:,:) ! horizontal shape of the localized flux
    real(RP), allocatable, save :: DZ(:)    ! vertical distribution of the flux [1/m]

    real(RP) :: time
    real(RP) :: sigma2
    real(RP) :: Uabs, Cm
    real(RP) :: rad2
    real(RP) :: SFLX_VELX, SFLX_VELY, SFLX_POTT, SFLX_QV
    logical  :: localized

    integer :: k, i, j
    !---------------------------------------------------------------------------

    if( USER_do ) then
       LOG_INFO("USER_calc_tendency",*) 'Atmos physics  step: Surface flux'

#ifdef _OPENACC
       if ( PRC_NUM_Z > 1 ) then
          LOG_ERROR("USER_calc_tendency",*) 'vertical decomposition is not supported in the GPU version'
          call PRC_abort
       endif
#endif

       if ( .not. allocated(DEL) ) then
          sigma2 = sigma**2
          allocate( DEL(IA,JA), DZ(KA) )
          DEL(:,:) = 0.0_RP
          DZ(:) = 0.0_RP
          do j = JS, JE
             do i = IS, IE
                rad2 = (CX(i)-FLUX_CX)**2+(CY(j)-FLUX_CY)**2
                DEL(i,j) = exp(-rad2/sigma2)
             enddo
          enddo
          do k=KS,KE
             DZ(k)= ( exp(-FZ(k-1)/H_dis) - exp(-FZ(k)/H_dis) ) * RCDZ(k)
          enddo
          !$acc enter data copyin(DEL, DZ)
       endif

       if ( do_phy_sf ) then

          time = NOWSEC
          localized = time > FORCING_SWITCH

          if ( PRC_NUM_Z > 1 ) then
             call calc_tendency_zdecomp
             return
          endif

          !$omp parallel do private(i,j,k,Uabs,Cm,SFLX_VELX,SFLX_VELY,SFLX_POTT,SFLX_QV) OMP_SCHEDULE_ collapse(2)
          !$acc parallel loop collapse(2) async default(present) &
          !$acc private(Uabs,Cm,SFLX_VELX,SFLX_VELY,SFLX_POTT,SFLX_QV)
          do j = JS, JE
             do i = IS, IE
                if ( localized ) then
                   SFLX_POTT = 3.0E-1_RP * DEL(i,j)
                   SFLX_QV   = 1.2E-4_RP * DEL(i,j)
                else
                   SFLX_POTT = 1.0E-1_RP
                   SFLX_QV   = 0.4E-4_RP
                endif

                ! at (u, y, layer)
                Uabs = sqrt( &
                   + ( 2.0_RP *   MOMX(KS,i,j) )**2 &
                   + ( 0.5_RP * ( MOMY(KS,i,j-1) + MOMY(KS,i,j) + MOMY(KS,i+1,j-1) + MOMY(KS,i+1,j) ) )**2 &
                   ) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )
                Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
                SFLX_VELX = - 2 * Cm * Uabs * MOMX(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )

                ! at (x, v, layer)
                Uabs = sqrt( &
                   + ( 0.5_RP * ( MOMX(KS,i-1,j) + MOMX(KS,i,j) + MOMX(KS,i-1,j+1) + MOMX(KS,i,j+1) ) )**2 &
                   + ( 2.0_RP *   MOMY(KS,i,j) )**2 &
                   ) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )
                Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
                SFLX_VELY = - 2 * Cm * Uabs *MOMY(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )

                !$acc loop seq
                do k = KS, KE
                   RHOT_tp(k,i,j) = RHOT_tp(k,i,j) + ( DENS(k,i,j)*SFLX_POTT + SFLX_QV*RHOT(k,i,j) )*DZ(k)
                   DENS_tp(k,i,j) = DENS_tp(k,i,j) + DENS(k,i,j)*SFLX_QV * DZ(k)
                   MOMX_tp(k,i,j) = MOMX_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i+1,j) )*SFLX_VELX*DZ(k)
                   MOMY_tp(k,i,j) = MOMY_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i,j+1) )*SFLX_VELY*DZ(k)
                   RHOQ_tp(k,i,j,I_QV) = RHOQ_tp(k,i,j,I_QV) + DENS(k,i,j)*SFLX_QV*DZ(k)
                enddo

             enddo
          enddo

       endif
    endif

    return

  contains

    !> With vertical domain decomposition (CPU version): the velocity fluxes of the lowest layer are
    !! computed by the lowest process and broadcast to the processes above, as in the original code
    subroutine calc_tendency_zdecomp
      real(RP) :: SFLX_VELX_2D(IA,JA)
      real(RP) :: SFLX_VELY_2D(IA,JA)
      real(RP) :: Uabs, Cm, SFLX_POTT, SFLX_QV
      integer  :: k, i, j
      integer  :: ierr

      if ( .not. PRC_HAS_D ) then
         !$omp parallel do private(i,j,Uabs,Cm) OMP_SCHEDULE_ collapse(2)
         do j = JS, JE
            do i = IS, IE
               ! at (u, y, layer)
               Uabs = sqrt( &
                  + ( 2.0_RP *   MOMX(KS,i,j) )**2 &
                  + ( 0.5_RP * ( MOMY(KS,i,j-1) + MOMY(KS,i,j) + MOMY(KS,i+1,j-1) + MOMY(KS,i+1,j) ) )**2 &
                  ) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )
               Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
               SFLX_VELX_2D(i,j) = - 2 * Cm * Uabs * MOMX(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )

               ! at (x, v, layer)
               Uabs = sqrt( &
                  + ( 0.5_RP * ( MOMX(KS,i-1,j) + MOMX(KS,i,j) + MOMX(KS,i-1,j+1) + MOMX(KS,i,j+1) ) )**2 &
                  + ( 2.0_RP *   MOMY(KS,i,j) )**2 &
                  ) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )
               Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
               SFLX_VELY_2D(i,j) = - 2 * Cm * Uabs *MOMY(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )
            enddo
         enddo
      endif
      call MPI_Bcast(SFLX_VELX_2D, IA*JA, COMM_datatype, 0, PRC_LOCAL_COMM_Z, ierr)
      call MPI_Bcast(SFLX_VELY_2D, IA*JA, COMM_datatype, 0, PRC_LOCAL_COMM_Z, ierr)

      !$omp parallel do private(i,j,k,SFLX_POTT,SFLX_QV) OMP_SCHEDULE_ collapse(2)
      do j = JS, JE
         do i = IS, IE
            if ( localized ) then
               SFLX_POTT = 3.0E-1_RP * DEL(i,j)
               SFLX_QV   = 1.2E-4_RP * DEL(i,j)
            else
               SFLX_POTT = 1.0E-1_RP
               SFLX_QV   = 0.4E-4_RP
            endif
            do k = KS, KE
               RHOT_tp(k,i,j) = RHOT_tp(k,i,j) + ( DENS(k,i,j)*SFLX_POTT + SFLX_QV*RHOT(k,i,j) )*DZ(k)
               DENS_tp(k,i,j) = DENS_tp(k,i,j) + DENS(k,i,j)*SFLX_QV * DZ(k)
               MOMX_tp(k,i,j) = MOMX_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i+1,j) )*SFLX_VELX_2D(i,j)*DZ(k)
               MOMY_tp(k,i,j) = MOMY_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i,j+1) )*SFLX_VELY_2D(i,j)*DZ(k)
               RHOQ_tp(k,i,j,I_QV) = RHOQ_tp(k,i,j,I_QV) + DENS(k,i,j)*SFLX_QV*DZ(k)
            enddo
         enddo
      enddo

      return
    end subroutine calc_tendency_zdecomp

  end subroutine USER_calc_tendency

  !-----------------------------------------------------------------------------
  !> User step
  subroutine USER_update
    implicit none
    !---------------------------------------------------------------------------

    return
  end subroutine USER_update

end module mod_user
