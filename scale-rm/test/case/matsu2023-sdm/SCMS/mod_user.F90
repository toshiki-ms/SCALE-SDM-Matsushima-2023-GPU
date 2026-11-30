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
  subroutine USER_calc_tendency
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
    use scale_file_history, only: &
       FILE_HISTORY_in
    use mod_admin_time, only: &
       do_phy_sf => TIME_DOATMOS_PHY_SF
    use mod_atmos_vars, only: &
       DENS => DENS_av,    &
       !MOMZ => MOMZ_av,    &
       MOMX => MOMX_av,    &
       MOMY => MOMY_av,    &
       RHOT => RHOT_av,    &
       QTRC => QTRC_av,    &
       QV,      &
       DENS_tp, &
       !MOMZ_tp, &
       MOMX_tp, &
       MOMY_tp, &
       RHOT_tp, &
       RHOQ_tp
    use scale_time, only: &
       NOWSEC => TIME_NOWSEC, &
       DTSEC  => TIME_DTSEC
    implicit none

    real(RP) :: time
    real(RP) :: sigma2
    real(RP) :: Uabs, Cm
    real(RP) :: rad2,del

    real(RP) :: SFLX_VELX(IA,JA)
    real(RP) :: SFLX_VELY(IA,JA)
    real(RP) :: SFLX_POTT(IA,JA)
    real(RP) :: SFLX_QV  (IA,JA)
    real(RP) :: DZ(KA)

    logical :: BND_D
    integer :: k, i, j, n
    integer :: ierr
    !---------------------------------------------------------------------------

    if( USER_do ) then
       LOG_INFO("USER_calc_tendency",*) 'Atmos physics  step: Surface flux'

       BND_D = .NOT. PRC_HAS_D

       if ( do_phy_sf ) then

          time = NOWSEC
          sigma2 = sigma**2

          do k=KS,KE
             DZ(k)= ( exp(-FZ(k-1)/H_dis) - exp(-FZ(k)/H_dis) ) * RCDZ(k)
          enddo

          if(time.gt. FORCING_SWITCH) then

             do j = JS, JE
                do i = IS, IE
                   rad2=(CX(i)-FLUX_CX)**2+(CY(j)-FLUX_CY)**2
                   del=exp(-rad2/sigma2)
                   ! flux
                   SFLX_POTT(i,j) = 3.0E-1_RP * del
                   SFLX_QV  (i,j) = 1.2E-4_RP * del
                enddo
             enddo

          else

             do j = JS, JE
                do i = IS, IE
                   rad2=(CX(i)-FLUX_CX)**2+(CY(j)-FLUX_CY)**2
                   del=exp(-rad2/sigma2)
                   ! flux
                   SFLX_POTT(i,j) = 1.0E-1_RP
                   SFLX_QV  (i,j) = 0.4E-4_RP
                enddo
             enddo

          endif

          if( BND_D ) then

          !$omp parallel do private(i,j,Uabs,Cm) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = IS, IE
                ! at (u, y, layer)
                Uabs = sqrt( &
                   + ( 2.0_RP *   MOMX(KS,i,j) )**2 &
                   + ( 0.5_RP * ( MOMY(KS,i,j-1) + MOMY(KS,i,j) + MOMY(KS,i+1,j-1) + MOMY(KS,i+1,j) ) )**2 &
                   ) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )
                Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
                SFLX_VELX(i,j) = - 2 * Cm * Uabs * MOMX(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i+1,j) )

                ! at (x, v, layer)
                Uabs = sqrt( &
                   + ( 0.5_RP * ( MOMX(KS,i-1,j) + MOMX(KS,i,j) + MOMX(KS,i-1,j+1) + MOMX(KS,i,j+1) ) )**2 &
                   + ( 2.0_RP *   MOMY(KS,i,j) )**2 &
                   ) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )
                Cm = min( U_star**2 / max(Uabs, U_min)**2, Cm_max )
                SFLX_VELY(i,j) = - 2 * Cm * Uabs *MOMY(KS,i,j) / ( DENS(KS,i,j) + DENS(KS,i,j+1) )
             enddo
          enddo

          endif

          if( PRC_NUM_Z > 1 ) then
             call MPI_Bcast(SFLX_VELX, IA*JA, COMM_datatype, 0, PRC_LOCAL_COMM_Z, ierr)
             call MPI_Bcast(SFLX_VELY, IA*JA, COMM_datatype, 0, PRC_LOCAL_COMM_Z, ierr)
          endif

          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JS, JE
             do i = IS, IE
                do k = KS, KE
                   RHOT_tp(k,i,j) = RHOT_tp(k,i,j) + ( DENS(k,i,j)*SFLX_POTT(i,j) + SFLX_QV(i,j)*RHOT(k,i,j) )*DZ(k)
                   DENS_tp(k,i,j) = DENS_tp(k,i,j) + DENS(k,i,j)*SFLX_QV(i,j) * DZ(k)
                   MOMX_tp(k,i,j) = MOMX_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i+1,j) )*SFLX_VELX(i,j)*DZ(k)
                   MOMY_tp(k,i,j) = MOMY_tp(k,i,j) + 0.5_RP*( DENS(k,i,j) + DENS(k,i,j+1) )*SFLX_VELY(i,j)*DZ(k)
                   RHOQ_tp(k,i,j,I_QV) = RHOQ_tp(k,i,j,I_QV) + DENS(k,i,j)*SFLX_QV(i,j)*DZ(k)
                enddo

             enddo
          enddo

       endif
    endif

    return
  end subroutine USER_calc_tendency

  !-----------------------------------------------------------------------------
  !> User step
  subroutine USER_update
    implicit none
    !---------------------------------------------------------------------------

    return
  end subroutine USER_update

end module mod_user
