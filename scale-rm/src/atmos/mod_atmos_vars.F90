!-------------------------------------------------------------------------------
!> module ATMOSPHERIC Variables
!!
!! @par Description
!!          Container for atmospheric variables
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
#include "scalelib.h"
module mod_atmos_vars
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_io
  use scale_prof
  use scale_debug
  use scale_atmos_grid_cartesC_index
#ifdef _OPENACC
  use openacc, only: &
     acc_is_present
#endif
  use scale_index
  use scale_tracer
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  !
  !++ Public procedure
  !
  public :: ATMOS_vars_setup
  public :: ATMOS_vars_fillhalo
  public :: ATMOS_vars_restart_read
  public :: ATMOS_vars_restart_write
  public :: ATMOS_vars_restart_check
  public :: ATMOS_vars_history_setpres
  public :: ATMOS_vars_history
  public :: ATMOS_vars_check
  public :: ATMOS_vars_calc_diagnostics
  public :: ATMOS_vars_get_diagnostic
  public :: ATMOS_vars_monitor
  public :: ATMOS_vars_finalize
  public :: ATMOS_vars_host_sync

  public :: ATMOS_vars_restart_create
  public :: ATMOS_vars_restart_open
  public :: ATMOS_vars_restart_def_var
  public :: ATMOS_vars_restart_enddef
  public :: ATMOS_vars_restart_close

  interface ATMOS_vars_get_diagnostic
     procedure ATMOS_vars_get_diagnostic_3D
     procedure ATMOS_vars_get_diagnostic_2D
     procedure ATMOS_vars_get_diagnostic_1D
  end interface ATMOS_vars_get_diagnostic

  !-----------------------------------------------------------------------------
  !
  !++ Public parameters & variables
  !
  logical,                public :: ATMOS_RESTART_OUTPUT                = .false.         !< Output restart file?

  character(len=H_LONG),  public :: ATMOS_RESTART_IN_BASENAME           = ''              !< Basename of the input  file
  logical,                public :: ATMOS_RESTART_IN_AGGREGATE                            !< Switch to use aggregate file
  logical,                public :: ATMOS_RESTART_IN_POSTFIX_TIMELABEL  = .false.         !< Add timelabel to the basename of input  file?
  character(len=H_LONG),  public :: ATMOS_RESTART_OUT_BASENAME          = ''              !< Basename of the output file
  logical,                public :: ATMOS_RESTART_OUT_AGGREGATE                           !< Switch to use aggregate file
  logical,                public :: ATMOS_RESTART_OUT_POSTFIX_TIMELABEL = .true.          !< Add timelabel to the basename of output file?
  character(len=H_MID),   public :: ATMOS_RESTART_OUT_TITLE             = 'ATMOS restart' !< Title    of the output file
  character(len=H_SHORT), public :: ATMOS_RESTART_OUT_DTYPE             = 'DEFAULT'       !< REAL4 or REAL8

  logical,                public :: ATMOS_RESTART_CHECK                 = .false.         !< Check value consistency?
  character(len=H_LONG),  public :: ATMOS_RESTART_CHECK_BASENAME        = 'restart_check'
  real(RP),               public :: ATMOS_RESTART_CHECK_CRITERION       = 1.E-6_RP

  ! prognostic variables
  real(RP), public, target, allocatable :: DENS(:,:,:)   ! Density     [kg/m3]
  real(RP), public, target, allocatable :: MOMZ(:,:,:)   ! momentum z  [kg/m2/s]
  real(RP), public, target, allocatable :: MOMX(:,:,:)   ! momentum x  [kg/m2/s]
  real(RP), public, target, allocatable :: MOMY(:,:,:)   ! momentum y  [kg/m2/s]
  real(RP), public, target, allocatable :: RHOT(:,:,:)   ! DENS * POTT [K*kg/m3]
  real(RP), public, target, allocatable :: QTRC(:,:,:,:) ! ratio of mass of tracer to total mass[kg/kg]

  real(RP), public, target, allocatable :: DENS_avw(:,:,:)
  real(RP), public, target, allocatable :: MOMZ_avw(:,:,:)
  real(RP), public, target, allocatable :: MOMX_avw(:,:,:)
  real(RP), public, target, allocatable :: MOMY_avw(:,:,:)
  real(RP), public, target, allocatable :: RHOT_avw(:,:,:)
  real(RP), public, target, allocatable :: QTRC_avw(:,:,:,:)

  real(RP), public, pointer             :: DENS_av(:,:,:)
  real(RP), public, pointer             :: MOMZ_av(:,:,:)
  real(RP), public, pointer             :: MOMX_av(:,:,:)
  real(RP), public, pointer             :: MOMY_av(:,:,:)
  real(RP), public, pointer             :: RHOT_av(:,:,:)
  real(RP), public, pointer             :: QTRC_av(:,:,:,:)

  real(RP), public, pointer             :: QV(:,:,:)
  real(RP), public, pointer             :: QC(:,:,:)
  real(RP), public, pointer             :: QR(:,:,:)
  real(RP), public, pointer             :: QI(:,:,:)
  real(RP), public, pointer             :: QS(:,:,:)
  real(RP), public, pointer             :: QG(:,:,:)
  real(RP), public, pointer             :: QH(:,:,:)

  real(RP), public, target, allocatable :: Qe(:,:,:,:)  !> mass ratio of hydrometors [kg/kg]

  ! reference state
  real(RP), public, allocatable :: DENS_ref(:,:,:)
  real(RP), public, allocatable :: POTT_ref(:,:,:)
  real(RP), public, allocatable :: TEMP_ref(:,:,:)
  real(RP), public, allocatable :: PRES_ref(:,:,:)
  real(RP), public, allocatable :: QV_ref(:,:,:)

 ! tendency by physical processes
  real(RP), public, allocatable :: DENS_tp(:,:,:)
  real(RP), public, allocatable :: MOMZ_tp(:,:,:)
  real(RP), public, allocatable :: RHOU_tp(:,:,:)
  real(RP), public, allocatable :: RHOV_tp(:,:,:)
  real(RP), public, allocatable :: RHOT_tp(:,:,:)
  real(RP), public, allocatable :: RHOH_p (:,:,:)
  real(RP), public, allocatable :: RHOQ_tp(:,:,:,:)

  ! (obsolute)
  real(RP), public, allocatable :: MOMX_tp(:,:,:)
  real(RP), public, allocatable :: MOMY_tp(:,:,:)


  ! public diagnostic variables
  real(RP), public, allocatable, target :: W    (:,:,:) !> velocity w [m/s]
  real(RP), public, allocatable, target :: U    (:,:,:) !> velocity u [m/s]
  real(RP), public, allocatable, target :: V    (:,:,:) !> velocity v [m/s]

  real(RP), public, allocatable, target :: POTT (:,:,:) !> potential temperature [K]
  real(RP), public, allocatable, target :: TEMP (:,:,:) !> temperature           [K]
  real(RP), public, allocatable, target :: PRES (:,:,:) !> pressure              [Pa=J/m3]
  real(RP), public, allocatable, target :: EXNER(:,:,:) !> Exner function (t/pt) [1]
  real(RP), public, allocatable, target :: PHYD (:,:,:) !> hydrostatic pressure  [Pa=J/m3]
  real(RP), public, allocatable, target :: PHYDH(:,:,:) !> hydrostatic pressure  [Pa=J/m3], layer interface

  real(RP), public, allocatable, target :: Qdry (:,:,:) !> dry air                [1]
  real(RP), public, allocatable, target :: Rtot (:,:,:) !> specific gass constant [J/kg/K]
  real(RP), public, allocatable, target :: CVtot(:,:,:) !> specific heat          [J/kg/K]
  real(RP), public, allocatable, target :: CPtot(:,:,:) !> specific heat          [J/kg/K]

  real(RP), public, allocatable, target :: PREC     (:,:) !> total precipitation [kg/m2/s]
  real(RP), public, allocatable         :: PREC_ENGI(:,:) !> internal energy of precipitation [J/m2]
  !-----------------------------------------------------------------------------
  !
  !++ Private procedure
  !
  !-----------------------------------------------------------------------------
  !
  !++ Private parameters & variables
  !
  logical,  private :: ATMOS_VARS_CHECKRANGE    = .false.
#ifdef _OPENACC
  ! ATMOS_vars_check without force queues the checks on the GPU; ATMOS_vars_check( report=.true. )
  ! evaluates them later in the step, so that the CPU does not wait right after the dynamics
  logical,  private :: check_pending = .false.
  logical,  private :: check_range   = .false.
  logical,  private :: check_cfl     = .false.
  integer,  private :: check_bad     = 0

#ifdef SCALE_CUDA
  ! range check, statistics of W, U, V and maximum Courant number on the GPU (scale_statistics_cuda.cu)
  interface
     subroutine statistics_check_cuda( nstat, stat_addr, nrange, range_addr, lo, hi, cfl_addr, ncfl, &
                                       KA, IA, KS, KE, IS, IE, JS, JE, stream ) bind(C)
       use iso_c_binding, only: c_int, c_double, c_intptr_t, c_long_long
       integer(c_int),      value      :: nstat, nrange, KA, IA, KS, KE, IS, IE, JS, JE
       integer(c_intptr_t), intent(in) :: stat_addr(*), range_addr(*)
       real(c_double),      intent(in) :: lo(*), hi(*)
       integer(c_intptr_t), value      :: cfl_addr
       integer(c_long_long), value     :: ncfl
       integer(c_intptr_t), value      :: stream
     end subroutine statistics_check_cuda
     subroutine statistics_check_get( out ) bind(C)
       use iso_c_binding, only: c_double
       real(c_double) :: out(*)
     end subroutine statistics_check_get
  end interface
#endif
#endif
  real(RP), private :: ATMOS_VARS_CHECKCFL_SOFT = 1.0_RP  !> if Courant number exceeds this value, put the warning message
  real(RP), private :: ATMOS_VARS_CHECKCFL_HARD = 2.0_RP  !> if Courant number exceeds this value, put the error message and stop

  type Vinfo
     character(len=H_SHORT) :: NAME
     character(len=H_MID)   :: DESC
     character(len=H_SHORT) :: UNIT
     integer                :: ndims
     character(len=H_SHORT) :: dim_type
     character(len=H_MID)   :: STDNAME
  end type Vinfo

  ! prognostic variables
  integer,     private, parameter   :: PV_nmax = 5
  type(Vinfo), private              :: PV_info(PV_nmax)
  integer,     private, allocatable :: PV_ID(:)

  data PV_info / &
       Vinfo( 'DENS', 'density',     'kg/m3',   3, 'ZXY',  'air_density' ), &
       Vinfo( 'MOMZ', 'momentum z',  'kg/m2/s', 3, 'ZHXY', 'upward_mass_flux_of_air' ), &
       Vinfo( 'MOMX', 'momentum x',  'kg/m2/s', 3, 'ZXHY', 'eastward_mass_flux_of_air' ), &
       Vinfo( 'MOMY', 'momentum y',  'kg/m2/s', 3, 'ZXYH', 'northward_mass_flux_of_air' ), &
       Vinfo( 'RHOT', 'rho * theta', 'kg/m3*K', 3, 'ZXY',  '' ) /


  ! private diagnostic variables
  real(RP), allocatable, target :: LHV  (:,:,:) !> latent heat for vaporization [J/kg]
  real(RP), allocatable, target :: LHS  (:,:,:) !> latent heat for sublimation  [J/kg]
  real(RP), allocatable, target :: LHF  (:,:,:) !> latent heat for fusion       [J/kg]

  real(RP), allocatable, target :: POTV (:,:,:) !> virtual pot. temp.      [K]
  real(RP), allocatable, target :: TEML (:,:,:) !> liquid water temp.      [K]
  real(RP), allocatable, target :: POTL (:,:,:) !> liquid water pot. temp. [K]
  real(RP), allocatable, target :: POTE (:,:,:) !> equivalent pot. temp.   [K]

  real(RP), allocatable, target :: QTOT (:,:,:) !> total water content  [1]
  real(RP), allocatable, target :: QHYD (:,:,:) !> total hydrometeornt  [1]
  real(RP), allocatable, target :: QLIQ (:,:,:) !> liquid water content [1]
  real(RP), allocatable, target :: QICE (:,:,:) !> ice water content    [1]

  real(RP), allocatable, target :: LWP  (:,:)   !> liquid water path  [g/m2]
  real(RP), allocatable, target :: IWP  (:,:)   !> ice    water path  [g/m2]
  real(RP), allocatable, target :: PW   (:,:)   !> precipitable water [g/m2]

  real(RP), allocatable, target :: RAIN (:,:)   !> surface rain rate CP+MP [kg/m2/s]
  real(RP), allocatable, target :: SNOW (:,:)   !> surface snow rate CP+MP [kg/m2/s]

  real(RP), allocatable, target :: QSAT (:,:,:) !> saturation specific humidity        [1]
  real(RP), allocatable, target :: RHA  (:,:,:) !> relative humidity (liquid+ice)      [%]
  real(RP), allocatable, target :: RHL  (:,:,:) !> relative humidity against to liquid [%]
  real(RP), allocatable, target :: RHI  (:,:,:) !> relative humidity against to ice    [%]

  real(RP), allocatable, target :: VOR  (:,:,:) !> vertical vorticity    [1/s]
  real(RP), allocatable, target :: DIV  (:,:,:) !> divergence            [1/s]
  real(RP), allocatable, target :: HDIV (:,:,:) !> horizontal divergence [1/s]
  real(RP), allocatable, target :: Uabs (:,:,:) !> absolute velocity     [m/s]

  real(RP), allocatable, target :: N2   (:,:,:) !> squared Brunt-Vaisala frequency [/s2]
  real(RP), allocatable, target :: PBLH (:,:)   !> PBL height [m]

  real(RP), allocatable, target :: MSE  (:,:,:) !> moist static energy [m2/s2]
  real(RP), allocatable, target :: TDEW (:,:,:) !> dew point [K]

  real(RP), allocatable, target :: CAPE (:,:)   !> CAPE       [m2/s2]
  real(RP), allocatable, target :: CIN  (:,:)   !> CIN        [m2/s2]
  real(RP), allocatable, target :: LCL  (:,:)   !> LCL height [m]
  real(RP), allocatable, target :: LFC  (:,:)   !> LFC height [m]
  real(RP), allocatable, target :: LNB  (:,:)   !> LNB height [m]

  real(RP), allocatable, target :: ENGT (:,:,:) !> total     energy [J/m3]
  real(RP), allocatable, target :: ENGP (:,:,:) !> potential energy [J/m3]
  real(RP), allocatable, target :: ENGK (:,:,:) !> kinetic   energy [J/m3]
  real(RP), allocatable, target :: ENGI (:,:,:) !> internal  energy [J/m3]

  real(RP), allocatable, target :: DENS_MEAN(:)     !> horiz. mean of density         [kg/m3]
  real(RP), allocatable, target :: W_MEAN   (:)     !> horiz. mean of w               [m/s]
  real(RP), allocatable, target :: U_MEAN   (:)     !> horiz. mean of u               [m/s]
  real(RP), allocatable, target :: V_MEAN   (:)     !> horiz. mean of v               [m/s]
  real(RP), allocatable, target :: PT_MEAN  (:)     !> horiz. mean of pot.            [K]
  real(RP), allocatable, target :: T_MEAN   (:)     !> horiz. mean of t               [K]
  real(RP), allocatable, target :: QV_MEAN  (:)     !> horiz. mean of QV
  real(RP), allocatable, target :: QHYD_MEAN(:)     !> horiz. mean of QHYD
  real(RP), allocatable, target :: QLIQ_MEAN(:)     !> horiz. mean of QLIQ
  real(RP), allocatable, target :: QICE_MEAN(:)     !> horiz. mean of QICE

  real(RP), allocatable, target :: DENS_PRIM(:,:,:) !> horiz. deviation of density    [kg/m3]
  real(RP), allocatable, target :: W_PRIM   (:,:,:) !> horiz. deviation of w          [m/s]
  real(RP), allocatable, target :: U_PRIM   (:,:,:) !> horiz. deviation of u          [m/s]
  real(RP), allocatable, target :: V_PRIM   (:,:,:) !> horiz. deviation of v          [m/s]
  real(RP), allocatable, target :: PT_PRIM  (:,:,:) !> horiz. deviation of pot. temp. [K]
  real(RP), allocatable, target :: W_PRIM2  (:,:,:) !> variance of w                  [m2/s2]
  real(RP), allocatable, target :: PT_W_PRIM(:,:,:) !> resolved scale heat flux       [W/s]
  real(RP), allocatable, target :: W_PRIM3  (:,:,:) !> skewness of w                  [m3/s3]
  real(RP), allocatable, target :: TKE_RS   (:,:,:) !> resolved scale TKE             [m2/s2]

  real(RP), allocatable, target :: VELZ     (:,:,:) !> velocity w at the half level           [m/s]
  real(RP), allocatable, target :: VELX     (:,:,:) !> velocity u at the half level           [m/s]
  real(RP), allocatable, target :: VELY     (:,:,:) !> velocity v at the half level           [m/s]
  real(RP), allocatable, target :: Umet     (:,:,:) !> velocity in the londitudinal direction [m/s]
  real(RP), allocatable, target :: Vmet     (:,:,:) !> velocity in the latitudinal direction  [m/s]

  ! id of diagnostic variables
  !! public
  integer,     private, parameter :: I_W         =  1
  integer,     private, parameter :: I_U         =  2
  integer,     private, parameter :: I_V         =  3
  integer,     private, parameter :: I_POTT      =  4
  integer,     private, parameter :: I_TEMP      =  5
  integer,     private, parameter :: I_PRES      =  6
  integer,     private, parameter :: I_EXNER     =  7
  integer,     private, parameter :: I_PHYD      =  8
  integer,     private, parameter :: I_QDRY      =  9
  integer,     private, parameter :: I_RTOT      = 10
  integer,     private, parameter :: I_CVTOT     = 11
  integer,     private, parameter :: I_CPTOT     = 12
  !! private
  integer,     private, parameter :: I_LHV       = 13
  integer,     private, parameter :: I_LHS       = 14
  integer,     private, parameter :: I_LHF       = 15
  integer,     private, parameter :: I_POTV      = 16
  integer,     private, parameter :: I_TEML      = 17
  integer,     private, parameter :: I_POTL      = 18
  integer,     private, parameter :: I_POTE      = 19
  integer,     private, parameter :: I_QTOT      = 20
  integer,     private, parameter :: I_QHYD      = 21
  integer,     private, parameter :: I_QLIQ      = 22
  integer,     private, parameter :: I_QICE      = 23
  integer,     private, parameter :: I_LWP       = 24
  integer,     private, parameter :: I_IWP       = 25
  integer,     private, parameter :: I_PW        = 26
  integer,     private, parameter :: I_PREC      = 27
  integer,     private, parameter :: I_RAIN      = 28
  integer,     private, parameter :: I_SNOW      = 29
  integer,     private, parameter :: I_QSAT      = 30
  integer,     private, parameter :: I_RHA       = 31
  integer,     private, parameter :: I_RHL       = 32
  integer,     private, parameter :: I_RHI       = 33
  integer,     private, parameter :: I_VOR       = 34
  integer,     private, parameter :: I_DIV       = 35
  integer,     private, parameter :: I_HDIV      = 36
  integer,     private, parameter :: I_Uabs      = 37
  integer,     private, parameter :: I_N2        = 38
  integer,     private, parameter :: I_PBLH      = 39
  integer,     private, parameter :: I_MSE       = 40
  integer,     private, parameter :: I_TDEW      = 41
  integer,     private, parameter :: I_CAPE      = 42
  integer,     private, parameter :: I_CIN       = 43
  integer,     private, parameter :: I_LCL       = 44
  integer,     private, parameter :: I_LFC       = 45
  integer,     private, parameter :: I_LNB       = 46
  integer,     private, parameter :: I_ENGT      = 47
  integer,     private, parameter :: I_ENGP      = 48
  integer,     private, parameter :: I_ENGK      = 49
  integer,     private, parameter :: I_ENGI      = 50
  integer,     private, parameter :: I_DENS_MEAN = 51
  integer,     private, parameter :: I_W_MEAN    = 52
  integer,     private, parameter :: I_U_MEAN    = 53
  integer,     private, parameter :: I_V_MEAN    = 54
  integer,     private, parameter :: I_PT_MEAN   = 55
  integer,     private, parameter :: I_T_MEAN    = 56
  integer,     private, parameter :: I_QV_MEAN   = 57
  integer,     private, parameter :: I_QHYD_MEAN = 58
  integer,     private, parameter :: I_QLIQ_MEAN = 59
  integer,     private, parameter :: I_QICE_MEAN = 60
  integer,     private, parameter :: I_DENS_PRIM = 61
  integer,     private, parameter :: I_W_PRIM    = 62
  integer,     private, parameter :: I_U_PRIM    = 63
  integer,     private, parameter :: I_V_PRIM    = 64
  integer,     private, parameter :: I_PT_PRIM   = 65
  integer,     private, parameter :: I_W_PRIM2   = 66
  integer,     private, parameter :: I_PT_W_PRIM = 67
  integer,     private, parameter :: I_W_PRIM3   = 68
  integer,     private, parameter :: I_TKE_RS    = 69
  integer,     private, parameter :: I_VELZ      = 70
  integer,     private, parameter :: I_VELX      = 71
  integer,     private, parameter :: I_VELY      = 72
  integer,     private, parameter :: I_UMET      = 73
  integer,     private, parameter :: I_VMET      = 74

  integer,     private, parameter :: DV_nmax     = 74
  type(Vinfo), private            :: DV_info(DV_nmax)
  logical,     private            :: DV_calculated(DV_nmax)

  data DV_info / &
       Vinfo( 'W',         'velocity w',                      'm/s',     3, 'ZXY', 'upward_air_velocity' ), &
       Vinfo( 'U',         'velocity u',                      'm/s',     3, 'ZXY', 'x_wind' ), &
       Vinfo( 'V',         'velocity v',                      'm/s',     3, 'ZXY', 'y_wind' ), &
       Vinfo( 'PT',        'potential temp.',                 'K',       3, 'ZXY', 'air_potential_temperature' ), &
       Vinfo( 'T',         'temperature',                     'K',       3, 'ZXY', 'air_temperature' ), &
       Vinfo( 'PRES',      'pressure',                        'Pa',      3, 'ZXY', 'air_pressure' ), &
       Vinfo( 'EXNER',     'Exner function',                  '1',       3, 'ZXY', 'dimensionless_exner_function' ), &
       Vinfo( 'PHYD',      'hydrostatic pressure',            'Pa',      3, 'ZXY', '' ), &
       Vinfo( 'QDRY',      'dry air',                         'kg/kg',   3, 'ZXY', '' ), &
       Vinfo( 'RTOT',      'Total gas constant',              'J/kg/K',  3, 'ZXY', '' ), &
       Vinfo( 'CVTOT',     'Total heat capacity',             'J/kg/K',  3, 'ZXY', '' ), &
       Vinfo( 'CPTOT',     'Total heat capacity',             'J/kg/K',  3, 'ZXY', '' ), &
       Vinfo( 'LHV',       'latent heat for vaporization',    'J/kg',    3, 'ZXY', '' ), &
       Vinfo( 'LHS',       'latent heat for sublimation',     'J/kg',    3, 'ZXY', '' ), &
       Vinfo( 'LHF',       'latent heat for fusion',          'J/kg',    3, 'ZXY', '' ), &
       Vinfo( 'POTV',      'virtual potential temp.',         'K',       3, 'ZXY', '' ), &
       Vinfo( 'TEML',      'liquid water temperature',        'K',       3, 'ZXY', '' ), &
       Vinfo( 'POTL',      'liquid water potential temp.',    'K',       3, 'ZXY', '' ), &
       Vinfo( 'POTE',      'equivalent potential temp.',      'K',       3, 'ZXY', 'pseudo_equivalent_potential_temperature'  ), &
       Vinfo( 'QTOT',      'total water',                     'kg/kg',   3, 'ZXY', 'mass_fraction_of_water_in_air' ), &
       Vinfo( 'QHYD',      'total hydrometeors',              'kg/kg',   3, 'ZXY', 'mass_fraction_of_cloud_condensed_water_in_air' ), &
       Vinfo( 'QLIQ',      'total liquid water',              'kg/kg',   3, 'ZXY', '' ), &
       Vinfo( 'QICE',      'total ice water',                 'kg/kg',   3, 'ZXY', '' ), &
       Vinfo( 'LWP',       'liquid water path',               'g/m2',    2, 'XY',  'atmosphere_mass_content_of_cloud_liquid_water' ), &
       Vinfo( 'IWP',       'ice water path',                  'g/m2',    2, 'XY',  '' ), &
       Vinfo( 'PW',        'precipitable water',              'g/m2',    2, 'XY',  'atmosphere_mass_content_of_vapor' ), &
       Vinfo( 'PREC',      'surface precipitation flux',      'kg/m2/s', 2, 'XY',  'precipitation_flux' ), &
       Vinfo( 'RAIN',      'surface rain flux',               'kg/m2/s', 2, 'XY',  'rainfall_flux' ), &
       Vinfo( 'SNOW',      'surface snow flux',               'kg/m2/s', 2, 'XY',  'snowfall_flux' ), &
       Vinfo( 'QSAT',      'saturation specific humidity',    'kg/kg',   3, 'ZXY', '' ), &
       Vinfo( 'RHA',       'relative humidity(liq+ice)',      '%',       3, 'ZXY', '' ), &
       Vinfo( 'RH',        'relative humidity(liq)',          '%',       3, 'ZXY', 'relative_humidity' ), &
       Vinfo( 'RHI',       'relative humidity(ice)',          '%',       3, 'ZXY', '' ), &
       Vinfo( 'VOR',       'vertical vorticity',              '1/s',     3, 'ZXY', 'atmosphere_relative_vorticity' ), &
       Vinfo( 'DIV',       'divergence',                      '1/s',     3, 'ZXY', 'divergence_of_wind' ), &
       Vinfo( 'HDIV',      'horizontal divergence',           '1/s',     3, 'ZXY', '' ), &
       Vinfo( 'Uabs',      'absolute velocity',               'm/s',     3, 'ZXY', 'wind_speed' ), &
       Vinfo( 'N2',        'squared Brunt-Vaisala frequency', '1/s2',    3, 'ZXY', 'square_of_brunt_vaisala_frequency_in_air' ), &
       Vinfo( 'PBLH',      'PBL height',                      'm',       2, 'XY', 'atmosphere_boundary_layer_thickness'  ), &
       Vinfo( 'MSE',       'moist static energy',             'm2/s2',   3, 'ZXY', '' ), &
       Vinfo( 'TDEW',      'dew point',                       'K',       3, 'ZXY', 'dew_point_temperature' ), &
       Vinfo( 'CAPE',      'convective avail. pot. energy',   'm2/s2',   2, 'XY',  'atmosphere_specific_convective_available_potential_energy'  ), &
       Vinfo( 'CIN',       'convection inhibition',           'm2/s2',   2, 'XY',  '' ), &
       Vinfo( 'LCL',       'lifted condensation level',       'm',       2, 'XY',  'atmosphere_lifting_condensation_level' ), &
       Vinfo( 'LFC',       'level of free convection',        'm',       2, 'XY',  'atmosphere_level_of_free_convection' ), &
       Vinfo( 'LNB',       'level of neutral buoyancy',       'm',       2, 'XY',  '' ), &
       Vinfo( 'ENGT',      'total energy',                    'J/m3',    3, 'ZXY', '' ), &
       Vinfo( 'ENGP',      'potential energy',                'J/m3',    3, 'ZXY', '' ), &
       Vinfo( 'ENGK',      'kinetic energy',                  'J/m3',    3, 'ZXY', '' ), &
       Vinfo( 'ENGI',      'internal energy',                 'J/m3',    3, 'ZXY', '' ), &
       Vinfo( 'DENS_MEAN', 'horiz. mean of density',          'kg/m3',   1, 'Z',   '' ), &
       Vinfo( 'W_MEAN',    'horiz. mean of w',                'm/s',     1, 'Z',   '' ), &
       Vinfo( 'U_MEAN',    'horiz. mean of u',                'm/s',     1, 'Z',   '' ), &
       Vinfo( 'V_MEAN',    'horiz. mean of v',                'm/s',     1, 'Z',   '' ), &
       Vinfo( 'PT_MEAN',   'horiz. mean of pot.',             'K',       1, 'Z',   '' ), &
       Vinfo( 'T_MEAN',    'horiz. mean of t',                'K',       1, 'Z',   '' ), &
       Vinfo( 'QV_MEAN',   'horiz. mean of QV',               '1',       1, 'Z',   '' ), &
       Vinfo( 'QHYD_MEAN', 'horiz. mean of QHYD',             '1',       1, 'Z',   '' ), &
       Vinfo( 'QLIQ_MEAN', 'horiz. mean of QLIQ',             '1',       1, 'Z',   '' ), &
       Vinfo( 'QICE_MEAN', 'horiz. mean of QICE',             '1',       1, 'Z',   '' ), &
       Vinfo( 'DENS_PRIM', 'horiz. deviation of density',     'kg/m3',   3, 'ZXY', '' ), &
       Vinfo( 'W_PRIM',    'horiz. deviation of w',           'm/s',     3, 'ZXY', '' ), &
       Vinfo( 'U_PRIM',    'horiz. deviation of u',           'm/s',     3, 'ZXY', '' ), &
       Vinfo( 'V_PRIM',    'horiz. deviation of v',           'm/s',     3, 'ZXY', '' ), &
       Vinfo( 'PT_PRIM',   'horiz. deviation of pot. temp.',  'K',       3, 'ZXY', '' ), &
       Vinfo( 'W_PRIM2',   'variance of w',                   'm2/s2',   3, 'ZXY', '' ), &
       Vinfo( 'PT_W_PRIM', 'resolved scale heat flux',        'W/s',     3, 'ZXY', '' ), &
       Vinfo( 'W_PRIM3',   'skewness of w',                   'm3/s3',   3, 'ZXY', '' ), &
       Vinfo( 'TKE_RS',    'resolved scale TKE',              'm2/s2',   3, 'ZXY', '' ), &
       Vinfo( 'VELZ',      'velocity w at the half level',    'm/s',     3, 'ZHXY','' ), &
       Vinfo( 'VELX',      'velocity u at the half level',    'm/s',     3, 'ZXHY','' ), &
       Vinfo( 'VELY',      'velocity v at the half level',    'm/s',     3, 'ZXYH','' ), &
       Vinfo( 'Umet',      'eastward velocity',               'm/s',     3, 'ZXY', 'eastward_wind' ), &
       Vinfo( 'Vmet',      'northward velocity',              'm/s',     3, 'ZXY', 'northward_wind' ) /

  ! for history output and monitor
  integer, private              :: PV_HIST_id (PV_nmax) !> prognostic variables
  integer, private              :: PV_MONIT_id(PV_nmax)
  integer, private, allocatable :: QP_HIST_id (:)       !> tracer variables
  integer, private, allocatable :: QP_MONIT_id(:)
  integer, private              :: DV_HIST_id (DV_nmax) !> diagnostic variables
  integer, private              :: HIST_id_gph

  integer, private, parameter   :: IM_QDRY         =  1
  integer, private, parameter   :: IM_QTOT         =  2
  integer, private, parameter   :: IM_EVAP         =  3
  integer, private, parameter   :: IM_PREC         =  4
  integer, private, parameter   :: IM_ENGT         =  5
  integer, private, parameter   :: IM_ENGP         =  6
  integer, private, parameter   :: IM_ENGK         =  7
  integer, private, parameter   :: IM_ENGI         =  8
  integer, private, parameter   :: IM_ENGFLXT      =  9
  integer, private, parameter   :: IM_ENGSFC_SH    = 10
  integer, private, parameter   :: IM_ENGSFC_LH    = 11
  integer, private, parameter   :: IM_ENGSFC_EVAP  = 12
  integer, private, parameter   :: IM_ENGSFC_PREC  = 13
  integer, private, parameter   :: IM_ENGSFC_RD    = 14
  integer, private, parameter   :: IM_ENGTOM_RD    = 15
  integer, private, parameter   :: IM_ENGSFC_LW_up = 16
  integer, private, parameter   :: IM_ENGSFC_LW_dn = 17
  integer, private, parameter   :: IM_ENGSFC_SW_up = 18
  integer, private, parameter   :: IM_ENGSFC_SW_dn = 19
  integer, private, parameter   :: IM_ENGTOM_LW_up = 20
  integer, private, parameter   :: IM_ENGTOM_LW_dn = 21
  integer, private, parameter   :: IM_ENGTOM_SW_up = 22
  integer, private, parameter   :: IM_ENGTOM_SW_dn = 23
  integer, private, parameter   :: DVM_nmax        = 23
  integer, private              :: DV_MONIT_id(DVM_nmax)


  logical,  private                      :: moist
  real(RP), private, target, allocatable :: ZERO(:,:,:)


  ! for restart
  integer, private :: restart_fid = -1  ! file ID
  logical, private :: ATMOS_RESTART_IN_CHECK_COORDINATES = .true.


  real(RP), private, allocatable :: WORK3D(:,:,:)
  real(RP), private, allocatable :: WORK2D(:,:)
#ifdef _OPENACC
  real(RP), private, allocatable :: WORK2D_dev(:,:) !< history of the surface fluxes that are on the GPU
#endif
  real(RP), private, allocatable :: WORK1D(:)

  integer :: gid

  !-----------------------------------------------------------------------------
contains
  !-----------------------------------------------------------------------------
  !> Setup
  subroutine ATMOS_vars_setup
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    use scale_prc, only: &
       PRC_abort
    use scale_comm_cartesC, only: &
       COMM_regist
    use scale_file_history, only: &
       FILE_HISTORY_reg
    use scale_monitor, only: &
       MONITOR_reg
    use scale_atmos_hydrometeor, only: &
       ATMOS_HYDROMETEOR_dry, &
       N_HYD, &
       I_QV, &
       I_HC, &
       I_HR, &
       I_HI, &
       I_HS, &
       I_HG, &
       I_HH
    use mod_atmos_admin, only: &
       ATMOS_USE_AVERAGE
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_setup
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_setup
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_setup
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_setup
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_setup
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_setup
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_setup
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_setup
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_setup
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_setup
    implicit none

    namelist / PARAM_ATMOS_VARS / &
       ATMOS_RESTART_IN_BASENAME,           &
       ATMOS_RESTART_IN_AGGREGATE,          &
       ATMOS_RESTART_IN_POSTFIX_TIMELABEL,  &
       ATMOS_RESTART_IN_CHECK_COORDINATES,  &
       ATMOS_RESTART_OUTPUT,                &
       ATMOS_RESTART_OUT_BASENAME,          &
       ATMOS_RESTART_OUT_AGGREGATE,         &
       ATMOS_RESTART_OUT_POSTFIX_TIMELABEL, &
       ATMOS_RESTART_OUT_TITLE,             &
       ATMOS_RESTART_OUT_DTYPE,             &
       ATMOS_RESTART_CHECK,                 &
       ATMOS_RESTART_CHECK_BASENAME,        &
       ATMOS_RESTART_CHECK_CRITERION,       &
       ATMOS_VARS_CHECKRANGE,               &
       ATMOS_VARS_CHECKCFL_SOFT,            &
       ATMOS_VARS_CHECKCFL_HARD

    integer :: ierr
    integer :: iv, iq
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_vars_setup",*) 'Setup'

    allocate( DENS(KA,IA,JA)    )
    allocate( MOMZ(KA,IA,JA)    )
    allocate( MOMX(KA,IA,JA)    )
    allocate( MOMY(KA,IA,JA)    )
    allocate( RHOT(KA,IA,JA)    )
    allocate( QTRC(KA,IA,JA,max(QA,1)) )

    if ( ATMOS_USE_AVERAGE ) then
       allocate( DENS_avw(KA,IA,JA)    )
       allocate( MOMZ_avw(KA,IA,JA)    )
       allocate( MOMX_avw(KA,IA,JA)    )
       allocate( MOMY_avw(KA,IA,JA)    )
       allocate( RHOT_avw(KA,IA,JA)    )
       allocate( QTRC_avw(KA,IA,JA,max(QA,1)) )

       DENS_av => DENS_avw
       MOMZ_av => MOMZ_avw
       MOMX_av => MOMX_avw
       MOMY_av => MOMY_avw
       RHOT_av => RHOT_avw
       QTRC_av => QTRC_avw
    else
       DENS_av => DENS
       MOMZ_av => MOMZ
       MOMX_av => MOMX
       MOMY_av => MOMY
       RHOT_av => RHOT
       QTRC_av => QTRC
    endif

    allocate( DENS_tp(KA,IA,JA)    )
    allocate( MOMZ_tp(KA,IA,JA)    )
    allocate( RHOU_tp(KA,IA,JA)    )
    allocate( RHOV_tp(KA,IA,JA)    )
    allocate( RHOT_tp(KA,IA,JA)    )
    allocate( RHOH_p (KA,IA,JA)    )
    allocate( RHOQ_tp(KA,IA,JA,max(QA,1)) )

    allocate( W(KA,IA,JA) )
    allocate( U(KA,IA,JA) )
    allocate( V(KA,IA,JA) )
    W(:,:,:) = UNDEF
    U(:,:,:) = UNDEF
    V(:,:,:) = UNDEF

    allocate( POTT (KA,IA,JA) )
    allocate( TEMP (KA,IA,JA) )
    allocate( PRES (KA,IA,JA) )
    allocate( EXNER(KA,IA,JA) )
    allocate( PHYD (KA,IA,JA) )
    allocate( PHYDH(0:KA,IA,JA) )
    POTT (:,:,:) = UNDEF
    TEMP (:,:,:) = UNDEF
    PRES (:,:,:) = UNDEF
    EXNER(:,:,:) = UNDEF
    PHYD (:,:,:) = UNDEF
    PHYDH(:,:,:) = UNDEF

    allocate( Qdry (KA,IA,JA) )
    allocate( Rtot (KA,IA,JA) )
    allocate( CVtot(KA,IA,JA) )
    allocate( CPtot(KA,IA,JA) )
    Qdry (:,:,:) = UNDEF
    Rtot (:,:,:) = UNDEF
    CVtot(:,:,:) = UNDEF
    CPtot(:,:,:) = UNDEF

    allocate( PREC     (IA,JA) )
    allocate( PREC_ENGI(IA,JA) )
    PREC     (:,:) = UNDEF
    PREC_ENGI(:,:) = UNDEF
    !$acc enter data copyin(PREC, PREC_ENGI) ! computed on the GPU when possible (ATMOS_SURFACE_SET)

    ! obsolute
    allocate( MOMX_tp(KA,IA,JA)    )
    allocate( MOMY_tp(KA,IA,JA)    )


    MOMZ(1:KS-1,:,:) = 0.0_RP
    MOMZ(KE:KA,:,:) = 0.0_RP

    allocate( WORK3D(KA,IA,JA) )
    allocate( WORK2D(   IA,JA) )
#ifdef _OPENACC
    allocate( WORK2D_dev(IA,JA) )
    !$acc enter data create(WORK2D_dev)
#endif
    allocate( WORK1D(KA      ) )


    !--- read namelist
    rewind(IO_FID_CONF)
    read(IO_FID_CONF,nml=PARAM_ATMOS_VARS,iostat=ierr)
    if( ierr < 0 ) then !--- missing
       LOG_INFO("ATMOS_vars_setup",*) 'Not found namelist. Default used.'
    elseif( ierr > 0 ) then !--- fatal error
       LOG_ERROR("ATMOS_vars_setup",*) 'Not appropriate names in namelist PARAM_ATMOS_VARS. Check!'
       call PRC_abort
    endif
    LOG_NML(PARAM_ATMOS_VARS)

    LOG_NEWLINE
    LOG_INFO("ATMOS_vars_setup",*) 'List of prognostic variables (ATMOS) '
    LOG_INFO_CONT('(1x,A,A24,A,A48,A,A12,A)') &
               '      |', 'VARNAME                 ','|', &
               'DESCRIPTION                                     ', '[', 'UNIT        ', ']'
    do iv = 1, PV_nmax
       LOG_INFO_CONT('(1x,A,I3,A,A24,A,A48,A,A12,A)') &
                  'NO.',iv,'|',PV_info(iv)%NAME,'|', PV_info(iv)%DESC,'[', PV_info(iv)%UNIT,']'
    enddo
    do iq = 1, QA
       LOG_INFO_CONT('(1x,A,I3,A,A24,A,A48,A,A12,A)') &
                  'NO.',5+iq,'|',TRACER_NAME(iq),'|', TRACER_DESC(iq),'[', TRACER_UNIT(iq),']'
    enddo

    LOG_NEWLINE
    if ( ATMOS_RESTART_IN_BASENAME /= '' ) then
       LOG_INFO("ATMOS_vars_setup",*) 'Restart input?  : YES, file = ', trim(ATMOS_RESTART_IN_BASENAME)
       LOG_INFO("ATMOS_vars_setup",*) 'Add timelabel?  : ', ATMOS_RESTART_IN_POSTFIX_TIMELABEL
    else
       LOG_INFO("ATMOS_vars_setup",*) 'Restart input?  : NO'
    endif
    if (       ATMOS_RESTART_OUTPUT             &
         .AND. ATMOS_RESTART_OUT_BASENAME /= '' ) then
       LOG_INFO("ATMOS_vars_setup",*) 'Restart output? : YES, file = ', trim(ATMOS_RESTART_OUT_BASENAME)
       LOG_INFO("ATMOS_vars_setup",*) 'Add timelabel?  : ', ATMOS_RESTART_OUT_POSTFIX_TIMELABEL
    else
       LOG_INFO("ATMOS_vars_setup",*) 'Restart output? : NO'
       ATMOS_RESTART_OUTPUT = .false.
    endif

    if ( ATMOS_RESTART_CHECK_BASENAME == '' ) then
       ATMOS_RESTART_CHECK = .false.
    endif

    if ( ATMOS_VARS_CHECKCFL_HARD > 0.0_RP ) then
       ATMOS_VARS_CHECKCFL_SOFT = min( ATMOS_VARS_CHECKCFL_SOFT, ATMOS_VARS_CHECKCFL_HARD )
    endif

    LOG_NEWLINE
    LOG_INFO("ATMOS_vars_setup",*) 'Check restart consistency?          : ', ATMOS_RESTART_CHECK
    LOG_INFO("ATMOS_vars_setup",*) 'Check value range of variables?     : ', ATMOS_VARS_CHECKRANGE
    if ( ATMOS_VARS_CHECKCFL_SOFT > 0.0_RP ) then
       LOG_INFO("ATMOS_vars_setup",*) 'Threshold of Courant number to warn : ', ATMOS_VARS_CHECKCFL_SOFT
    else
       LOG_INFO("ATMOS_vars_setup",*) 'Threshold of Courant number to warn : disabled'
    endif
    if ( ATMOS_VARS_CHECKCFL_HARD > 0.0_RP ) then
       LOG_INFO("ATMOS_vars_setup",*) 'Threshold of Courant number to stop : ', ATMOS_VARS_CHECKCFL_HARD
    else
       LOG_INFO("ATMOS_vars_setup",*) 'Threshold of Courant number to stop : disabled'
    endif

    call ATMOS_DYN_vars_setup
    call ATMOS_PHY_MP_vars_setup
    call ATMOS_PHY_AE_vars_setup
    call ATMOS_PHY_CH_vars_setup
    call ATMOS_PHY_RD_vars_setup
    call ATMOS_PHY_SF_vars_setup
    call ATMOS_PHY_TB_vars_setup
    call ATMOS_PHY_BL_vars_setup
    call ATMOS_PHY_CP_vars_setup
    call ATMOS_PHY_LT_vars_setup


    ! water content
    if ( ATMOS_HYDROMETEOR_dry ) then
       allocate( ZERO(KA,IA,JA) )
!OCL XFILL
       ZERO(:,:,:) = 0.0_RP

       QV => ZERO
       QC => ZERO
       QR => ZERO
       QI => ZERO
       QS => ZERO
       QG => ZERO
       QH => ZERO

       moist = .false.
    else
       allocate( Qe(KA,IA,JA,N_HYD) )
!OCL XFILL
       Qe(:,:,:,:) = UNDEF

       QV => QTRC_av(:,:,:,I_QV)
       QC => Qe(:,:,:,I_HC)
       QR => Qe(:,:,:,I_HR)
       QI => Qe(:,:,:,I_HI)
       QS => Qe(:,:,:,I_HS)
       QG => Qe(:,:,:,I_HG)
       QH => Qe(:,:,:,I_HH)

       moist = .true.
    end if


    DV_calculated(DV_nmax) = .false.

    !-----< history output setup >-----
    allocate( QP_HIST_id( max(QA,1) ) )
    allocate( QP_MONIT_id( max(QA,1) ) )
    PV_HIST_id (:) = -1
    PV_MONIT_id(:) = -1
    QP_HIST_id (:) = -1
    QP_MONIT_id(:) = -1
    DV_HIST_id (:) = -1
    DV_MONIT_id(:) = -1


    do iv = 1, PV_nmax
       call FILE_HISTORY_reg( PV_info(iv)%NAME, PV_info(iv)%DESC, PV_info(iv)%UNIT, PV_HIST_id(iv), dim_type=PV_info(iv)%dim_type, standard_name=PV_info(iv)%STDNAME )
    end do

    do iq = 1, QA
       call FILE_HISTORY_reg( TRACER_NAME(iq), TRACER_DESC(iq), TRACER_UNIT(iq), QP_HIST_id(iq), dim_type='ZXY' )
    enddo

    do iv = 1, DV_nmax
       call FILE_HISTORY_reg( DV_info(iv)%NAME, DV_info(iv)%DESC, DV_info(iv)%UNIT, DV_HIST_id(iv), dim_type=DV_info(iv)%dim_type, standard_name=DV_info(iv)%STDNAME )
    end do

    call FILE_HISTORY_reg( "GPH", "geopotential height", "m", HIST_id_gph, dim_type='ZXY', standard_name="geopotential_height" )


    !-----< monitor output setup >-----
    do iv = 1, PV_nmax
       call MONITOR_reg( PV_info(iv)%NAME, PV_info(iv)%DESC, trim(PV_info(iv)%UNIT)//"*m3", & ! (in)
                         PV_MONIT_id(iv),                                                   & ! (out)
                         dim_type=PV_info(iv)%dim_type, is_tendency=.false.                 ) ! (in)
    end do
    do iq = 1, QA
       call MONITOR_reg( TRACER_NAME(iq), TRACER_DESC(iq), TRACER_UNIT(iq)//"*kg", & ! (in)
                         QP_MONIT_id(iq),                                          & ! (out)
                         dim_type='ZXY', is_tendency=.false.                       ) ! (in)
    enddo

    call MONITOR_reg( 'QDRY',         'dry air mass',           'kg', & ! (in)
                      DV_MONIT_id(IM_QDRY),                           & ! (out)
                      dim_type='ZXY', is_tendency=.false.             ) ! (in)
    call MONITOR_reg( 'QTOT',         'water mass',             'kg', & ! (in)
                      DV_MONIT_id(IM_QTOT),                           & ! (out)
                      dim_type='ZXY', is_tendency=.false.             ) ! (in)
    call MONITOR_reg( 'EVAP',         'evaporation at the surface', 'kg', & ! (in)
                      DV_MONIT_id(IM_EVAP),                           & ! (out)
                      dim_type='XY', is_tendency=.true.               ) ! (in)
    call MONITOR_reg( 'PREC',         'precipitation',          'kg', & ! (in)
                      DV_MONIT_id(IM_PREC),                           & ! (out)
                      dim_type='XY', is_tendency=.true.               ) ! (in)

    call MONITOR_reg( 'ENGT',         'total     energy',       'J', & ! (in)
                      DV_MONIT_id(IM_ENGT),                          & ! (out)
                      dim_type='ZXY', is_tendency=.false.            ) ! (in)
    call MONITOR_reg( 'ENGP',         'potential energy',       'J', & ! (in)
                      DV_MONIT_id(IM_ENGP),                          & ! (out)
                      dim_type='ZXY', is_tendency=.false.            ) ! (in)
    call MONITOR_reg( 'ENGK',         'kinetic   energy',       'J', & ! (in)
                      DV_MONIT_id(IM_ENGK),                          & ! (out)
                      dim_type='ZXY', is_tendency=.false.            ) ! (in)
    call MONITOR_reg( 'ENGI',         'internal  energy',       'J', & ! (in)
                      DV_MONIT_id(IM_ENGI),                          & ! (out)
                      dim_type='ZXY', is_tendency=.false.            ) ! (in)

    call MONITOR_reg( 'ENGFLXT',      'total energy flux convergence', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGFLXT),                       & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_SH',    'SFC sensible heat flux', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_SH),                     & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_LH',    'SFC latent   heat flux', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_LH),                     & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_EVAP',  'SFC internal energy flux of the evapolation', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_EVAP),                   & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_PREC',  'SFC internal energy flux of the precipitation', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_PREC),                   & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_RD',    'SFC net radiation flux', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_RD),                     & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGTOM_RD',    'TOM net radiation flux', 'J', & ! (in)
                      DV_MONIT_id(IM_ENGTOM_RD),                     & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)

    call MONITOR_reg( 'ENGSFC_LW_up', 'SFC LW upward   flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_LW_up),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_LW_dn', 'SFC LW downward flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_LW_dn),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_SW_up', 'SFC SW upward   flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_SW_up),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGSFC_SW_dn', 'SFC SW downward flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGSFC_SW_dn),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)

    call MONITOR_reg( 'ENGTOM_LW_up', 'TOM LW upward   flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGTOM_LW_up),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGTOM_LW_dn', 'TOM LW downward flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGTOM_LW_dn),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGTOM_SW_up', 'TOM SW upward   flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGTOM_SW_up),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)
    call MONITOR_reg( 'ENGTOM_SW_dn', 'TOM SW downward flux',   'J', & ! (in)
                      DV_MONIT_id(IM_ENGTOM_SW_dn),                  & ! (out)
                      dim_type='XY', is_tendency=.true.              ) ! (in)

    call COMM_regist( &
       KA, KS, KE, IA, 1, IA, JA, 1, JA, 0, 0, &
       gid, &
       KHALO, COMM_vsize_max_in = 1 )

    return
  end subroutine ATMOS_vars_setup

  !-----------------------------------------------------------------------------
  !> HALO Communication
  subroutine ATMOS_vars_fillhalo( &
       FILL_BND )
    use scale_prc_cartesC, only: &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait, &
       COMM_vars8_multi, &
       COMM_wait_multi, &
       COMM_vars8_multi4, &
       COMM_wait_multi4
    implicit none

    logical, intent(in), optional :: FILL_BND

    logical :: FILL_BND_
    integer :: k, i, j, iq
    !---------------------------------------------------------------------------

    FILL_BND_ = .false.
    if ( present(FILL_BND) ) FILL_BND_ = FILL_BND

    ! on the GPU, including the halo exchange
    !$acc data copy(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC)

    if( ( .NOT. PRC_HAS_D) .OR. (.NOT. PRC_HAS_U) ) then

    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    !$acc parallel loop async collapse(2) default(present) private(k)
    do j  = JSB, JEB
    do i  = ISB, IEB
       if( .NOT. PRC_HAS_D ) then
       do k = 1, KS-1
          DENS(k,i,j) = DENS(KS,i,j)
       enddo
       do k = 1, KS-2
          MOMZ(k,i,j) = MOMZ(KS-1,i,j)
       enddo
       do k = 1, KS-1
          MOMX(k,i,j) = MOMX(KS,i,j)
       enddo
       do k = 1, KS-1
          MOMY(k,i,j) = MOMY(KS,i,j)
       enddo
       do k = 1, KS-1
          RHOT(k,i,j) = RHOT(KS,i,j)
       enddo
       endif
       if( .NOT. PRC_HAS_U ) then
       do k = KE+1, KA
          DENS(k,  i,j) = DENS(KE,i,j)
       enddo
       do k = KE+1, KA
          MOMZ(k,  i,j) = MOMZ(KE,i,j)
       enddo
       do k = KE+1, KA
          MOMX(k,  i,j) = MOMX(KE,i,j)
       enddo
       do k = KE+1, KA
          MOMY(k,  i,j) = MOMY(KE,i,j)
       enddo
       do k = KE+1, KA
          RHOT(k,  i,j) = RHOT(KE,i,j)
       enddo
       endif
    enddo
    enddo

    !$omp parallel do private(i,j,iq) OMP_SCHEDULE_ collapse(3)
    !$acc parallel loop async collapse(3) default(present) private(k)
    do iq = 1, QA
    do j  = JSB, JEB
    do i  = ISB, IEB
       if( .NOT. PRC_HAS_D ) then
       do k = 1, KS-1
          QTRC(k,i,j,iq) = QTRC(KS,i,j,iq)
       enddo
       endif
       if( .NOT. PRC_HAS_U ) then
       do k = KE+1, KA
          QTRC(k,  i,j,iq) = QTRC(KE,i,j,iq)
       enddo
       endif
    enddo
    enddo
    enddo

    endif

    call COMM_vars8_multi( (/ 1, 2, 3, 4, 5 /), DENS, MOMZ, MOMX, MOMY, RHOT )
    call COMM_wait_multi ( (/ 1, 2, 3, 4, 5 /), DENS, MOMZ, MOMX, MOMY, RHOT, FILL_BND=FILL_BND_ )

    call COMM_vars8_multi4( QTRC(:,:,:,1:QA), (/ (iq, iq = 1, QA) /) )
    call COMM_wait_multi4 ( QTRC(:,:,:,1:QA), (/ (iq, iq = 1, QA) /), FILL_BND_ )

    !$acc end data

    return
  end subroutine ATMOS_vars_fillhalo

  !-----------------------------------------------------------------------------
  !> Open restart file for reading atmospheric variables
  subroutine ATMOS_vars_restart_open
    use scale_prc, only: &
       PRC_abort
    use scale_const, only: &
       GRAV  => CONST_GRAV
    use scale_time, only: &
       TIME_gettimelabel
    use scale_file_cartesC, only: &
       FILE_CARTESC_open, &
       FILE_CARTESC_check_coordinates
    use mod_atmos_admin, only: &
       ATMOS_USE_AVERAGE, &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_open
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_open
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_open
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_open
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_open
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_open
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_open
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_open
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_open
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_open
    use mod_cpl_admin, only: &
       CPL_sw
    implicit none

    character(len=19)     :: timelabel
    character(len=H_LONG) :: basename
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_vars_restart_open",*) 'Open restart file (ATMOS) '

    call PROF_rapstart('ATM_Restart', 1)

    if ( ATMOS_RESTART_IN_BASENAME /= '' ) then

       if ( ATMOS_RESTART_IN_POSTFIX_TIMELABEL ) then
          call TIME_gettimelabel( timelabel )
          basename = trim(ATMOS_RESTART_IN_BASENAME)//'_'//trim(timelabel)
       else
          basename = trim(ATMOS_RESTART_IN_BASENAME)
       endif

       LOG_INFO("ATMOS_vars_restart_open",*) 'basename: ', trim(basename)

       call FILE_CARTESC_open( basename, restart_fid, aggregate=ATMOS_RESTART_IN_AGGREGATE )

       if ( ATMOS_RESTART_IN_CHECK_COORDINATES ) then
          call FILE_CARTESC_check_coordinates( restart_fid, atmos=.true. )
       end if

    else
       LOG_ERROR("ATMOS_vars_restart_open",*) 'restart file for atmosphere is not specified. STOP!'
       call PRC_abort
    endif

    if ( ATMOS_USE_AVERAGE ) then
       DENS_av(:,:,:)   = DENS(:,:,:)
       MOMZ_av(:,:,:)   = MOMZ(:,:,:)
       MOMX_av(:,:,:)   = MOMX(:,:,:)
       MOMY_av(:,:,:)   = MOMY(:,:,:)
       RHOT_av(:,:,:)   = RHOT(:,:,:)
       QTRC_av(:,:,:,:) = QTRC(:,:,:,:)
    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_open
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_open
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_open
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_open
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_open
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_open
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_open
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_open
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_open
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_open

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_open

  !-----------------------------------------------------------------------------
  !> Read restart of atmospheric variables
  subroutine ATMOS_vars_restart_read
    use scale_prc, only: &
       PRC_abort
    use scale_file, only: &
       FILE_get_AGGREGATE
    use scale_file_cartesC, only: &
       FILE_CARTESC_read, &
       FILE_CARTESC_flush
    use mod_atmos_admin, only: &
       ATMOS_USE_AVERAGE, &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_read
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_read
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_read
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_read
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_read
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_read
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_read
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_read
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_read
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_read
    use mod_cpl_admin, only: &
       CPL_sw
    implicit none

    integer  :: i, j, iq
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

    if ( restart_fid /= -1 ) then
       LOG_NEWLINE
       LOG_INFO("ATMOS_vars_restart_read",*) 'Read from restart file (ATMOS) '

       call FILE_CARTESC_read( restart_fid, PV_info(I_DENS)%NAME, 'ZXY', & ! [IN]
                               DENS(:,:,:)                               ) ! [OUT]
       call FILE_CARTESC_read( restart_fid, PV_info(I_MOMZ)%NAME, 'ZHXY', & ! [IN]
                               MOMZ(:,:,:)                                ) ! [OUT]
       call FILE_CARTESC_read( restart_fid, PV_info(I_MOMX)%NAME, 'ZXHY', & ! [IN]
                               MOMX(:,:,:)                                ) ! [OUT]
       call FILE_CARTESC_read( restart_fid, PV_info(I_MOMY)%NAME, 'ZXYH', & ! [IN]
                               MOMY(:,:,:)                                ) ! [OUT]
       call FILE_CARTESC_read( restart_fid, PV_info(I_RHOT)%NAME, 'ZXY', & ! [IN]
                               RHOT(:,:,:)                               ) ! [OUT]

       do iq = 1, QA
          call FILE_CARTESC_read( restart_fid, TRACER_NAME(iq), 'ZXY', & ! [IN]
                                  QTRC(:,:,:,iq)                       ) ! [OUT]
       enddo

       if ( FILE_get_AGGREGATE(restart_fid) ) then
          call FILE_CARTESC_flush( restart_fid ) ! X/Y halos have been read from file
          ! fill k halos
          do j  = 1, JA
          do i  = 1, IA
             DENS(   1:KS-1,i,j) = DENS(KS,i,j)
             MOMZ(   1:KS-2,i,j) = MOMZ(KS-1,i,j)
             MOMX(   1:KS-1,i,j) = MOMX(KS,i,j)
             MOMY(   1:KS-1,i,j) = MOMY(KS,i,j)
             RHOT(   1:KS-1,i,j) = RHOT(KS,i,j)
             DENS(KE+1:KA,  i,j) = DENS(KE,i,j)
             MOMZ(KE+1:KA,  i,j) = MOMZ(KE,i,j)
             MOMX(KE+1:KA,  i,j) = MOMX(KE,i,j)
             MOMY(KE+1:KA,  i,j) = MOMY(KE,i,j)
             RHOT(KE+1:KA,  i,j) = RHOT(KE,i,j)
             do iq = 1, QA
                QTRC(   1:KS-1,i,j,iq) = QTRC(KS,i,j,iq)
                QTRC(KE+1:KA  ,i,j,iq) = QTRC(KE,i,j,iq)
             end do
          enddo
          enddo
          ! a later read (in-run resume, TIME_DT_RESUME) replaces the device copies, which the time step uses
          !$acc update device(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC) if_present
       else
          ! a later read: the device copies are replaced first, as ATMOS_vars_fillhalo then runs on the GPU
          !$acc update device(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC) if_present
          call ATMOS_vars_fillhalo
       end if

       ! from the first read on the model state lives on the GPU: the time step runs on the device copies,
       ! and ATMOS_vars_host_sync copies them back for the output done on the host (on a later read the
       ! data are present and these directives do nothing)
       !$acc enter data copyin(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC) &
       !$acc            create(DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
       !$acc                   DENS_tp, MOMZ_tp, RHOU_tp, RHOV_tp, MOMX_tp, MOMY_tp, RHOT_tp, RHOH_p, RHOQ_tp, &
       !$acc                   W, U, V, POTT, TEMP, PRES, EXNER, PHYD, PHYDH, Qdry, Rtot, CVtot, CPtot, Qe)

       if ( ATMOS_USE_AVERAGE ) then
          !$acc kernels
          DENS_av(:,:,:)   = DENS(:,:,:)
          MOMZ_av(:,:,:)   = MOMZ(:,:,:)
          MOMX_av(:,:,:)   = MOMX(:,:,:)
          MOMY_av(:,:,:)   = MOMY(:,:,:)
          RHOT_av(:,:,:)   = RHOT(:,:,:)
          QTRC_av(:,:,:,:) = QTRC(:,:,:,:)
          !$acc end kernels
       endif

       call ATMOS_vars_calc_diagnostics
       call ATMOS_vars_check( force = .true. )
    else
       LOG_ERROR("ATMOS_vars_restart_read",*) 'invalid restart file ID for atmosphere. STOP!'
       call PRC_abort
    endif

    if ( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_read
    if ( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_read
    if ( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_read
    if ( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_read
    if ( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_read
    if ( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_read
    if ( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_read
    if ( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_read
    if ( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_read
    if ( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_read

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_read

  !-----------------------------------------------------------------------------
  !> Set pressure for history output
  subroutine ATMOS_vars_history_setpres
    use scale_prc_cartesC, only: &
       PRC_NUM_Z
    use scale_atmos_grid_cartesC_real, only: &
       REAL_FZ => ATMOS_GRID_CARTESC_REAL_FZ
    use scale_atmos_bottom, only: &
       BOTTOM_estimate => ATMOS_BOTTOM_estimate
    use scale_file_history_cartesC, only: &
       FILE_HISTORY_CARTESC_set_pres, &
       FILE_HISTORY_CARTESC_PRES_nlayer
    use mod_atmos_phy_sf_vars, only: &
       SFC_TEMP => ATMOS_PHY_SF_SFC_TEMP
    implicit none

    real(RP) :: SFC_DENS(IA,JA)
    real(RP) :: SFC_PRES(IA,JA)
    !---------------------------------------------------------------------------

    if( PRC_NUM_Z > 1 ) return
    ! the surface pressure is used only for output on pressure levels
    if ( FILE_HISTORY_CARTESC_PRES_nlayer <= 0 ) return

    call PROF_rapstart('ATM_History', 1)

    ! on the host, from host copies of the state; the pressure is used only for output on pressure levels
    if ( FILE_HISTORY_CARTESC_PRES_nlayer > 0 ) then
       !$acc update host(DENS_av, PRES, QTRC_av, PHYD, PHYDH) if_present
    end if

    call BOTTOM_estimate( KA, KS, KE, IA, ISB, IEB, JA, JSB, JEB, &
                          DENS_av(:,:,:), PRES(:,:,:), QV(:,:,:), & ! [IN]
                          SFC_TEMP(:,:),                          & ! [IN]
                          REAL_FZ(:,:,:),                         & ! [IN]
                          SFC_DENS(:,:), SFC_PRES(:,:)            ) ! [OUT]

    call FILE_HISTORY_CARTESC_set_pres( PHYD    (:,:,:), & ! [IN]
                                        PHYDH   (:,:,:), & ! [IN]
                                        SFC_PRES(:,:)    ) ! [IN]

    call PROF_rapend('ATM_History', 1)

    return
  end subroutine ATMOS_vars_history_setpres

  !-----------------------------------------------------------------------------
  !> Check and compare between last data and sample data
  subroutine ATMOS_vars_restart_check
    use scale_prc, only: &
       PRC_myrank
    use scale_file, only: &
       FILE_get_AGGREGATE
    use scale_file_cartesC, only: &
       FILE_CARTESC_open, &
       FILE_CARTESC_read, &
       FILE_CARTESC_flush, &
       FILE_CARTESC_close
    implicit none

    real(RP) :: DENS_check(KA,IA,JA)    ! Density    [kg/m3]
    real(RP) :: MOMZ_check(KA,IA,JA)    ! momentum z [kg/s/m2]
    real(RP) :: MOMX_check(KA,IA,JA)    ! momentum x [kg/s/m2]
    real(RP) :: MOMY_check(KA,IA,JA)    ! momentum y [kg/s/m2]
    real(RP) :: RHOT_check(KA,IA,JA)    ! DENS * POTT [K*kg/m3]
    real(RP) :: QTRC_check(KA,IA,JA,QA) ! tracer mixing ratio [kg/kg]

    character(len=H_LONG) :: basename

    logical :: datacheck
    integer :: k, i, j, iq
    integer :: fid
    !---------------------------------------------------------------------------

    call PROF_rapstart('Debug')

    LOG_INFO("ATMOS_vars_restart_check",*) 'Compare last Data with ', trim(ATMOS_RESTART_CHECK_BASENAME), 'on PE=', PRC_myrank
    LOG_INFO("ATMOS_vars_restart_check",*) 'criterion = ', ATMOS_RESTART_CHECK_CRITERION
    datacheck = .true.

    basename = ATMOS_RESTART_CHECK_BASENAME

    call FILE_CARTESC_open( basename, fid )

    call FILE_CARTESC_read( fid, 'DENS', 'ZXY' , DENS_check(:,:,:) )
    call FILE_CARTESC_read( fid, 'MOMZ', 'ZHXY', MOMZ_check(:,:,:) )
    call FILE_CARTESC_read( fid, 'MOMX', 'ZXHY', MOMX_check(:,:,:) )
    call FILE_CARTESC_read( fid, 'MOMY', 'ZXYH', MOMY_check(:,:,:) )
    call FILE_CARTESC_read( fid, 'RHOT', 'ZXY' , RHOT_check(:,:,:) )
    do iq = 1, QA
       call FILE_CARTESC_read( fid, TRACER_NAME(iq), 'ZXY', QTRC_check(:,:,:,iq) )
    end do
    if ( FILE_get_AGGREGATE(fid) ) call FILE_CARTESC_flush( fid )

    call FILE_CARTESC_close( fid ) ! [IN]

    do k = KS, KE
    do j = JS, JE
    do i = IS, IE
       if ( abs( DENS(k,i,j)-DENS_check(k,i,j) ) > ATMOS_RESTART_CHECK_CRITERION ) then
          LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', DENS(k,i,j)-DENS_check(k,i,j)
          LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, 'DENS'
          datacheck = .false.
       endif
    enddo
    enddo
    enddo

    do k = KS-1, KE
    do j = JS, JE
    do i = IS, IE
       if ( abs( MOMZ(k,i,j)-MOMZ_check(k,i,j) ) > ATMOS_RESTART_CHECK_CRITERION ) then
          LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', MOMZ(k,i,j)-MOMZ_check(k,i,j)
          LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, 'MOMZ'
          datacheck = .false.
       endif
    enddo
    enddo
    enddo

    do k = KS, KE
    do j = JS, JE
    do i = IS, IE
       if ( abs( MOMX(k,i,j)-MOMX_check(k,i,j) ) > ATMOS_RESTART_CHECK_CRITERION ) then
          LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', MOMX(k,i,j)-MOMX_check(k,i,j)
          LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, 'MOMX'
          datacheck = .false.
       endif
    enddo
    enddo
    enddo

    do k = KS, KE
    do j = JS, JE
    do i = IS, IE
       if ( abs( MOMY(k,i,j)-MOMY_check(k,i,j) ) > ATMOS_RESTART_CHECK_CRITERION ) then
          LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', MOMY(k,i,j)-MOMY_check(k,i,j)
          LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, 'MOMY'
          datacheck = .false.
       endif
    enddo
    enddo
    enddo

    do k = KS, KE
    do j = JS, JE
    do i = IS, IE
       if ( abs( RHOT(k,i,j)-RHOT_check(k,i,j) ) > ATMOS_RESTART_CHECK_CRITERION ) then
          LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', RHOT(k,i,j)-RHOT_check(k,i,j)
          LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, 'RHOT'
          datacheck = .false.
       endif
    enddo
    enddo
    enddo

    do iq = 1, QA
       do k = KS, KE
       do j = JS, JE
       do i = IS, IE
          if ( abs( QTRC(k,i,j,iq)-QTRC_check(k,i,j,iq) ) > ATMOS_RESTART_CHECK_CRITERION ) then
             LOG_ERROR("ATMOS_vars_restart_check",*) 'there is the difference  : ', QTRC(k,i,j,iq)-QTRC_check(k,i,j,iq)
             LOG_ERROR_CONT(*) 'at (PE-id,k,i,j,varname) : ', PRC_myrank, k, i, j, TRACER_NAME(iq)
             datacheck = .false.
          endif
       enddo
       enddo
       enddo
    enddo

    if (datacheck) then
       LOG_INFO("ATMOS_vars_restart_check",*) 'Data Check Clear.'
    else
       LOG_INFO("ATMOS_vars_restart_check",*) 'Data Check Failed. See std. output.'
       LOG_ERROR("ATMOS_vars_restart_check",*) 'Data Check Failed.'
    endif

    call PROF_rapend('Debug')

    return
  end subroutine ATMOS_vars_restart_check

  !-----------------------------------------------------------------------------
  !> History output set for atmospheric variables
  subroutine ATMOS_vars_history
    use scale_file_history, only: &
       FILE_HISTORY_query, &
       FILE_HISTORY_put
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_history
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_history
    use scale_atmos_refstate, only: &
       ATMOS_REFSTATE_DENS, &
       ATMOS_REFSTATE_POTT, &
       ATMOS_REFSTATE_QV
    use scale_atmos_hydrometeor, only: &
       I_QV
    implicit none

#ifdef _OPENACC
    real(RP), allocatable, save :: RES_DENS(:,:,:)
#else
    real(RP) :: RES_DENS(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: RES_RHOT(:,:,:)
#else
    real(RP) :: RES_RHOT(KA,IA,JA)
#endif
#ifdef _OPENACC
    real(RP), allocatable, save :: RES_QV(:,:,:)
#else
    real(RP) :: RES_QV(KA,IA,JA)
#endif
    integer :: k, i, j
    logical :: do_put
    logical :: synced
    integer :: iq, iv
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_History', 1)

    ! FILE_HISTORY_put copies an array that is on the GPU back only when it is output
#ifdef _OPENACC
    ! work arrays kept on the device between calls
    if ( allocated(RES_QV) ) then
       if ( lbound(RES_QV,1) /= 1 .or. ubound(RES_QV,1) /= KA .or. lbound(RES_QV,2) /= 1 .or. ubound(RES_QV,2) /= IA .or. lbound(RES_QV,3) /= 1 .or. ubound(RES_QV,3) /= JA ) then
          !$acc exit data delete(RES_QV)
          deallocate( RES_QV )
       endif
    endif
    if ( .not. allocated(RES_QV) ) then
       allocate( RES_QV(KA,IA,JA) )
       !$acc enter data create(RES_QV)
    endif
    if ( allocated(RES_RHOT) ) then
       if ( lbound(RES_RHOT,1) /= 1 .or. ubound(RES_RHOT,1) /= KA .or. lbound(RES_RHOT,2) /= 1 .or. ubound(RES_RHOT,2) /= IA .or. lbound(RES_RHOT,3) /= 1 .or. ubound(RES_RHOT,3) /= JA ) then
          !$acc exit data delete(RES_RHOT)
          deallocate( RES_RHOT )
       endif
    endif
    if ( .not. allocated(RES_RHOT) ) then
       allocate( RES_RHOT(KA,IA,JA) )
       !$acc enter data create(RES_RHOT)
    endif
    if ( allocated(RES_DENS) ) then
       if ( lbound(RES_DENS,1) /= 1 .or. ubound(RES_DENS,1) /= KA .or. lbound(RES_DENS,2) /= 1 .or. ubound(RES_DENS,2) /= IA .or. lbound(RES_DENS,3) /= 1 .or. ubound(RES_DENS,3) /= JA ) then
          !$acc exit data delete(RES_DENS)
          deallocate( RES_DENS )
       endif
    endif
    if ( .not. allocated(RES_DENS) ) then
       allocate( RES_DENS(KA,IA,JA) )
       !$acc enter data create(RES_DENS)
    endif
#endif
    !$acc data create(RES_DENS, RES_RHOT, RES_QV) &
    !$acc      copyin(DENS, RHOT, QTRC, ATMOS_REFSTATE_DENS, ATMOS_REFSTATE_POTT, ATMOS_REFSTATE_QV) async

    !$omp parallel do OMP_SCHEDULE_ collapse(2) private(k,i,j)
    !$acc parallel loop async collapse(3) default(present)
    do j = JS, JE
       do i = IS, IE
          do k = KS, KE
             RES_DENS(k,i,j) = DENS(k,i,j) - ATMOS_REFSTATE_DENS(k,i,j)
             RES_RHOT(k,i,j) = RHOT(k,i,j) - ATMOS_REFSTATE_POTT(k,i,j) * ATMOS_REFSTATE_DENS(k,i,j)
             if ( I_QV > 0 ) RES_QV(k,i,j) = QTRC(k,i,j,I_QV) - ATMOS_REFSTATE_QV(k,i,j) ! none in dry runs
          enddo
       enddo
    enddo

    ! history output of prognostic variables
    call FILE_HISTORY_put  ( PV_HIST_id(I_DENS), RES_DENS(:,:,:) )
    call FILE_HISTORY_put  ( PV_HIST_id(I_MOMZ), MOMZ(:,:,:) )
    call FILE_HISTORY_put  ( PV_HIST_id(I_MOMX), MOMX(:,:,:) )
    call FILE_HISTORY_put  ( PV_HIST_id(I_MOMY), MOMY(:,:,:) )
    call FILE_HISTORY_put  ( PV_HIST_id(I_RHOT), RES_RHOT(:,:,:) )
    do iq = 1, QA
       if( iq==I_QV ) then
          call FILE_HISTORY_put  ( QP_HIST_id(iq), RES_QV(:,:,:) )
       else
          call FILE_HISTORY_put  ( QP_HIST_id(iq), QTRC(:,:,:,iq) )
       endif
    enddo

    ! history output of diagnostic variables
    call FILE_HISTORY_put  ( DV_HIST_id(I_W    ), W(:,:,:)     )
    call FILE_HISTORY_put  ( DV_HIST_id(I_U    ), U(:,:,:)     )
    call FILE_HISTORY_put  ( DV_HIST_id(I_V    ), V(:,:,:)     )
    call FILE_HISTORY_put  ( DV_HIST_id(I_POTT ), POTT(:,:,:)  )
    call FILE_HISTORY_put  ( DV_HIST_id(I_TEMP ), TEMP(:,:,:)  )
    call FILE_HISTORY_put  ( DV_HIST_id(I_PRES ), PRES(:,:,:)  )

    call FILE_HISTORY_put  ( DV_HIST_id(I_EXNER), EXNER(:,:,:) )
    call FILE_HISTORY_put  ( DV_HIST_id(I_PHYD ), PHYD(:,:,:)  )

    call FILE_HISTORY_put  ( DV_HIST_id(I_QDRY ), QDRY(:,:,:)  )
    call FILE_HISTORY_put  ( DV_HIST_id(I_RTOT ), RTOT(:,:,:)  )
    call FILE_HISTORY_put  ( DV_HIST_id(I_CVTOT), CVTOT(:,:,:) )
    call FILE_HISTORY_put  ( DV_HIST_id(I_CPTOT), CPTOT(:,:,:) )

    !$acc end data

    synced = .false.

    do iv = I_CPTOT+1, DV_nmax
       if ( DV_HIST_id(iv) > 0 ) then
          call FILE_HISTORY_query( DV_HIST_id(iv), do_put )

          if ( do_put ) then
             select case( DV_info(iv)%ndims )
             case( 3 )
                ! the 3-D diagnostics are computed on the host from the state
                if ( .not. synced ) call ATMOS_vars_host_sync
                synced = .true.
                call ATMOS_vars_get_diagnostic( DV_info(iv)%NAME, WORK3D(:,:,:) )
                call FILE_HISTORY_put( DV_HIST_id(iv), WORK3D(:,:,:) )
             case( 2 )
#ifdef _OPENACC
                select case( DV_info(iv)%NAME )
                case( 'PREC', 'RAIN', 'SNOW' ) ! from the fluxes on the GPU; time averages are summed there
                   call ATMOS_vars_get_diagnostic( DV_info(iv)%NAME, WORK2D_dev(:,:) )
                   call FILE_HISTORY_put( DV_HIST_id(iv), WORK2D_dev(:,:) )
                   cycle
                end select
#endif
                call ATMOS_vars_get_diagnostic( DV_info(iv)%NAME, WORK2D(:,:) )
                call FILE_HISTORY_put( DV_HIST_id(iv), WORK2D(:,:) )
             case( 1 )
                call ATMOS_vars_get_diagnostic( DV_info(iv)%NAME, WORK1D(:) )
                call FILE_HISTORY_put( DV_HIST_id(iv), WORK1D(:) )
             end select
          endif
       endif
    enddo

    call FILE_HISTORY_put( HIST_id_gph, REAL_CZ(:,:,:) )


    if ( moist ) &
         call ATMOS_PHY_MP_vars_history( DENS_av(:,:,:), TEMP(:,:,:), QTRC_av(:,:,:,:) )
!    if ( .false. ) then
!       call ATMOS_vars_get_diagnostic( "RH", WORK3D(:,:,:) )
!       call ATMOS_PHY_AE_vars_history( QTRC_av(:,:,:,:), WORK3D(:,:,:) )
!    end if

    call PROF_rapend  ('ATM_History', 1)

    ! the checks after the dynamics of this step, queued on the GPU (GPU build); evaluated last in
    ! the step so that the CPU waits for them as late as possible
    call ATMOS_vars_check( report = .true. )

    return
  end subroutine ATMOS_vars_history

  !-----------------------------------------------------------------------------
  !> Check variables for atmosphere
  subroutine ATMOS_vars_check( force, report )
    use scale_prc, only: &
       PRC_myrank, &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_TwoD
    use scale_const, only: &
       GRAV  => CONST_GRAV,  &
       CVdry => CONST_CVdry
    use scale_statistics, only: &
       STATISTICS_checktotal, &
       STATISTICS_total, &
       STATISTICS_detail, &
       STATISTICS_detail_report
    use scale_atmos_grid_cartesC_real, only: &
       ATMOS_GRID_CARTESC_REAL_VOL,       &
       ATMOS_GRID_CARTESC_REAL_TOTVOL,    &
       ATMOS_GRID_CARTESC_REAL_VOLWXY,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLWXY, &
       ATMOS_GRID_CARTESC_REAL_VOLZUY,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLZUY, &
       ATMOS_GRID_CARTESC_REAL_VOLZXV,    &
       ATMOS_GRID_CARTESC_REAL_TOTVOLZXV
    use mod_atmos_admin, only: &
       ATMOS_DYN_TYPE
    use scale_atmos_grid_cartesC, only: &
       RFDX => ATMOS_GRID_CARTESC_RFDX, &
       RFDY => ATMOS_GRID_CARTESC_RFDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ
    use scale_atmos_grid_cartesC_metric, only: &
       MAPF => ATMOS_GRID_CARTESC_METRIC_MAPF
    use scale_time, only: &
       TIME_DTSEC_ATMOS_DYN
    implicit none
    logical, intent(in), optional :: force
    logical, intent(in), optional :: report !< evaluate the checks queued by the last call without force (GPU build)

    real(RP) :: RHOQ(KA,IA,JA)

#ifdef _OPENACC
    real(RP), allocatable, save :: WORK(:,:,:,:)
#else
    real(RP) :: WORK(KA,IA,JA,3)
#endif
    character(len=H_SHORT) :: WNAME(3)
    real(RP)               :: CFLMAX

    integer  :: k, i, j, iq, n
    logical  :: check
    logical  :: queue
    integer  :: bad
    !---------------------------------------------------------------------------

#ifdef _OPENACC
       ! work arrays kept on the device between calls
       if ( allocated(WORK) ) then
          if ( lbound(WORK,1) /= 1 .or. ubound(WORK,1) /= KA .or. lbound(WORK,2) /= 1 .or. ubound(WORK,2) /= IA .or. lbound(WORK,3) /= 1 .or. ubound(WORK,3) /= JA .or. lbound(WORK,4) /= 1 .or. ubound(WORK,4) /= 3 ) then
             !$acc exit data delete(WORK)
             deallocate( WORK )
          endif
       endif
       if ( .not. allocated(WORK) ) then
          allocate( WORK(KA,IA,JA,3) )
          !$acc enter data create(WORK)
       endif
#endif

    queue = .false.
#ifdef _OPENACC
    if ( present(report) ) then
#ifdef SCALE_CUDA
       if ( report ) call report_pending
#endif
       return
    endif
#ifdef SCALE_CUDA
    ! the checks are queued on the GPU (CUDA C++) and evaluated later; without CUDA they are
    ! evaluated here by OpenACC reductions
    call report_pending
    queue = ( .not. present(force) ) .and. ( .not. STATISTICS_checktotal ) .and. acc_is_present(DENS) &
            .and. acc_is_present(MOMZ) .and. acc_is_present(MOMX) .and. acc_is_present(MOMY)      &
            .and. acc_is_present(RHOT)
#endif
    check_range = .false.
    check_cfl   = .false.
#endif

    if ( present(force) ) then
       check = force
    else
       check = ATMOS_VARS_CHECKRANGE
    end if

    ! value check for prognostic variables
    if ( check ) then
#ifdef _OPENACC
     if ( queue ) then
       check_range = .true. ! the same checks as below, on the GPU (check_queue)
     else
       !$acc update host(W, U, V) if_present
       ! the five checks below in one reduction on the GPU (one wait instead of five); the
       ! checks are repeated with VALCHECK only to report an invalid value
       bad = 31 ! arrays not on the GPU: check them with VALCHECK
       if ( acc_is_present(DENS) .and. acc_is_present(MOMZ) .and. acc_is_present(MOMX) .and. &
            acc_is_present(MOMY) .and. acc_is_present(RHOT) ) then
       bad = 0
       !$acc parallel loop collapse(3) default(present) reduction(ior:bad)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          if ( DENS(k,i,j)*0.0_RP /= 0.0_RP .or. DENS(k,i,j) <    0.0_RP .or. DENS(k,i,j) >    2.0_RP ) bad = ior( bad, 1 )
          if ( MOMZ(k,i,j)*0.0_RP /= 0.0_RP .or. MOMZ(k,i,j) < -200.0_RP .or. MOMZ(k,i,j) >  200.0_RP ) bad = ior( bad, 2 )
          if ( MOMX(k,i,j)*0.0_RP /= 0.0_RP .or. MOMX(k,i,j) < -200.0_RP .or. MOMX(k,i,j) >  200.0_RP ) bad = ior( bad, 4 )
          if ( MOMY(k,i,j)*0.0_RP /= 0.0_RP .or. MOMY(k,i,j) < -200.0_RP .or. MOMY(k,i,j) >  200.0_RP ) bad = ior( bad, 8 )
          if ( RHOT(k,i,j)*0.0_RP /= 0.0_RP .or. RHOT(k,i,j) <    0.0_RP .or. RHOT(k,i,j) > 1000.0_RP ) bad = ior( bad, 16 )
       enddo
       enddo
       enddo
       endif
       call range_report( bad /= 31, bad )
     endif
#else
       call range_report( .false., 0 )
#endif
    endif

    if ( present(force) ) then
       check = force
    else
       check = STATISTICS_checktotal
    end if

    if ( check ) then

       call ATMOS_vars_host_sync
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              DENS(:,:,:), PV_info(I_DENS)%NAME,    & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL  (:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL        ) ! (in)
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                             MOMZ(:,:,:), PV_info(I_MOMZ)%NAME,     & ! (in)
                             ATMOS_GRID_CARTESC_REAL_VOLWXY(:,:,:), & ! (in)
                             ATMOS_GRID_CARTESC_REAL_TOTVOLWXY      ) ! (in)
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              MOMX(:,:,:), PV_info(I_MOMX)%NAME,     & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOLZUY(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOLZUY      ) ! (in)
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              MOMY(:,:,:), PV_info(I_MOMY)%NAME,     & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOLZXV(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOLZXV      ) ! (in)
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              RHOT(:,:,:), PV_info(I_RHOT)%NAME,    & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL  (:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL        ) ! (in)

       do iq = 1, QA
          RHOQ(KS:KE,IS:IE,JS:JE) = DENS(KS:KE,IS:IE,JS:JE) * QTRC(KS:KE,IS:IE,JS:JE,iq)

          call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                                 RHOQ(:,:,:), TRACER_NAME(iq),       & ! (in)
                                 ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                                 ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)
       enddo

       call ATMOS_vars_calc_diagnostics
       call ATMOS_vars_host_sync


       RHOQ(KS:KE,IS:IE,JS:JE) = DENS(KS:KE,IS:IE,JS:JE) * QDRY (KS:KE,IS:IE,JS:JE)
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              RHOQ(:,:,:), 'QDRY',                & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)

       RHOQ(KS:KE,IS:IE,JS:JE) = DENS(KS:KE,IS:IE,JS:JE) * ( 1.0_RP - QDRY (KS:KE,IS:IE,JS:JE) ) ! Qtotal
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              RHOQ(:,:,:), 'QTOT',                & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)


       call ATMOS_vars_get_diagnostic( 'ENGT', WORK3D(:,:,:) )
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              WORK3D(:,:,:), 'ENGT',              & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)
       call ATMOS_vars_get_diagnostic( 'ENGP', WORK3D(:,:,:) )
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              WORK3D(:,:,:), 'ENGP',              & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)
       call ATMOS_vars_get_diagnostic( 'ENGK', WORK3D(:,:,:) )
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              WORK3D(:,:,:), 'ENGK',              & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)
       call ATMOS_vars_get_diagnostic( 'ENGI', WORK3D(:,:,:) )
       call STATISTICS_total( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                              WORK3D(:,:,:), 'ENGI',              & ! (in)
                              ATMOS_GRID_CARTESC_REAL_VOL(:,:,:), & ! (in)
                              ATMOS_GRID_CARTESC_REAL_TOTVOL      ) ! (in)

    end if


    ! CFL condition check
    ! TIME_DTSEC_ATMOS_DYN is not set (0) when time integration is not set up (e.g., pp/init)
    if (       ( ATMOS_DYN_TYPE /= 'OFF' .AND. ATMOS_DYN_TYPE /= 'NONE' )                   &
         .AND. TIME_DTSEC_ATMOS_DYN > 0.0_DP                                                &
         .AND. ( ATMOS_VARS_CHECKCFL_SOFT > 0.0_RP .OR. ATMOS_VARS_CHECKCFL_HARD > 0.0_RP ) ) then
       !$acc data create(WORK) copyin(MOMZ_av, MOMX_av, MOMY_av, DENS_av) async

       !$omp parallel workshare
       !$acc kernels async default(present)
!OCL XFILL
       WORK(:,:,:,:) = 0.0_RP
       !$acc end kernels
       !$omp end parallel workshare

       !$omp parallel do
       !$acc parallel loop async collapse(3) default(present)
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          WORK(k,i,j,1) = 0.5_RP * abs(MOMZ_av(k,i,j)) / ( DENS_av(k+1,i,j) + DENS_av(k,i,j) ) &
                        * TIME_DTSEC_ATMOS_DYN / ( REAL_CZ(k+1,i,j) - REAL_CZ(k,i,j) )
          WORK(k,i,j,3) = 0.5_RP * abs(MOMY_av(k,i,j)) / ( DENS_av(k,i,j+1) + DENS_av(k,i,j) ) &
                        * TIME_DTSEC_ATMOS_DYN * RFDY(j) * MAPF(i,j,2,I_XV)
       enddo
       enddo
       enddo
       if ( PRC_TwoD ) then
          !$omp parallel do
          !$acc parallel loop async collapse(2) default(present)
          do j = JS, JE
          do k = KS, KE
             WORK(k,IS,j,2) = 0.0_RP
          enddo
          enddo
       else
          !$omp parallel do
          !$acc parallel loop async collapse(3) default(present)
          do j = JS, JE
          do i = IS, IE
          do k = KS, KE
             WORK(k,i,j,2) = 0.5_RP * abs(MOMX_av(k,i,j)) / ( DENS_av(k,i+1,j) + DENS_av(k,i,j) ) &
                           * TIME_DTSEC_ATMOS_DYN * RFDX(i) * MAPF(i,j,1,I_UY)
          enddo
          enddo
          enddo
       end if

#ifdef _OPENACC
     if ( queue ) then
       check_cfl = .true. ! the maximum on the GPU (check_queue)
     else
       CFLMAX = 0.0_RP
       !$acc parallel loop collapse(4) default(present) reduction(max:CFLMAX)
       do n = 1, 3
       do j = 1, JA
       do i = 1, IA
       do k = 1, KA
          CFLMAX = max( CFLMAX, WORK(k,i,j,n) )
       enddo
       enddo
       enddo
       enddo
       call cfl_report
     endif
#else
       CFLMAX = maxval( WORK(:,:,:,:) )
       call cfl_report
#endif

       !$acc end data

    endif

#ifdef _OPENACC
    check_pending = queue .and. ( check_range .or. check_cfl )
#ifdef SCALE_CUDA
    if ( check_pending ) call check_queue
#endif
#endif

    return

  contains

    !> Range check of the prognostic variables (VALCHECK) and statistics of W, U, V.
    !> checked: the GPU found invalid values when bad /= 0 (otherwise VALCHECK checks)
    subroutine range_report( checked, bad, stats )
      logical,  intent(in) :: checked
      integer,  intent(in) :: bad
      real(RP), intent(in), optional :: stats(4,3) !< maximum, its index, minimum, its index of W, U, V (check_queue)

      real(RP) :: statval_l(3,2)
      integer  :: statidx_l(3,3,2), iv, m, L, nk, ni

      if ( .not. checked .or. bad /= 0 ) then
         call VALCHECK( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                        DENS(:,:,:),    0.0_RP,    2.0_RP, PV_info(I_DENS)%NAME, __FILE__, __LINE__ )
         call VALCHECK( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                        MOMZ(:,:,:), -200.0_RP,  200.0_RP, PV_info(I_MOMZ)%NAME, __FILE__, __LINE__ )
         call VALCHECK( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                        MOMX(:,:,:), -200.0_RP,  200.0_RP, PV_info(I_MOMX)%NAME, __FILE__, __LINE__ )
         call VALCHECK( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                        MOMY(:,:,:), -200.0_RP,  200.0_RP, PV_info(I_MOMY)%NAME, __FILE__, __LINE__ )
         call VALCHECK( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                        RHOT(:,:,:),    0.0_RP, 1000.0_RP, PV_info(I_RHOT)%NAME, __FILE__, __LINE__ )
         if ( checked ) then ! the values changed after the check
            LOG_ERROR("ATMOS_vars_check",*) 'invalid values after the dynamics (DENS 1, MOMZ 2, MOMX 4, MOMY 8, RHOT 16): ', bad
            call PRC_abort
         endif
      endif

      WNAME(1) = "W"
      WNAME(2) = "U"
      WNAME(3) = "V"

#ifdef _OPENACC
      if ( present(stats) ) then
         nk = KE - KS + 1
         ni = IE - IS + 1
         do iv = 1, 3
         do m = 1, 2
            statval_l(iv,m) = stats(2*m-1,iv)
            L = nint( stats(2*m,iv) )
            statidx_l(1,iv,m) = KS + mod( L, nk )
            statidx_l(2,iv,m) = IS + mod( L / nk, ni )
            statidx_l(3,iv,m) = JS + L / ( nk * ni )
         enddo
         enddo
         call STATISTICS_detail_report( 3, WNAME(:), statval_l(:,:), statidx_l(:,:,:) )
         return
      endif
#endif

      !$omp parallel workshare
!OCL XFILL
      WORK(:,:,:,1) = W(:,:,:)
!OCL XFILL
      WORK(:,:,:,2) = U(:,:,:)
!OCL XFILL
      WORK(:,:,:,3) = V(:,:,:)
      !$omp end parallel workshare

      call STATISTICS_detail( KA, KS, KE, IA, IS, IE, JA, JS, JE, 3, &
                              WNAME(:), WORK(:,:,:,:)                )

      return
    end subroutine range_report

    !> Courant number limits (CFLMAX, WORK on the GPU in the GPU build)
    subroutine cfl_report

#ifdef _OPENACC
      if (      ( ATMOS_VARS_CHECKCFL_HARD > 0.0_RP .AND. CFLMAX > ATMOS_VARS_CHECKCFL_HARD ) &
           .or. ( ATMOS_VARS_CHECKCFL_SOFT > 0.0_RP .AND. CFLMAX > ATMOS_VARS_CHECKCFL_SOFT ) ) then
         !$acc update host(WORK)
      end if
#endif

      if ( ATMOS_VARS_CHECKCFL_HARD > 0.0_RP .AND. CFLMAX > ATMOS_VARS_CHECKCFL_HARD ) then
         LOG_INFO("ATMOS_vars_check",*) "Courant number =", CFLMAX, " exceeded the hard limit =", ATMOS_VARS_CHECKCFL_HARD
         LOG_ERROR("ATMOS_vars_check",*)                     "Courant number =", CFLMAX, " exceeded the hard limit =", ATMOS_VARS_CHECKCFL_HARD
         LOG_ERROR_CONT(*)                     "Rank =", PRC_myrank
         LOG_ERROR_CONT(*)                     "Please set ATMOS_VARS_CHECKCFL_HARD in the namelist PARAM_ATMOS_VARS when you want to change the limit."

         WNAME(1) = "Courant num. Z"
         WNAME(2) = "Courant num. X"
         WNAME(3) = "Courant num. Y"
         call STATISTICS_detail( KA, KS, KE, IA, IS, IE, JA, JS, JE, 3, &
                                 WNAME(:), WORK(:,:,:,:),               &
                                 local=.true.                           )

         call PRC_abort
      endif

      if ( ATMOS_VARS_CHECKCFL_SOFT > 0.0_RP .AND. CFLMAX > ATMOS_VARS_CHECKCFL_SOFT ) then
         LOG_INFO("ATMOS_vars_check",*) "Courant number =", CFLMAX, " exceeded the soft limit =", ATMOS_VARS_CHECKCFL_SOFT
         LOG_ERROR("ATMOS_vars_check",*)                     "Courant number =", CFLMAX, " exceeded the soft limit =", ATMOS_VARS_CHECKCFL_SOFT
         LOG_ERROR_CONT(*)                     "Rank =", PRC_myrank

         WNAME(1) = "Courant num. Z"
         WNAME(2) = "Courant num. X"
         WNAME(3) = "Courant num. Y"
         call STATISTICS_detail( KA, KS, KE, IA, IS, IE, JA, JS, JE, 3, &
                                 WNAME(:), WORK(:,:,:,:),               &
                                 local=.true.                           )
      endif

      return
    end subroutine cfl_report

#ifdef SCALE_CUDA
    !> The checks of this call on the GPU, in one kernel (no wait; see report_pending)
    subroutine check_queue
      use iso_c_binding, only: c_intptr_t, c_loc, c_long_long
      use openacc, only: acc_get_cuda_stream, acc_async_noval
      integer(c_intptr_t)  :: sa(3), ra(5), ca
      real(RP)             :: lo(5), hi(5)
      integer              :: ns, nr
      integer(c_long_long) :: nc

      lo = (/ 0.0_RP, -200.0_RP, -200.0_RP, -200.0_RP,    0.0_RP /)
      hi = (/ 2.0_RP,  200.0_RP,  200.0_RP,  200.0_RP, 1000.0_RP /)
      ns = 0
      nr = 0
      nc = 0
      if ( check_range ) then
         ns = 3
         nr = 5
      endif
      if ( check_cfl ) nc = int( KA, c_long_long ) * IA * JA * 3
      !$acc host_data use_device(W, U, V, DENS, MOMZ, MOMX, MOMY, RHOT, WORK)
      sa(1) = transfer( c_loc(W(1,1,1)), sa(1) )
      sa(2) = transfer( c_loc(U(1,1,1)), sa(2) )
      sa(3) = transfer( c_loc(V(1,1,1)), sa(3) )
      ra(1) = transfer( c_loc(DENS(1,1,1)), ra(1) )
      ra(2) = transfer( c_loc(MOMZ(1,1,1)), ra(2) )
      ra(3) = transfer( c_loc(MOMX(1,1,1)), ra(3) )
      ra(4) = transfer( c_loc(MOMY(1,1,1)), ra(4) )
      ra(5) = transfer( c_loc(RHOT(1,1,1)), ra(5) )
      ca    = transfer( c_loc(WORK(1,1,1,1)), ca )
      !$acc end host_data
      call statistics_check_cuda( ns, sa, nr, ra, lo, hi, ca, nc, KA, IA, KS, KE, IS, IE, JS, JE, &
                                  acc_get_cuda_stream(acc_async_noval) )

      return
    end subroutine check_queue

    !> Evaluate the checks queued by the last call without force
    subroutine report_pending
      real(RP) :: out(4*3+5+1)
      integer  :: m

      if ( .not. check_pending ) return
      check_pending = .false.
      call statistics_check_get( out ) ! waits for the dynamics and the checks only
      if ( check_range ) then
         check_bad = 0
         do m = 1, 5
            if ( out(12+m) /= 0.0_RP ) check_bad = ior( check_bad, 2**(m-1) )
         enddo
         call range_report( .true., check_bad, stats=out(1:12) )
      endif
      if ( check_cfl ) then
         if ( check_range ) then
            CFLMAX = out(18)
         else
            CFLMAX = out(1)
         endif
         call cfl_report
      endif

      return
    end subroutine report_pending
#endif

  end subroutine ATMOS_vars_check

  !-----------------------------------------------------------------------------
  !> Calc diagnostic variables
  subroutine ATMOS_vars_calc_diagnostics
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ, &
       REAL_FZ => ATMOS_GRID_CARTESC_REAL_FZ
    use scale_atmos_thermodyn, only: &
       ATMOS_THERMODYN_specific_heat
    use scale_atmos_diagnostic, only: &
       ATMOS_DIAGNOSTIC_get_therm_rhot, &
       ATMOS_DIAGNOSTIC_get_phyd
    use scale_atmos_diagnostic_cartesC, only: &
       ATMOS_DIAGNOSTIC_CARTESC_get_vel
    use scale_prc_cartesC, only: &
       PRC_NUM_Z, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_comm_cartesC, only: &
       COMM_vars8, &
       COMM_wait, &
       COMM_vars8_multi, &
       COMM_wait_multi
    use scale_atmos_hydrometeor, only: &
       N_HYD
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_get_diagnostic, &
       ATMOS_PHY_MP_vars_reset_diagnostics
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_reset_diagnostics
    use mod_atmos_admin, only: &
       ATMOS_PHY_MP_TYPE, &
       ATMOS_sw_phy_mp
    implicit none

    logical :: BND_D, BND_U
    integer :: KKS, KKE
    integer :: iq

    call PROF_rapstart('ATM_Diag', 1)

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    ! the diagnostics are computed on the GPU; the halo exchange of W, U, V runs on the device copies
    !$acc data copyin(DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av) &
    !$acc      copy(Qdry, Rtot, CVtot, CPtot, W, U, V, POTT, TEMP, PRES, EXNER, PHYD, PHYDH) async

    call ATMOS_THERMODYN_specific_heat( &
         KA, KKS, KKE, IA, 1, IA, JA, 1, JA, QA, &
         QTRC_av(:,:,:,:),                                        & ! (in)
         TRACER_MASS(:), TRACER_R(:), TRACER_CV(:), TRACER_CP(:), & ! (in)
         Qdry(:,:,:), Rtot(:,:,:), CVtot(:,:,:), CPtot(:,:,:)     ) ! (out)

    call ATMOS_DIAGNOSTIC_CARTESC_get_vel( &
         KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
         DENS_av(:,:,:), MOMZ_av(:,:,:), MOMX_av(:,:,:), MOMY_av(:,:,:), & ! (in)
         W(:,:,:), U(:,:,:), V(:,:,:)                                    ) ! (out)

    if ( ATMOS_sw_phy_mp ) then
       select case ( ATMOS_PHY_MP_TYPE )
       case ( 'SDM' )

       case default
          call COMM_vars8_multi( (/ 1, 2, 3 /), W, U, V )
          call COMM_wait_multi ( (/ 1, 2, 3 /), W, U, V, FILL_BND=.false. )
       endselect
    endif

    call ATMOS_DIAGNOSTIC_get_therm_rhot( &
         KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
         DENS_av(:,:,:), RHOT_av(:,:,:),                     & ! (in)
         Rtot(:,:,:), CVtot(:,:,:), CPtot(:,:,:),            & ! (in)
         POTT(:,:,:), TEMP(:,:,:), PRES(:,:,:), EXNER(:,:,:) ) ! (out)

    if( PRC_NUM_Z == 1 ) then
    call ATMOS_DIAGNOSTIC_get_phyd( &
         KA, KS, KE, IA, 1, IA, JA, 1, JA, &
         DENS_av(:,:,:), PRES(:,:,:),    & ! (in)
         REAL_CZ(:,:,:), REAL_FZ(:,:,:), & ! (in)
         PHYD(:,:,:), PHYDH(:,:,:)       ) ! (out)

    endif

    !$acc end data

    call ATMOS_PHY_MP_vars_reset_diagnostics
    call ATMOS_PHY_AE_vars_reset_diagnostics

    if ( moist ) then
       call ATMOS_PHY_MP_vars_get_diagnostic( &
            DENS_av(:,:,:), TEMP(:,:,:), QTRC_av(:,:,:,:), & ! (in)
            Qe=Qe(:,:,:,:)                                 ) ! (out)
    end if

    ! reset diagnostic variables
    DV_calculated(:) = .false.

    call PROF_rapend('ATM_Diag', 1)

    return
  end subroutine ATMOS_vars_calc_diagnostics

  !-----------------------------------------------------------------------------
  !> get diagnostic variable 3D
  recursive subroutine ATMOS_vars_get_diagnostic_3D( &
       vname, &
       var )
    use scale_const, only: &
       GRAV  => CONST_GRAV,  &
       Rvap  => CONST_Rvap,  &
       CPdry => CONST_CPdry, &
       CVdry => CONST_CVdry
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_NUM_Z, &
       PRC_TwoD, &
       PRC_D, &
       PRC_U, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_atmos_grid_cartesC, only: &
       RCDX => ATMOS_GRID_CARTESC_RCDX, &
       RCDY => ATMOS_GRID_CARTESC_RCDY
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ, &
       REAL_FZ => ATMOS_GRID_CARTESC_REAL_FZ, &
       F2H     => ATMOS_GRID_CARTESC_REAL_F2H
    use scale_atmos_grid_cartesC_metric, only: &
       ROTC => ATMOS_GRID_CARTESC_METRIC_ROTC
    use scale_comm_cartesC, only: &
       COMM_vars,  &
       COMM_vars8, &
       COMM_wait
    use scale_atmos_hydrometeor, only: &
       LHVc => LHV, &
       LHFc => LHF, &
       ATMOS_HYDROMETEOR_LHV, &
       ATMOS_HYDROMETEOR_LHF, &
       ATMOS_HYDROMETEOR_LHS
    use scale_atmos_saturation, only: &
       ATMOS_SATURATION_dens2qsat_all, &
       ATMOS_SATURATION_psat_all, &
       ATMOS_SATURATION_psat_liq, &
       ATMOS_SATURATION_psat_ice, &
       ATMOS_SATURATION_tdew_liq, &
       ATMOS_SATURATION_pote
    use scale_atmos_diagnostic, only: &
       ATMOS_DIAGNOSTIC_get_potv, &
       ATMOS_DIAGNOSTIC_get_teml, &
       ATMOS_DIAGNOSTIC_get_n2
    implicit none
    character(len=*), intent(in)  :: vname
    real(RP),         intent(out) :: var(:,:,:)

    real(RP) :: UH  (KA,IA,JA)
    real(RP) :: VH  (KA,IA,JA)

    real(RP) :: WORK(KA,IA,JA)

    logical :: BND_D, BND_U
    integer :: KKS, KKE
    integer :: k, i, j, iq
    logical :: recv_dir(26)

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    select case ( vname )
    case ( 'W' )
       var(:,:,:) = W(:,:,:)

    case ( 'U' )
       var(:,:,:) = U(:,:,:)

    case ( 'V' )
       var(:,:,:) = V(:,:,:)

    case ( 'PT' )
       var(:,:,:) = POTT(:,:,:)

    case ( 'T' )
       var(:,:,:) = TEMP(:,:,:)

    case ( 'EXNER' )
       var(:,:,:) = EXNER(:,:,:)

    case ( 'PHYD' )
       var(:,:,:) = PHYD(:,:,:)

    case ( 'QDRY' )
       var(:,:,:) = QDRY(:,:,:)

    case ( 'RTOT' )
       var(:,:,:) = RTOT(:,:,:)

    case ( 'CVTOT' )
       var(:,:,:) = CVTOT(:,:,:)

    case ( 'CPTOT' )
       var(:,:,:) = CPTOT(:,:,:)

    case ( 'LHV' )
       if ( .not. DV_calculated(I_LHV) ) then
          call allocate_3D( LHV )
          call ATMOS_HYDROMETEOR_LHV( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), & ! (in)
               LHV(:,:,:)   ) ! (out)
          DV_calculated(I_LHV) = .true.
       end if
       var(KKS:KKE,:,:) = LHV(KKS:KKE,:,:)

    case ( 'LHS' )
       if ( .not. DV_calculated(I_LHS) ) then
          call allocate_3D( LHS )
          call ATMOS_HYDROMETEOR_LHS( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), & ! (in)
               LHS(:,:,:)   ) ! (out)
          DV_calculated(I_LHS) = .true.
       end if
       var(KKS:KKE,:,:) = LHS(KKS:KKE,:,:)

    case ( 'LHF' )
       if ( .not. DV_calculated(I_LHF) ) then
          call allocate_3D( LHF )
          call ATMOS_HYDROMETEOR_LHF( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), & ! (in)
               LHF(:,:,:)   ) ! (out)
          DV_calculated(I_LHF) = .true.
       end if
       var(KKS:KKE,:,:) = LHF(KKS:KKE,:,:)

    case ( 'POTV' )
       if ( .not. DV_calculated(I_POTV) ) then
          call allocate_3D( POTV )
          call ATMOS_DIAGNOSTIC_get_potv( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               POTT(:,:,:), Rtot(:,:,:), & ! (in)
               POTV(:,:,:)               ) ! (out)
          DV_calculated(I_POTV) = .true.
       end if
       var(KKS:KKE,:,:) = POTV(KKS:KKE,:,:)

    case ( 'TEML' )
       if ( .not. DV_calculated(I_TEML) ) then
          call allocate_3D( TEML )
          call ATMOS_vars_get_diagnostic( 'LHV', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'LHS', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'QLIQ', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'QICE', WORK3D(:,:,:) )
          call ATMOS_DIAGNOSTIC_get_teml( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), LHV(:,:,:), LHS(:,:,:), & ! (in)
               QC(:,:,:), QI(:,:,:), CPtot(:,:,:),  & ! (in)
               TEML(:,:,:)                          ) ! (out)
          DV_calculated(I_TEML) = .true.
       end if
       var(KKS:KKE,:,:) = TEML(KKS:KKE,:,:)

    case ( 'POTL' )
       if ( .not. DV_calculated(I_POTL) ) then
          call allocate_3D( POTL )
          call ATMOS_vars_get_diagnostic( 'TEML', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(POTL,TEML,EXNER) &
          !$omp shared(KKS,KKE,IA,JA)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             POTL(k,i,j) = TEML(k,i,j) / EXNER(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_POTL) = .true.
       end if
       var(KS:KE,:,:) = POTL(KS:KE,:,:)

    case ( 'POTE' )
       if ( .not. DV_calculated(I_POTE) ) then
          call allocate_3D( POTE )
          call ATMOS_SATURATION_pote( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               DENS(:,:,:), POTT(:,:,:), TEMP(:,:,:), QV(:,:,:), & ! [IN]
               POTE(:,:,:)                                       ) ! [OUT]
       end if
       var(KKS:KKE,:,:) = POTE(KKS:KKE,:,:)
    case ( 'QTOT' )
       if ( .not. DV_calculated(I_QTOT) ) then
          call allocate_3D( QTOT )
          if ( moist ) then
             call ATMOS_vars_get_diagnostic( 'QHYD', WORK3D(:,:,:) )
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(QTOT,QV,QHYD) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                QTOT(k,i,j) = QV(k,i,j) + QHYD(k,i,j)
             enddo
             enddo
             enddo
          else
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(QTOT) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                QTOT(k,i,j) = 0.0_RP
             enddo
             enddo
             enddo
          end if
          DV_calculated(I_QTOT) = .true.
       end if
       var(KKS:KKE,:,:) = QTOT(KKS:KKE,:,:)

    case ( 'QHYD' )
       if ( .not. DV_calculated(I_QHYD) ) then
          call allocate_3D( QHYD )
          if ( moist ) then
             call ATMOS_vars_get_diagnostic( 'QLIQ', WORK3D(:,:,:) )
             call ATMOS_vars_get_diagnostic( 'QICE', WORK3D(:,:,:) )
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(QHYD,QLIQ,QICE) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                QHYD(k,i,j) = QLIQ(k,i,j) + QICE(k,i,j)
             enddo
             enddo
             enddo
          else
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(QHYD) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                QHYD(k,i,j) = 0.0_RP
             enddo
             enddo
             enddo
          end if
          DV_calculated(I_QHYD) = .true.
       end if
       var(KKS:KKE,:,:) = QHYD(KKS:KKE,:,:)

    case ( 'QLIQ' )
       if ( .not. DV_calculated(I_QLIQ) ) then
          call allocate_3D( QLIQ )
!OCL XFILL
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(QLIQ,QC,QR) &
          !$omp shared(KKS,KKE,IA,JA)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             QLIQ(k,i,j) = QC(k,i,j) + QR(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_QLIQ) = .true.
       end if
       var(KKS:KKE,:,:) = QLIQ(KKS:KKE,:,:)

    case ( 'QICE' )
       if ( .not. DV_calculated(I_QICE) ) then
          call allocate_3D( QICE )
!OCL XFILL
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(QICE,QI,QS,QG,QH) &
          !$omp shared(KKS,KKE,IA,JA)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             QICE(k,i,j) = QI(k,i,j) + QS(k,i,j) + QG(k,i,j) + QH(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_QICE) = .true.
       end if
       var(KKS:KKE,:,:) = QICE(KKS:KKE,:,:)

    case ( 'QSAT' )
       if ( .not. DV_calculated(I_QSAT) ) then
          call allocate_3D( QSAT )
          call ATMOS_SATURATION_dens2qsat_all( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), DENS_av(:,:,:), & ! (in)
               QSAT(:,:,:)                  ) ! (out)
          DV_calculated(I_QSAT) = .true.
       end if
       var(KKS:KKE,:,:) = QSAT(KKS:KKE,:,:)

    case ( 'RHA' )
       if ( .not. DV_calculated(I_RHA) ) then
          call allocate_3D( RHA )
          if ( moist ) then
             call ATMOS_SATURATION_psat_all( &
               KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
               TEMP(:,:,:), & ! (in)
               WORK(:,:,:)  ) ! (out)
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHA,DENS_av,QV,WORK,TEMP) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHA(k,i,j) = DENS_av(k,i,j) * QV(k,i,j) &
                           / WORK(k,i,j) * Rvap * TEMP(k,i,j) &
                           * 100.0_RP
             enddo
             enddo
             enddo
          else
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHA) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHA(k,i,j) = 0.0_RP
             enddo
             enddo
             enddo
          end if
          DV_calculated(I_RHA) = .true.
       end if
       var(KKS:KKE,:,:) = RHA(KKS:KKE,:,:)

    case ( 'RHL', 'RH' )
       if ( .not. DV_calculated(I_RHL) ) then
          call allocate_3D( RHL )
          if ( moist ) then
             call ATMOS_SATURATION_psat_liq( &
                  KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
                  TEMP(:,:,:), & ! (in)
                  WORK(:,:,:)  ) ! (out)
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHL,DENS_av,QV,WORK,TEMP) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHL(k,i,j) = DENS_av(k,i,j) * QV(k,i,j) &
                           / WORK(k,i,j) * Rvap * TEMP(k,i,j) &
                           * 100.0_RP
             enddo
             enddo
             enddo
          else
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHL) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHL(k,i,j) = 0.0_RP
             enddo
             enddo
             enddo
          end if
          DV_calculated(I_RHL) = .true.
       end if
       var(KS:KE,:,:) = RHL(KS:KE,:,:)

    case ( 'RHI' )
       if ( .not. DV_calculated(I_RHI) ) then
          call allocate_3D( RHI )
          if ( moist ) then
             call ATMOS_SATURATION_psat_ice( &
                  KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
                  TEMP(:,:,:), & ! (int)
                  WORK(:,:,:)  ) ! (out)
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHI,DENS_av,QV,WORK,TEMP) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHI(k,i,j) = DENS_av(k,i,j) * QV(k,i,j) &
                           / WORK(k,i,j) * Rvap * TEMP(k,i,j) &
                           * 100.0_RP
             enddo
             enddo
             enddo
          else
!OCL XFILL
             !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
             !$omp private(i,j,k) &
             !$omp shared(RHI) &
             !$omp shared(KKS,KKE,IA,JA)
             do j = 1, JA
             do i = 1, IA
             do k = KKS, KKE
                RHI(k,i,j) = 0.0_RP
             enddo
             enddo
             enddo
          end if
          DV_calculated(I_RHI) = .true.
       end if
       var(KKS:KKE,:,:) = RHI(KKS:KKE,:,:)

    case ( 'VOR' )
       if ( .not. DV_calculated(I_VOR) ) then
          call allocate_3D( VOR )
          !!!  to move to grid !!!
          ! at x, v, layer
          ! at u, y, layer
          if ( PRC_TwoD ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
!OCL XFILL
             do j = 1, JA-1
             do k = KS, KE
                UH(k,IS,j) = ( MOMX_av(k,IS,j) + MOMX_av(k,IS,j+1) ) &
                           / ( DENS_av(k,IS,j) + DENS_av(k,IS,j+1) )
             enddo
             enddo
             !$omp parallel do private(j,k) OMP_SCHEDULE_
!OCL XFILL
             do j = 2, JA-1
             do k = KS, KE
                VOR(k,IS,j) = - ( UH(k,IS,j) - UH(k,IS,j-1) ) * RCDY(j)
             enddo
             enddo
             !$omp parallel do private(k) OMP_SCHEDULE_
             do k = KS, KE
                VOR(k,IS,1 ) = VOR(k,IS,2   )
                VOR(k,IS,JA) = VOR(k,IS,JA-1)
             enddo
          else
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
             do j = 1, JA-1
             do i = 2, IA
             do k = KS, KE
                UH(k,i,j) = 0.5_RP * ( MOMX_av(k,i  ,j) + MOMX_av(k,i  ,j+1) &
                                     + MOMX_av(k,i-1,j) + MOMX_av(k,i-1,j+1) ) &
                          / ( DENS_av(k,i,j) + DENS_av(k,i,j+1) )
             enddo
             enddo
             enddo
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
             do j = 2, JA
             do i = 1, IA-1
             do k = KS, KE
                VH(k,i,j) = 0.5_RP * ( MOMY_av(k,i,j  ) + MOMY_av(k,i+1,j  ) &
                                     + MOMY_av(k,i,j-1) + MOMY_av(k,i+1,j-1) ) &
                          / ( DENS_av(k,i,j) + DENS_av(k,i+1,j) )
             enddo
             enddo
             enddo
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
             do j = 2, JA-1
             do i = 2, IA-1
             do k = KS, KE
                VOR(k,i,j) = ( VH(k,i,j  ) - VH(k,i-1,j  ) ) * RCDX(i) &
                           - ( UH(k,i  ,j) - UH(k,i  ,j-1) ) * RCDY(j)
             enddo
             enddo
             enddo
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             do j = 1, JA
             do k = KS, KE
                VOR(k,1 ,j) = VOR(k,2   ,j)
                VOR(k,IA,j) = VOR(k,IA-1,j)
             enddo
             enddo
             !$omp parallel do private(i,k) OMP_SCHEDULE_
             do i = 1, IA
             do k = KS, KE
                VOR(k,i,1 ) = VOR(k,i,2   )
                VOR(k,i,JA) = VOR(k,i,JA-1)
             enddo
             enddo
          end if
          DV_calculated(I_VOR) = .true.
       end if
       call COMM_vars8( VOR(:,:,:), 1 )
       call COMM_wait ( VOR(:,:,:), 1, .false. )
       var(KKS:KKE,:,:) = VOR(KKS:KKE,:,:)

    case ( 'DIV' )
       if ( .not. DV_calculated(I_DIV) ) then
          call allocate_3D( DIV )
          call ATMOS_vars_get_diagnostic( 'HDIV', WORK3D(:,:,:) )
          !!!! to move to grid !!!!
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
          do j = 1, JA
          do i = 1, IA
          do k = KS, KE
             DIV(k,i,j) = ( MOMZ_av(k,i,j) - MOMZ_av(k-1,i  ,j  ) ) / ( REAL_FZ(k,i,j)-REAL_FZ(k-1,i,j) ) &
                        + HDIV(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_DIV) = .true.
       end if
       var(KS:KE,:,:) = DIV(KS:KE,:,:)

    case ( 'HDIV' )
       if ( .not. DV_calculated(I_HDIV) ) then
          call allocate_3D( HDIV )
          !!!! to move to grid !!!!
          if ( PRC_TwoD ) then
             !$omp parallel do private(j,k) OMP_SCHEDULE_
!OCL XFILL
             do j = 2, JA
             do k = KS, KE
                HDIV(k,IS,j) = ( MOMY_av(k,IS,j) - MOMY_av(k  ,IS,j-1) ) * RCDY(j)
             enddo
             enddo
             !$omp parallel do private(k) OMP_SCHEDULE_
             do k = KS, KE
                HDIV(k,IS,1) = HDIV(k,IS,2)
             enddo
          else
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
             do j = 2, JA
             do i = 2, IA
             do k = KS, KE
                HDIV(k,i,j) = ( MOMX_av(k,i,j) - MOMX_av(k  ,i-1,j  ) ) * RCDX(i) &
                            + ( MOMY_av(k,i,j) - MOMY_av(k  ,i  ,j-1) ) * RCDY(j)
             enddo
             enddo
             enddo
             !$omp parallel do private(i,k) OMP_SCHEDULE_
             do i = 1, IA
             do k = KS, KE
                HDIV(k,i,1) = HDIV(k,i,2)
             enddo
             enddo
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             do j = 1, JA
             do k = KS, KE
                HDIV(k,1,j) = HDIV(k,2,j)
             enddo
             enddo
          end if
          call COMM_vars8( HDIV(:,:,:), 1 )
          call COMM_wait ( HDIV(:,:,:), 1, .false. )
          DV_calculated(I_HDIV) = .true.
       end if
       var(KS:KE,:,:) = HDIV(KS:KE,:,:)

    case ( 'Uabs' )
       if ( .not. DV_calculated(I_Uabs) ) then
          call allocate_3D( Uabs )
!OCL XFILL
          !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             Uabs(k,i,j) = sqrt( W(k,i,j)**2 + U(k,i,j)**2 + V(k,i,j)**2 )
          enddo
          enddo
          enddo
          DV_calculated(I_Uabs) = .true.
       end if
       var(KKS:KKE,:,:) = Uabs(KKS:KKE,:,:)

    case ( 'N2' )
       if ( .not. DV_calculated(I_N2) ) then
          call allocate_3D( N2 )
          ! N2 is computed on the GPU and kept there; a host caller gets a host copy below
#ifdef _OPENACC
          if ( .not. acc_is_present(N2) ) then
             !$acc enter data create(N2)
          end if
#endif
          call ATMOS_DIAGNOSTIC_get_n2( &
               KA, KS, KE, IA, 1, IA, JA, 1, JA, &
               POTT(:,:,:), Rtot(:,:,:),         & !(in)
               REAL_CZ(:,:,:), REAL_FZ(:,:,:),   & !(in)
               F2H(:,:,:,:),                     & !(in)
               BND_D, BND_U, & ! (in)
               N2(:,:,:)                         ) ! (out)
          if ( PRC_NUM_Z > 1 ) then ! exchange with the vertical neighbours
             recv_dir = .false.
             recv_dir(PRC_D) = .true.
             recv_dir(PRC_U) = .true.
             call COMM_vars ( N2(:,:,:), 1,          gid=gid, recv_dir = recv_dir )
             call COMM_wait ( N2(:,:,:), 1, .false., gid=gid, recv_dir = recv_dir )
          end if
          DV_calculated(I_N2) = .true.
       end if
#ifdef _OPENACC
       if ( acc_is_present(var) ) then
          !$acc kernels async default(present)
          var(KKS:KKE,:,:) = N2(KKS:KKE,:,:)
          !$acc end kernels
       else
          !$acc update host(N2)
          var(KKS:KKE,:,:) = N2(KKS:KKE,:,:)
       end if
#else
       var(KKS:KKE,:,:) = N2(KKS:KKE,:,:)
#endif

    case ( 'MSE' )
       if ( .not. DV_calculated(I_MSE) ) then
          call allocate_3D( MSE )
          call ATMOS_vars_get_diagnostic( 'LHV', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KS, KE
             MSE(k,i,j) = CPTOT(k,i,j) * TEMP(k,i,j)                    &
                        + GRAV * ( REAL_CZ(k,i,j) - REAL_FZ(KS-1,i,j) ) &
                        + LHV(k,i,j) * QV(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_MSE) = .true.
       end if
       var(KS:KE,:,:) = MSE(KS:KE,:,:)

    case ( 'TDEW' )
       if ( .not. DV_calculated(I_TDEW) ) then
          call allocate_3D( TDEW )
          call ATMOS_SATURATION_tdew_liq( KA, KKS, KKE, IA, 1, IA, JA, 1, JA, &
                                          DENS(:,:,:), TEMP(:,:,:), QV(:,:,:), & ! [IN]
                                          TDEW(:,:,:)                          ) ! [OUT]
          DV_calculated(I_TDEW) = .true.
       end if
       var(KKS:KKE,:,:) = TDEW(KKS:KKE,:,:)

    case ( 'ENGP' )
       if ( .not. DV_calculated(I_ENGP) ) then
          call allocate_3D( ENGP )
          !$omp parallel do private(k,i,j) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             ENGP(k,i,j) = DENS_av(k,i,j) * GRAV * REAL_CZ(k,i,j)
          end do
          end do
          end do
          DV_calculated(I_ENGP) = .true.
       end if
       var(KKS:KKE,:,:) = ENGP(KKS:KKE,:,:)

    case ( 'ENGK' )
       if ( .not. DV_calculated(I_ENGK) ) then
          call allocate_3D( ENGK )
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             ENGK(k,i,j) = 0.5_RP * DENS_av(k,i,j) &
                         * ( W(k,i,j)**2 + U(k,i,j)**2 + V(k,i,j)**2 )
          end do
          end do
          end do
             DV_calculated(I_ENGK) = .true.
       end if
       var(KKS:KKE,:,:) = ENGK(KKS:KKE,:,:)

    case ( 'ENGI' )
       if ( .not. DV_calculated(I_ENGI) ) then
          call allocate_3D( ENGI )
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             ENGI(k,i,j) = DENS_av(k,i,j) * QDRY(k,i,j) * TEMP(k,i,j) * CVdry
             do iq = 1, QA
                ENGI(k,i,j) = ENGI(k,i,j) &
                            + DENS_av(k,i,j) * QTRC_av(k,i,j,iq) * ( TEMP(k,i,j) * TRACER_CV(iq) + TRACER_ENGI0(iq) )
             enddo
          end do
          end do
          end do
          DV_calculated(I_ENGI) = .true.
       end if
       var(KKS:KKE,:,:) = ENGI(KKS:KKE,:,:)

    case ( 'ENGT' )
       if ( .not. DV_calculated(I_ENGT) ) then
          call allocate_3D( ENGT )
          call ATMOS_vars_get_diagnostic( 'ENGP', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'ENGK', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'ENGI', WORK3D(:,:,:) )
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             ENGT(k,i,j) = ENGP(k,i,j) + ENGK(k,i,j) + ENGI(k,i,j)
          enddo
          enddo
          enddo
          DV_calculated(I_ENGT) = .true.
       end if
       var(KKS:KKE,:,:) = ENGT(KKS:KKE,:,:)

    case ( 'DENS_PRIM' )
       if ( .not. DV_calculated(I_DENS_PRIM) ) then
          call allocate_3D( DENS_PRIM )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             DENS_PRIM(k,i,j) = DENS_av(k,i,j) - DENS_MEAN(k)
          enddo
          enddo
          enddo
          DV_calculated(I_DENS_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = DENS_PRIM(KKS:KKE,:,:)

    case ( 'W_PRIM' )
       if ( .not. DV_calculated(I_W_PRIM) ) then
          call allocate_3D( W_PRIM )
          call ATMOS_vars_get_diagnostic( 'W_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             W_PRIM(k,i,j) = W(k,i,j) - W_MEAN(k)
          enddo
          enddo
          enddo
          DV_calculated(I_W_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = W_PRIM(KKS:KKE,:,:)

    case ( 'U_PRIM' )
       if ( .not. DV_calculated(I_U_PRIM) ) then
          call allocate_3D( U_PRIM )
          call ATMOS_vars_get_diagnostic( 'U_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             U_PRIM(k,i,j) = U(k,i,j) - U_MEAN(k)
          enddo
          enddo
          enddo
          DV_calculated(I_U_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = U_PRIM(KKS:KKE,:,:)

    case ( 'V_PRIM' )
       if ( .not. DV_calculated(I_V_PRIM) ) then
          call allocate_3D( V_PRIM )
          call ATMOS_vars_get_diagnostic( 'V_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             V_PRIM(k,i,j) = V(k,i,j) - V_MEAN(k)
          enddo
          enddo
          enddo
          DV_calculated(I_V_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = V_PRIM(KKS:KKE,:,:)

    case ( 'PT_PRIM' )
       if ( .not. DV_calculated(I_PT_PRIM) ) then
          call allocate_3D( PT_PRIM )
          call ATMOS_vars_get_diagnostic( 'PT_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             PT_PRIM(k,i,j) = POTT(k,i,j) - PT_MEAN(k)
          enddo
          enddo
          enddo
          DV_calculated(I_PT_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = PT_PRIM(KKS:KKE,:,:)

    case ( 'W_PRIM2' )
       if ( .not. DV_calculated(I_W_PRIM2) ) then
          call allocate_3D( W_PRIM2 )
          call ATMOS_vars_get_diagnostic( 'W_PRIM', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             W_PRIM2(k,i,j) = W_PRIM(k,i,j)**2
          enddo
          enddo
          enddo
          DV_calculated(I_W_PRIM2) = .true.
       end if
       var(KKS:KKE,:,:) = W_PRIM2(KKS:KKE,:,:)

    case ( 'PT_W_PRIM' )
       if ( .not. DV_calculated(I_PT_W_PRIM) ) then
          call allocate_3D( PT_W_PRIM )
          call ATMOS_vars_get_diagnostic( 'W_PRIM',  WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'PT_PRIM', WORK3D(:,:,:) )
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             PT_W_PRIM(k,i,j) = W_PRIM(k,i,j) * PT_PRIM(k,i,j) * DENS_av(k,i,j) * CPdry
          enddo
          enddo
          enddo
          DV_calculated(I_PT_W_PRIM) = .true.
       end if
       var(KKS:KKE,:,:) = PT_W_PRIM(KKS:KKE,:,:)

    case ( 'W_PRIM3' )
       if ( .not. DV_calculated(I_W_PRIM3) ) then
          call allocate_3D( W_PRIM3 )
          call ATMOS_vars_get_diagnostic( 'W_PRIM', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             W_PRIM3(k,i,j) = W_PRIM(k,i,j)**3
          enddo
          enddo
          enddo
          DV_calculated(I_W_PRIM3) = .true.
       end if
       var(KKS:KKE,:,:) = W_PRIM3(KKS:KKE,:,:)

    case ( 'TKE_RS' )
       if ( .not. DV_calculated(I_TKE_RS) ) then
          call allocate_3D( TKE_RS )
          call ATMOS_vars_get_diagnostic( 'W_PRIM', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'U_PRIM', WORK3D(:,:,:) )
          call ATMOS_vars_get_diagnostic( 'V_PRIM', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             TKE_RS(k,i,j) = 0.5_RP * ( W_PRIM(k,i,j)**2 + U_PRIM(k,i,j)**2 + V_PRIM(k,i,j)**2 )
          enddo
          enddo
          enddo
          DV_calculated(I_TKE_RS) = .true.
       end if
       var(KKS:KKE,:,:) = TKE_RS(KKS:KKE,:,:)

    case ( 'VELZ' )
       if ( .not. DV_calculated(I_VELZ) ) then
          call allocate_3D( VELZ )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
             do k = KS-1, KE
                VELZ(k,i,j) = MOMZ(k,i,j) * 2.0_RP / ( DENS(k,i,j) + DENS(k+1,i,j) )
             end do
             if( BND_D ) then
                VELZ(KS-1,i,j) = 0.0_RP
             endif
             if( BND_U ) then
                VELZ(KE,i,j) = 0.0_RP
             endif
          enddo
          enddo
          call COMM_vars8( VELZ(:,:,:), 1 )
          call COMM_wait ( VELZ(:,:,:), 1, .false. )
          DV_calculated(I_VELZ) = .true.
       end if
       var(max(KKS-1,1):KKE,:,:) = VELZ(max(KKS-1,1):KKE,:,:)

    case ( 'VELX' )
       if ( .not. DV_calculated(I_VELX) ) then
          call allocate_3D( VELX )
          if ( PRC_TwoD ) then
!OCL XFILL
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             do j = 1, JA
             do k = KKS, KKE
                VELX(k,IS,j) = MOMX(k,IS,j) / DENS(k,IS,j)
             enddo
             enddo
          else
             !OCL XFILL
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
             do j = 1, JA
             do i = 1, IA-1
             do k = KKS, KKE
                VELX(k,i,j) = MOMX(k,i,j) * 2.0_RP / ( DENS(k,i,j) + DENS(k,i+1,j) )
             enddo
             enddo
             enddo
!OCL XFILL
             !$omp parallel do private(j,k) OMP_SCHEDULE_
             do j = 1, JA
             do k = KKS, KKE
                VELX(k,IA,j) = MOMX(k,IA,j) / DENS(k,IA,j)
             enddo
             enddo
             call COMM_vars8( VELX(:,:,:), 1 )
             call COMM_wait ( VELX(:,:,:), 1, .false. )
          end if
          DV_calculated(I_VELX) = .true.
       end if
       var(KKS:KKE,:,:) = VELX(KKS:KKE,:,:)

    case ( 'VELY' )
       if ( .not. DV_calculated(I_VELY) ) then
          call allocate_3D( VELY )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA-1
          do i = 1, IA
          do k = KKS, KKE
             VELY(k,i,j) = MOMY(k,i,j) * 2.0_RP / ( DENS(k,i,j) + DENS(k,i,j+1) )
          enddo
          enddo
          enddo
!OCL XFILL
          !$omp parallel do private(i,k) OMP_SCHEDULE_
          do i = 1, IA
          do k = KKS, KKE
             VELY(k,i,JA) = MOMY(k,i,JA) / DENS(k,i,JA)
          enddo
          enddo
          call COMM_vars8( VELY(:,:,:), 1 )
          call COMM_wait ( VELY(:,:,:), 1, .false. )
          DV_calculated(I_VELY) = .true.
       end if
       var(KKS:KKE,:,:) = VELY(KKS:KKE,:,:)

    case ( 'Umet' )
       if ( .not. DV_calculated(I_UMET) ) then
          call allocate_3D( Umet )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             Umet(k,i,j) = U(k,i,j) * ROTC(i,j,1) - V(k,i,j) * ROTC(i,j,2)
          end do
          end do
          end do
          DV_calculated(I_UMET) = .true.
       end if
       var(KKS:KKE,:,:) = Umet(KKS:KKE,:,:)

    case ( 'Vmet' )
       if ( .not. DV_calculated(I_VMET) ) then
          call allocate_3D( Vmet )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = 1, JA
          do i = 1, IA
          do k = KKS, KKE
             Vmet(k,i,j) = U(k,i,j) * ROTC(i,j,2) + V(k,i,j) * ROTC(i,j,1)
          end do
          end do
          end do
          DV_calculated(I_VMET) = .true.
       end if
       var(KKS:KKE,:,:) = Vmet(KKS:KKE,:,:)

    case default
       LOG_ERROR("ATMOS_vars_calc_diagnostics",*) 'name is invalid for ATMOS_vars_get_diagnostic_3D: ', trim(vname)
       call PRC_abort
    end select


    return
  end subroutine ATMOS_vars_get_diagnostic_3D

  !-----------------------------------------------------------------------------
  !> get diagnostic variable 2D
  recursive subroutine ATMOS_vars_get_diagnostic_2D( &
       vname, &
       var )
    use scale_prc, only: &
       PRC_abort
    use scale_atmos_grid_cartesC_real, only: &
       REAL_CZ => ATMOS_GRID_CARTESC_REAL_CZ, &
       REAL_FZ => ATMOS_GRID_CARTESC_REAL_FZ
    use scale_atmos_adiabat, only: &
       ATMOS_ADIABAT_cape
    use mod_atmos_phy_mp_vars, only: &
       SFLX_rain_MP => ATMOS_PHY_MP_SFLX_rain, &
       SFLX_snow_MP => ATMOS_PHY_MP_SFLX_snow
    use mod_atmos_phy_cp_vars, only: &
       SFLX_rain_CP => ATMOS_PHY_CP_SFLX_rain, &
       SFLX_snow_CP => ATMOS_PHY_CP_SFLX_snow
    implicit none

    character(len=*), intent(in)  :: vname
    real(RP),         intent(out) :: var(:,:)

    real(RP) :: fact
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    select case ( vname )
    case ( 'LWP' )
       if ( .not. DV_calculated(I_LWP) ) then
          call allocate_2D( LWP )
          call ATMOS_vars_get_diagnostic( 'QLIQ', WORK3D(:,:,:) )
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(LWP,QLIQ,DENS_av,REAL_FZ) &
          !$omp shared(KS,KE,IA,JA)
          do j = 1, JA
          do i = 1, IA
             LWP(i,j) = 0.0_RP
             do k  = KS, KE
                LWP(i,j) = LWP(i,j) &
                         + QLIQ(k,i,j) * DENS_av(k,i,j) * ( REAL_FZ(k,i,j)-REAL_FZ(k-1,i,j) ) * 1.E3_RP ! [kg/m2->g/m2]
             enddo
          enddo
          enddo
          DV_calculated(I_LWP) = .true.
       end if
       var(:,:) = LWP(:,:)

    case ( 'IWP' )
       if ( .not. DV_calculated(I_IWP) ) then
          call allocate_2D( IWP )
          call ATMOS_vars_get_diagnostic( 'QICE', WORK3D(:,:,:) )
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(IWP,QICE,DENS_av,REAL_FZ) &
          !$omp shared(KS,KE,IA,JA)
          do j = 1, JA
          do i = 1, IA
             IWP(i,j) = 0.0_RP
             do k  = KS, KE
                IWP(i,j) = IWP(i,j) &
                         + QICE(k,i,j) * DENS_av(k,i,j) * ( REAL_FZ(k,i,j)-REAL_FZ(k-1,i,j) ) * 1.E3_RP ! [kg/m2->g/m2]
             enddo
          enddo
          enddo
          DV_calculated(I_IWP) = .true.
       end if
       var(:,:) = IWP(:,:)

    case ( 'PW' )
       if ( .not. DV_calculated(I_PW) ) then
          call allocate_2D( PW )
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(i,j,k) &
          !$omp shared(PW,QV,DENS_av,REAL_FZ) &
          !$omp shared(KS,KE,IA,JA)
          do j = 1, JA
          do i = 1, IA
             PW(i,j) = 0.0_RP
             do k  = KS, KE
                PW(i,j) = PW(i,j) &
                        + QV(k,i,j) * DENS_av(k,i,j) * ( REAL_FZ(k,i,j)-REAL_FZ(k-1,i,j) ) * 1.E3_RP ! [kg/m2->g/m2]
             enddo
          enddo
          enddo
          DV_calculated(I_PW) = .true.
       end if
       var(:,:) = PW(:,:)

    case ( 'PBLH' )
       if ( .not. DV_calculated(I_PBLH) ) then
          call allocate_2D( PBLH )
          call ATMOS_vars_get_diagnostic( 'POTV', WORK3D(:,:,:) )
          !$omp parallel do default(none) OMP_SCHEDULE_ collapse(2) &
          !$omp private(k,i,j) &
          !$omp private(fact) &
          !$omp shared(PBLH,POTV,REAL_CZ,REAL_FZ) &
          !$omp shared(KS,KE,IA,JA)
          do j = 1, JA
          do i = 1, IA
             PBLH(i,j) = REAL_CZ(KS,i,j) - REAL_FZ(KS-1,i,j)
             do k = KS+1, KE
                if ( POTV(k,i,j) > POTV(KS,i,j) ) then
                   fact = ( POTV(KS,i,j) - POTV(k-1,i,j) ) &
                        / ( POTV(k,i,j)  - POTV(k-1,i,j) )
                   PBLH(i,j) = REAL_CZ(k-1,i,j) - REAL_FZ(KS-1,i,j) &
                             + fact * ( REAL_CZ(k,i,j) - REAL_CZ(k-1,i,j) )

                   exit
                endif
             enddo
          enddo
          enddo
          DV_calculated(I_PBLH) = .true.
       end if
       var(:,:) = PBLH(:,:)

    case ( 'CAPE', 'CIN', 'LCL', 'LFC', 'LNB' )
       if ( .not. DV_calculated(I_CAPE) ) then
          call allocate_2D( CAPE )
          call allocate_2D( CIN )
          call allocate_2D( LCL )
          call allocate_2D( LFC )
          call allocate_2D( LNB )
          call ATMOS_ADIABAT_cape( &
               KA, KS, KE, IA, IS, IE, JA, JS, JE, &
               KS,                                               & ! (in)
               DENS_av(:,:,:), TEMP(:,:,:), PRES(:,:,:),         & ! (in)
               QV(:,:,:), QC(:,:,:), Qdry(:,:,:),                & ! (in)
               Rtot(:,:,:), CPtot(:,:,:),                        & ! (in)
               REAL_CZ(:,:,:), REAL_FZ(:,:,:),                   & ! (in)
               CAPE(:,:), CIN(:,:), LCL(:,:), LFC(:,:), LNB(:,:) ) ! (out)
          DV_calculated(I_CAPE) = .true.
       end if
       select case ( vname )
       case ( 'CAPE' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = CAPE(i,j)
          end do
          end do
       case ( 'CIN' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = CIN(i,j)
          end do
          end do
       case ( 'LCL' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = LCL(i,j)
          end do
          end do
       case ( 'LFC' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = LFC(i,j)
          end do
          end do
       case ( 'LNB' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = LNB(i,j)
          end do
          end do
       end select

    case ( 'PREC' )
#ifdef _OPENACC
     if ( acc_is_present(var) .and. acc_is_present(PREC) ) then
       !$acc parallel loop async collapse(2) default(present)
       do j = JS, JE
       do i = IS, IE
          var(i,j) = PREC(i,j)
       end do
       end do
     else
#endif
       !$acc update host(PREC) if_present
       !$omp parallel do private(i,j) OMP_SCHEDULE_
       do j = JS, JE
       do i = IS, IE
          var(i,j) = PREC(i,j)
       end do
       end do
#ifdef _OPENACC
     end if
#endif

    case ( 'RAIN', 'SNOW' )
#ifdef _OPENACC
     if ( acc_is_present(var) .and. acc_is_present(SFLX_rain_MP) .and. acc_is_present(SFLX_rain_CP) ) then
       ! on the GPU, the same sums as RAIN, SNOW below
       if ( vname == 'RAIN' ) then
          !$acc parallel loop async collapse(2) default(present)
          do j = JS, JE
          do i = IS, IE
             var(i,j) = SFLX_rain_MP(i,j) + SFLX_rain_CP(i,j)
          end do
          end do
       else
          !$acc parallel loop async collapse(2) default(present)
          do j = JS, JE
          do i = IS, IE
             var(i,j) = SFLX_snow_MP(i,j) + SFLX_snow_CP(i,j)
          end do
          end do
       end if
     else
#endif
       if ( .not. DV_calculated(I_RAIN) ) then
          call allocate_2D( RAIN )
          call allocate_2D( SNOW )
          !$acc update host(SFLX_rain_MP, SFLX_snow_MP) if_present ! the microphysics fluxes live on the GPU
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             RAIN(i,j) = SFLX_rain_MP(i,j) + SFLX_rain_CP(i,j)
             SNOW(i,j) = SFLX_snow_MP(i,j) + SFLX_snow_CP(i,j)
          enddo
          enddo
          DV_calculated(I_RAIN) = .true.
       end if
       select case (vname)
       case ( 'RAIN' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = RAIN(i,j)
          end do
          end do
       case ( 'SNOW' )
          !$omp parallel do private(i,j) OMP_SCHEDULE_
          do j = JS, JE
          do i = IS, IE
             var(i,j) = SNOW(i,j)
          end do
          end do
       end select
#ifdef _OPENACC
     end if
#endif

    case default
       LOG_ERROR("ATMOS_vars_calc_diagnostics",*) 'name is invalid for ATMOS_vars_get_diagnostic_2D: ', trim(vname)
       call PRC_abort
    end select


    return
  end subroutine ATMOS_vars_get_diagnostic_2D

  !-----------------------------------------------------------------------------
  !> get diagnostic variable 1D
  recursive subroutine ATMOS_vars_get_diagnostic_1D( &
       vname, &
       var )
    use scale_const, only: &
       CPdry => CONST_CPdry
    use scale_prc, only: &
       PRC_abort
    use scale_prc_cartesC, only: &
       PRC_LOCAL_COMM_H, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_statistics, only: &
       STATISTICS_horizontal_mean
    use scale_atmos_grid_cartesC_real, only: &
       AREA => ATMOS_GRID_CARTESC_REAL_AREA
    implicit none

    character(len=*), intent(in)  :: vname
    real(RP),         intent(out) :: var(:)

    real(RP) :: WORK(KA,IA,JA)
    logical  :: BND_D, BND_U
    integer  :: KKS, KKE
    integer  :: k, i, j
    !---------------------------------------------------------------------------

    BND_D = .NOT. PRC_HAS_D
    BND_U = .NOT. PRC_HAS_U

    KKS = 1
    if( BND_D ) KKS = KS
    KKE = KA
    if( BND_U ) KKE = KE

    select case ( vname )
    case ( 'DENS_MEAN' )
       if ( .not. DV_calculated(I_DENS_MEAN) ) then
          call allocate_1D( DENS_MEAN )
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           DENS(:,:,:), AREA(:,:), DENS_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          DV_calculated(I_DENS_MEAN) = .true.
       end if
       var(:) = DENS_MEAN(:)

    case ( 'W_MEAN' )
       if ( .not. DV_calculated(I_W_MEAN) ) then
          call allocate_1D( W_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = W(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), W_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             W_MEAN(k) = W_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_W_MEAN) = .true.
       end if
       var(:) = W_MEAN(:)

    case ( 'U_MEAN' )
       if ( .not. DV_calculated(I_U_MEAN) ) then
          call allocate_1D( U_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = U(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), U_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             U_MEAN(k) = U_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_U_MEAN) = .true.
       end if
       var(:) = U_MEAN(:)

    case ( 'V_MEAN' )
       if ( .not. DV_calculated(I_V_MEAN) ) then
          call allocate_1D( V_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = V(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), V_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             V_MEAN(k) = V_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_V_MEAN) = .true.
       end if
       var(:) = V_MEAN(:)

    case ( 'PT_MEAN' )
       if ( .not. DV_calculated(I_PT_MEAN) ) then
          call allocate_1D( PT_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           RHOT(:,:,:), AREA(:,:), PT_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             PT_MEAN(k) = PT_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_PT_MEAN) = .true.
       end if
       var(:) = PT_MEAN(:)

    case ( 'T_MEAN' )
       if ( .not. DV_calculated(I_T_MEAN) ) then
          call allocate_1D( T_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = TEMP(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), T_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             T_MEAN(k) = T_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_T_MEAN) = .true.
       end if
       var(:) = T_MEAN(:)

    case ( 'QV_MEAN' )
       if ( .not. DV_calculated(I_QV_MEAN) ) then
          call allocate_1D( QV_MEAN )
          if ( moist ) then
             call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
!OCL XFILL
             !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
             do j = JSB, JEB
             do i = ISB, IEB
             do k = KKS, KKE
                WORK(k,i,j) = QV(k,i,j) * DENS_av(k,i,j)
             enddo
             enddo
             enddo
             call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                              WORK(:,:,:), AREA(:,:), QV_MEAN(:), &
                                              PRC_LOCAL_COMM_H )
             do k = KKS, KKE
                QV_MEAN(k) = QV_MEAN(k) / DENS_MEAN(k)
             enddo
          else
             !$omp parallel do private(k) OMP_SCHEDULE_
             do k = KKS, KKE
                QV_MEAN(k) = 0.0_RP
             enddo
          end if
          DV_calculated(I_QV_MEAN) = .true.
       end if
       var(:) = QV_MEAN(:)

    case ( 'QHYD_MEAN' )
       if ( .not. DV_calculated(I_QHYD_MEAN) ) then
          call allocate_1D( QHYD_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
          call ATMOS_vars_get_diagnostic( 'QHYD', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = QHYD(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), QHYD_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             QHYD_MEAN(k) = QHYD_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_QHYD_MEAN) = .true.
       end if
       var(:) = QHYD_MEAN(:)

    case ( 'QLIQ_MEAN' )
       if ( .not. DV_calculated(I_QLIQ_MEAN) ) then
          call allocate_1D( QLIQ_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
          call ATMOS_vars_get_diagnostic( 'QLIQ', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = QLIQ(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), QLIQ_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             QLIQ_MEAN(k) = QLIQ_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_QLIQ_MEAN) = .true.
       end if
       var(:) = QLIQ_MEAN(:)

    case ( 'QICE_MEAN' )
       if ( .not. DV_calculated(I_QICE_MEAN) ) then
          call allocate_1D( QICE_MEAN )
          call ATMOS_vars_get_diagnostic( 'DENS_MEAN', WORK1D(:) )
          call ATMOS_vars_get_diagnostic( 'QICE', WORK3D(:,:,:) )
!OCL XFILL
          !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
          do j = JSB, JEB
          do i = ISB, IEB
          do k = KKS, KKE
             WORK(k,i,j) = QICE(k,i,j) * DENS_av(k,i,j)
          enddo
          enddo
          enddo
          call STATISTICS_horizontal_mean( KA, KKS, KKE, IA, IS, IE, JA, JS, JE, &
                                           WORK(:,:,:), AREA(:,:), QICE_MEAN(:), &
                                           PRC_LOCAL_COMM_H )
          do k = KKS, KKE
             QICE_MEAN(k) = QICE_MEAN(k) / DENS_MEAN(k)
          enddo
          DV_calculated(I_QICE_MEAN) = .true.
       end if
       var(:) = QICE_MEAN(:)

    case default
       LOG_ERROR("ATMOS_vars_calc_diagnostics",*) 'name is invalid for ATMOS_vars_get_diagnostic_1D: ', trim(vname)
       call PRC_abort
    end select


    return
  end subroutine ATMOS_vars_get_diagnostic_1D

  !-----------------------------------------------------------------------------
  !> monitor output
  subroutine ATMOS_vars_monitor
    use scale_monitor, only: &
       MONITOR_put
    use scale_atmos_hydrometeor, only: &
       I_QV
    use mod_atmos_phy_rd_vars, only: &
       SFLX_LW_up   => ATMOS_PHY_RD_SFLX_LW_up,   &
       SFLX_LW_dn   => ATMOS_PHY_RD_SFLX_LW_dn,   &
       SFLX_SW_up   => ATMOS_PHY_RD_SFLX_SW_up,   &
       SFLX_SW_dn   => ATMOS_PHY_RD_SFLX_SW_dn,   &
       TOMFLX_LW_up => ATMOS_PHY_RD_TOMFLX_LW_up, &
       TOMFLX_LW_dn => ATMOS_PHY_RD_TOMFLX_LW_dn, &
       TOMFLX_SW_up => ATMOS_PHY_RD_TOMFLX_SW_up, &
       TOMFLX_SW_dn => ATMOS_PHY_RD_TOMFLX_SW_dn
    use mod_atmos_phy_sf_vars, only: &
       SFLX_SH   => ATMOS_PHY_SF_SFLX_SH,   &
       SFLX_LH   => ATMOS_PHY_SF_SFLX_LH,   &
       SFLX_ENGI => ATMOS_PHY_SF_SFLX_ENGI, &
       SFLX_QTRC => ATMOS_PHY_SF_SFLX_QTRC
    implicit none

    real(RP) :: RHOQ(KA,IA,JA)

    real(RP) :: ENGFLXT    (IA,JA) ! total flux             [J/m2/s]
    real(RP) :: SFLX_RD_net(IA,JA) ! net SFC radiation flux [J/m2/s]
    real(RP) :: TFLX_RD_net(IA,JA) ! net TOM radiation flux [J/m2/s]

    integer  :: k, i, j, iq
    !---------------------------------------------------------------------------

    ! the sums are taken on the host
    if ( any( PV_MONIT_id(:) > 0 ) .or. any( QP_MONIT_id(:) > 0 ) .or. any( DV_MONIT_id(:) > 0 ) ) then
       call ATMOS_vars_host_sync
    end if

    call MONITOR_put( PV_MONIT_id(I_DENS), DENS(:,:,:) )
    call MONITOR_put( PV_MONIT_id(I_MOMZ), MOMZ(:,:,:) )
    call MONITOR_put( PV_MONIT_id(I_MOMX), MOMX(:,:,:) )
    call MONITOR_put( PV_MONIT_id(I_MOMY), MOMY(:,:,:) )
    call MONITOR_put( PV_MONIT_id(I_RHOT), RHOT(:,:,:) )

    !##### Mass Budget #####

    do iq = 1, QA
       if ( QP_MONIT_id(iq) <= 0 ) cycle ! not monitored: MONITOR_put would not use RHOQ
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOQ(k,i,j) = DENS_av(k,i,j) * QTRC_av(k,i,j,iq)
       enddo
       enddo
       enddo

       call MONITOR_put( QP_MONIT_id(iq), RHOQ(:,:,:) )
    enddo

    ! total dry airmass
    if ( DV_MONIT_id(IM_QDRY) > 0 ) then
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOQ(k,i,j) = DENS(k,i,j) * QDRY (k,i,j)
       enddo
       enddo
       enddo
       call MONITOR_put( DV_MONIT_id(IM_QDRY), RHOQ(:,:,:) )
    end if

    ! total vapor,liquid,solid tracers
    if ( DV_MONIT_id(IM_QTOT) > 0 ) then
       call ATMOS_vars_get_diagnostic( 'QTOT', WORK3D(:,:,:) )
       !$omp parallel do private(i,j,k) OMP_SCHEDULE_ collapse(2)
!OCL XFILL
       do j = JS, JE
       do i = IS, IE
       do k = KS, KE
          RHOQ(k,i,j) = DENS(k,i,j) * QTOT(k,i,j)
       enddo
       enddo
       enddo
       call MONITOR_put( DV_MONIT_id(IM_QTOT), RHOQ(:,:,:) )
    end if

    ! total evapolation
    if ( moist ) call MONITOR_put( DV_MONIT_id(IM_EVAP), SFLX_QTRC(:,:,I_QV) )

    ! total precipitation
    if ( DV_MONIT_id(IM_PREC) > 0 ) then
       call MONITOR_put( DV_MONIT_id(IM_PREC), PREC(:,:) )
    end if


    !##### Energy Budget #####

    if ( DV_MONIT_id(IM_ENGT) > 0 ) then
       call ATMOS_vars_get_diagnostic( 'ENGT', WORK3D(:,:,:) )
       call MONITOR_put( DV_MONIT_id(IM_ENGT), WORK3D(:,:,:) )
    end if
    if ( DV_MONIT_id(IM_ENGP) > 0 ) then
       call ATMOS_vars_get_diagnostic( 'ENGP', WORK3D(:,:,:) )
       call MONITOR_put( DV_MONIT_id(IM_ENGP), WORK3D(:,:,:) )
    end if
    if ( DV_MONIT_id(IM_ENGK) > 0 ) then
       call ATMOS_vars_get_diagnostic( 'ENGK', WORK3D(:,:,:) )
       call MONITOR_put( DV_MONIT_id(IM_ENGK), WORK3D(:,:,:) )
    end if
    if ( DV_MONIT_id(IM_ENGI) > 0 ) then
       call ATMOS_vars_get_diagnostic( 'ENGI', WORK3D(:,:,:) )
       call MONITOR_put( DV_MONIT_id(IM_ENGI), WORK3D(:,:,:) )
    end if

    ! radiation flux
    if ( DV_MONIT_id(IM_ENGFLXT) > 0 ) then
       !$acc update host(PREC_ENGI) if_present
    endif
!OCL XFILL
    !$omp parallel do private(i,j) OMP_SCHEDULE_ collapse(2)
    do j = JS, JE
    do i = IS, IE
       SFLX_RD_net(i,j) = ( SFLX_LW_up(i,j) - SFLX_LW_dn(i,j) ) &
                        + ( SFLX_SW_up(i,j) - SFLX_SW_dn(i,j) )

       TFLX_RD_net(i,j) = ( TOMFLX_LW_up(i,j) - TOMFLX_LW_dn(i,j) ) &
                        + ( TOMFLX_SW_up(i,j) - TOMFLX_SW_dn(i,j) )

       ENGFLXT    (i,j) = SFLX_SH(i,j) &
                        + SFLX_ENGI(i,j) - PREC_ENGI(i,j) &
                        + SFLX_RD_net(i,j) - TFLX_RD_net(i,j)
    enddo
    enddo

    call MONITOR_put( DV_MONIT_id(IM_ENGFLXT),      ENGFLXT     (:,:) )

    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_SH),    SFLX_SH     (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_LH),    SFLX_LH     (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_EVAP),  SFLX_ENGI   (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_PREC),  PREC_ENGI   (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_RD),    SFLX_RD_net (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGTOM_RD),    TFLX_RD_net (:,:) )

    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_LW_up), SFLX_LW_up  (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_LW_dn), SFLX_LW_dn  (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_SW_up), SFLX_SW_up  (:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGSFC_SW_dn), SFLX_SW_dn  (:,:) )

    call MONITOR_put( DV_MONIT_id(IM_ENGTOM_LW_up), TOMFLX_LW_up(:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGTOM_LW_dn), TOMFLX_LW_dn(:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGTOM_SW_up), TOMFLX_SW_up(:,:) )
    call MONITOR_put( DV_MONIT_id(IM_ENGTOM_SW_dn), TOMFLX_SW_dn(:,:) )

    return
  end subroutine ATMOS_vars_monitor

  !-----------------------------------------------------------------------------
  !> Copy the model state that lives on the GPU back to the host, for output and checks done on
  !> the host (no-op for arrays that are not on the device)
  subroutine ATMOS_vars_host_sync
    implicit none
    !---------------------------------------------------------------------------

    !$acc update host(DENS, MOMZ, MOMX, MOMY, RHOT, QTRC, &
    !$acc             DENS_av, MOMZ_av, MOMX_av, MOMY_av, RHOT_av, QTRC_av, &
    !$acc             W, U, V, POTT, TEMP, PRES, EXNER, PHYD, PHYDH, Qdry, Rtot, CVtot, CPtot, Qe) if_present

    return
  end subroutine ATMOS_vars_host_sync

  !-----------------------------------------------------------------------------
  !> finalize
  subroutine ATMOS_vars_finalize
    use scale_atmos_hydrometeor, only: &
       ATMOS_HYDROMETEOR_dry
    use mod_atmos_admin, only: &
       ATMOS_USE_AVERAGE
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_finalize
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_finalize
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_finalize
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_finalize
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_finalize
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_finalize
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_finalize
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_finalize
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_finalize
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_finalize
    implicit none
    !---------------------------------------------------------------------------

    LOG_NEWLINE
    LOG_INFO("ATMOS_vars_finalize",*) 'Finalize'

    if ( ATMOS_USE_AVERAGE ) then
       deallocate( DENS_avw )
       deallocate( MOMZ_avw )
       deallocate( MOMX_avw )
       deallocate( MOMY_avw )
       deallocate( RHOT_avw )
       deallocate( QTRC_avw )
    endif

    deallocate( DENS )
    deallocate( MOMZ )
    deallocate( MOMX )
    deallocate( MOMY )
    deallocate( RHOT )
    deallocate( QTRC )

    deallocate( DENS_tp )
    deallocate( MOMZ_tp )
    deallocate( RHOU_tp )
    deallocate( RHOV_tp )
    deallocate( RHOT_tp )
    deallocate( RHOH_p  )
    deallocate( RHOQ_tp )

    deallocate( W )
    deallocate( U )
    deallocate( V )

    deallocate( POTT  )
    deallocate( TEMP  )
    deallocate( PRES  )
    deallocate( EXNER )
    deallocate( PHYD  )
    deallocate( PHYDH )

    deallocate( Qdry )
    deallocate( Rtot )
    deallocate( CVtot)
    deallocate( CPtot)

    !$acc exit data delete(PREC, PREC_ENGI)
    deallocate( PREC      )
    deallocate( PREC_ENGI )

    ! obsolute
    deallocate( MOMX_tp )
    deallocate( MOMY_tp )

    deallocate( WORK3D )
    deallocate( WORK2D )
#ifdef _OPENACC
    !$acc exit data delete(WORK2D_dev)
    deallocate( WORK2D_dev )
#endif
    deallocate( WORK1D )

    call ATMOS_DYN_vars_finalize
    call ATMOS_PHY_MP_vars_finalize
    call ATMOS_PHY_AE_vars_finalize
    call ATMOS_PHY_CH_vars_finalize
    call ATMOS_PHY_RD_vars_finalize
    call ATMOS_PHY_SF_vars_finalize
    call ATMOS_PHY_TB_vars_finalize
    call ATMOS_PHY_BL_vars_finalize
    call ATMOS_PHY_CP_vars_finalize
    call ATMOS_PHY_LT_vars_finalize


    ! water content
    if ( ATMOS_HYDROMETEOR_dry ) then
       deallocate( ZERO )

    else
       deallocate( Qe )
    end if

    !-----< history output finalize >-----
    deallocate( QP_HIST_id  )
    deallocate( QP_MONIT_id )

    return
  end subroutine ATMOS_vars_finalize

  !-----------------------------------------------------------------------------
  !> Create atmospheric restart file
  subroutine ATMOS_vars_restart_create
    use scale_time, only: &
       TIME_gettimelabel
    use scale_file_cartesC, only: &
       FILE_CARTESC_create
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_cpl_admin, only: &
       CPL_sw
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_create
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_create
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_create
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_create
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_create
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_create
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_create
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_create
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_create
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_create
#ifdef SDM
    use scale_atmos_phy_mp_sdm, only: &
       flag_restart_out, &
       ATMOS_PHY_MP_sdm_restart_create
    use scale_time, only: &
       NOWDAYSEC => TIME_NOWDAYSEC
#endif
    implicit none

    character(len=19)     :: timelabel
    character(len=H_LONG) :: basename
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

#ifdef SDM
    if( flag_restart_out ) then
       call ATMOS_PHY_MP_sdm_restart_create(NOWDAYSEC)
    endif
#endif

    if ( ATMOS_RESTART_OUT_BASENAME /= '' ) then

       LOG_NEWLINE
       LOG_INFO("ATMOS_vars_restart_create",*) 'Create restart file (ATMOS) '

       if ( ATMOS_RESTART_OUT_POSTFIX_TIMELABEL ) then
          call TIME_gettimelabel( timelabel )
          basename = trim(ATMOS_RESTART_OUT_BASENAME)//'_'//trim(timelabel)
       else
          basename = trim(ATMOS_RESTART_OUT_BASENAME)
       endif

       LOG_INFO("ATMOS_vars_restart_create",*) 'basename: ', trim(basename)

       call FILE_CARTESC_create( &
            basename, ATMOS_RESTART_OUT_TITLE, ATMOS_RESTART_OUT_DTYPE, & ! [IN]
            restart_fid,                                                & ! [OUT]
            aggregate=ATMOS_RESTART_OUT_AGGREGATE                       ) ! [IN]

       allocate( PV_ID(PV_nmax+QA) )
    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_create
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_create
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_create
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_create
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_create
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_create
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_create
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_create
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_create
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_create

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_create

  !-----------------------------------------------------------------------------
  !> Exit netCDF define mode
  subroutine ATMOS_vars_restart_enddef
    use scale_file_cartesC, only: &
       FILE_CARTESC_enddef
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_cpl_admin, only: &
       CPL_sw
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_enddef
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_enddef
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_enddef
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_enddef
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_enddef
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_enddef
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_enddef
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_enddef
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_enddef
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_enddef
    implicit none

    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

    if ( restart_fid /= -1 ) then
       call FILE_CARTESC_enddef( restart_fid ) ! [IN]
    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_enddef
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_enddef
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_enddef
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_enddef
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_enddef
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_enddef
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_enddef
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_enddef
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_enddef
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_enddef

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_enddef

  !-----------------------------------------------------------------------------
  !> Close restart file
  subroutine ATMOS_vars_restart_close
    use scale_file_cartesC, only: &
       FILE_CARTESC_close
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_cpl_admin, only: &
       CPL_sw
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_close
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_close
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_close
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_close
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_close
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_close
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_close
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_close
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_close
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_close
    implicit none
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

    if ( restart_fid /= -1 ) then
       LOG_NEWLINE
       LOG_INFO("ATMOS_vars_restart_close",*) 'Close restart file (ATMOS) '

       call FILE_CARTESC_close( restart_fid ) ! [IN]

       restart_fid = -1

       if ( allocated(PV_ID) ) deallocate( PV_ID )
    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_close
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_close
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_close
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_close
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_close
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_close
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_close
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_close
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_close
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_close

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_close

  !-----------------------------------------------------------------------------
  !> Define atmospheric variables in restart file
  subroutine ATMOS_vars_restart_def_var
    use scale_file_cartesC, only: &
       FILE_CARTESC_def_var
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_cpl_admin, only: &
       CPL_sw
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_def_var
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_def_var
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_def_var
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_def_var
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_def_var
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_def_var
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_def_var
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_def_var
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_def_var
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_def_var
    implicit none

    integer iq
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

    if ( restart_fid /= -1 ) then

       call FILE_CARTESC_def_var( restart_fid, PV_info(I_DENS)%NAME, PV_info(I_DENS)%DESC, PV_info(I_DENS)%UNIT, 'ZXY',  ATMOS_RESTART_OUT_DTYPE, &
                                  PV_ID(I_DENS), &
                                  standard_name=PV_info(I_DENS)%STDNAME )
       call FILE_CARTESC_def_var( restart_fid, PV_info(I_MOMZ)%NAME, PV_info(I_MOMZ)%DESC, PV_info(I_MOMZ)%UNIT, 'ZHXY', ATMOS_RESTART_OUT_DTYPE, &
                                  PV_ID(I_MOMZ), &
                                  standard_name=PV_info(I_MOMZ)%STDNAME )
       call FILE_CARTESC_def_var( restart_fid, PV_info(I_MOMX)%NAME, PV_info(I_MOMX)%DESC, PV_info(I_MOMX)%UNIT, 'ZXHY', ATMOS_RESTART_OUT_DTYPE, &
                                  PV_ID(I_MOMX), &
                                  standard_name=PV_info(I_MOMX)%STDNAME )
       call FILE_CARTESC_def_var( restart_fid, PV_info(I_MOMY)%NAME, PV_info(I_MOMY)%DESC, PV_info(I_MOMY)%UNIT, 'ZXYH', ATMOS_RESTART_OUT_DTYPE, &
                                  PV_ID(I_MOMY), &
                                  standard_name=PV_info(I_MOMY)%STDNAME )
       call FILE_CARTESC_def_var( restart_fid, PV_info(I_RHOT)%NAME, PV_info(I_RHOT)%DESC, PV_info(I_RHOT)%UNIT, 'ZXY',  ATMOS_RESTART_OUT_DTYPE, &
                                  PV_ID(I_RHOT), &
                                  standard_name=PV_info(I_RHOT)%STDNAME )
       do iq = 1, QA
          call FILE_CARTESC_def_var( restart_fid, TRACER_NAME(iq), TRACER_DESC(iq), TRACER_UNIT(iq), 'ZXY',  ATMOS_RESTART_OUT_DTYPE, &
                                     PV_ID(PV_nmax+iq) )
       enddo

    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_def_var
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_def_var
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_def_var
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_def_var
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_def_var
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_def_var
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_def_var
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_def_var
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_def_var
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_def_var

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_def_var

  !-----------------------------------------------------------------------------
  !> Write restart of atmospheric variables
  subroutine ATMOS_vars_restart_write
    use scale_file_cartesC, only: &
       FILE_CARTESC_write_var
    use mod_atmos_admin, only: &
       ATMOS_sw_dyn,      &
       ATMOS_sw_phy_mp,   &
       ATMOS_sw_phy_ae,   &
       ATMOS_sw_phy_ch,   &
       ATMOS_sw_phy_rd,   &
       ATMOS_sw_phy_sf,   &
       ATMOS_sw_phy_tb,   &
       ATMOS_sw_phy_bl,   &
       ATMOS_sw_phy_cp,   &
       ATMOS_sw_phy_lt
    use mod_cpl_admin, only: &
       CPL_sw
    use mod_atmos_dyn_vars, only: &
       ATMOS_DYN_vars_restart_write
    use mod_atmos_phy_mp_vars, only: &
       ATMOS_PHY_MP_vars_restart_write, &
       QS_MP, QE_MP
    use mod_atmos_phy_ae_vars, only: &
       ATMOS_PHY_AE_vars_restart_write
    use mod_atmos_phy_ch_vars, only: &
       ATMOS_PHY_CH_vars_restart_write
    use mod_atmos_phy_rd_vars, only: &
       ATMOS_PHY_RD_vars_restart_write
    use mod_atmos_phy_sf_vars, only: &
       ATMOS_PHY_SF_vars_restart_write
    use mod_atmos_phy_tb_vars, only: &
       ATMOS_PHY_TB_vars_restart_write
    use mod_atmos_phy_bl_vars, only: &
       ATMOS_PHY_BL_vars_restart_write
    use mod_atmos_phy_cp_vars, only: &
       ATMOS_PHY_CP_vars_restart_write
    use mod_atmos_phy_lt_vars, only: &
       ATMOS_PHY_LT_vars_restart_write
    use scale_atmos_phy_mp_sdm, only: &
       ATMOS_PHY_MP_SDM_TRACER_TYPE, &
       ATMOS_PHY_MP_sdm_sd2_2mombulk_of_11category
    use mod_atmos_admin, only: &
       ATMOS_PHY_MP_TYPE, &
       ATMOS_sw_phy_mp
    implicit none

    integer iq
    !---------------------------------------------------------------------------

    call PROF_rapstart('ATM_Restart', 1)

    call ATMOS_vars_host_sync

    if ( restart_fid /= -1 ) then

       call ATMOS_vars_fillhalo

       call ATMOS_vars_check( force = .true. )

       call FILE_CARTESC_write_var( restart_fid, PV_ID(I_DENS), DENS(:,:,:), PV_info(I_DENS)%NAME, 'ZXY'  ) ! [IN]
       call FILE_CARTESC_write_var( restart_fid, PV_ID(I_MOMZ), MOMZ(:,:,:), PV_info(I_MOMZ)%NAME, 'ZHXY' ) ! [IN]
       call FILE_CARTESC_write_var( restart_fid, PV_ID(I_MOMX), MOMX(:,:,:), PV_info(I_MOMX)%NAME, 'ZXHY' ) ! [IN]
       call FILE_CARTESC_write_var( restart_fid, PV_ID(I_MOMY), MOMY(:,:,:), PV_info(I_MOMY)%NAME, 'ZXYH' ) ! [IN]
       call FILE_CARTESC_write_var( restart_fid, PV_ID(I_RHOT), RHOT(:,:,:), PV_info(I_RHOT)%NAME, 'ZXY'  ) ! [IN]

       if ( ATMOS_sw_phy_mp ) then
          select case ( ATMOS_PHY_MP_TYPE )
          case ( 'SDM' )

             if( ATMOS_PHY_MP_SDM_TRACER_TYPE == '2MOM_11CATEGORY' ) then
                call ATMOS_PHY_MP_sdm_sd2_2mombulk_of_11category( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
                   DENS(:,:,:), TEMP(:,:,:), QTRC(:,:,:,QS_MP:QE_MP) )
             endif

          endselect
       endif

       do iq = 1, QA
          call FILE_CARTESC_write_var( restart_fid, PV_ID(PV_nmax+iq), QTRC(:,:,:,iq), TRACER_NAME(iq), 'ZXY' ) ! [IN]
       enddo

    endif

    if( ATMOS_sw_dyn )    call ATMOS_DYN_vars_restart_write
    if( ATMOS_sw_phy_mp ) call ATMOS_PHY_MP_vars_restart_write
    if( ATMOS_sw_phy_ae ) call ATMOS_PHY_AE_vars_restart_write
    if( ATMOS_sw_phy_ch ) call ATMOS_PHY_CH_vars_restart_write
    if( ATMOS_sw_phy_rd ) call ATMOS_PHY_RD_vars_restart_write
    if( ATMOS_sw_phy_sf .and. (.not. CPL_sw) ) call ATMOS_PHY_SF_vars_restart_write
    if( ATMOS_sw_phy_tb ) call ATMOS_PHY_TB_vars_restart_write
    if( ATMOS_sw_phy_bl ) call ATMOS_PHY_BL_vars_restart_write
    if( ATMOS_sw_phy_cp ) call ATMOS_PHY_CP_vars_restart_write
    if( ATMOS_sw_phy_lt ) call ATMOS_PHY_LT_vars_restart_write

    call PROF_rapend('ATM_Restart', 1)

    return
  end subroutine ATMOS_vars_restart_write


  ! private
  subroutine allocate_3D( ary )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    real(RP), intent(inout), allocatable :: ary(:,:,:)

    if ( .not. allocated(ary) ) then
       allocate( ary(KA,IA,JA) )
       ary(:,:,:) = UNDEF
    end if

    return
  end subroutine allocate_3D

  subroutine allocate_2D( ary )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    real(RP), intent(inout), allocatable :: ary(:,:)

    if ( .not. allocated(ary) ) then
       allocate( ary(IA,JA) )
       ary(:,:) = UNDEF
    end if

    return
  end subroutine allocate_2D

  subroutine allocate_1D( ary )
    use scale_const, only: &
       UNDEF => CONST_UNDEF
    real(RP), intent(inout), allocatable :: ary(:)

    if ( .not. allocated(ary) ) then
       allocate( ary(KA) )
       ary(:) = UNDEF
    end if

    return
  end subroutine allocate_1D

end module mod_atmos_vars
