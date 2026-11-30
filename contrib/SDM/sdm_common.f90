!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM common variables
!!
!! @par Description
!!          Common variables used in the Super Droplet Method (SDM)
!!
!! - Reference
!!  - Shima et al., 2009:
!!    The super-droplet method for the numerical simulation of clouds and precipitation:
!!    A particle-based and probabilistic microphysics model coupled with a non-hydrostatic model.
!!    Quart. J. Roy. Meteorol. Soc., 135: 1307-1320
!!
!! @author Team SCALE
!!
!<
!-------------------------------------------------------------------------------
module m_sdm_common
  !-----------------------------------------------------------------------------
  !
  !++ used modules
  !
  use scale_precision
  use scale_const, only: &
     ONE_PI => CONST_PI, &
     GasV_C => CONST_Rvap, &    ! Gas Constant of vapor [J/K/kg]
     LHV0    => CONST_LHV0, &   ! 2.5008E6_RP !< latent heat of vaporizaion at 0C [J/kg]
     LHS0    => CONST_LHS0, &   ! 2.8342E6_RP !< latent heat of sublimation at 0C [J/kg]
     CPvap  => CONST_CPvap, &
     CL     => CONST_CL, &
     DWATR  => CONST_DWATR

  !-----------------------------------------------------------------------------
  implicit none
  public
  !-----------------------------------------------------------------------------
  !
  !++ Parameters & variables
  !
  !-----------------------------------------------------------------------------

  ! Basic precision for microphysics and grid data
#ifdef SINGLE
  integer, public, parameter :: RP_MP = SP
#else
  integer, public, parameter :: RP_MP = SP
#endif

  ! precision for number of real droplets
#ifdef ND_INT32
  integer, public, parameter :: IP_ND = SP
#else
  integer, public, parameter :: IP_ND = DP
#endif

  ! precision for index
  integer, public, parameter :: IP_IDX = 2
  ! precision for quantization of particle position and velocity fields
  integer, public, parameter :: IP_POS = SP
  integer, public, parameter :: IP_VEL = SP

  !integer(IP_POS), public :: OFFSET1
  !integer(IP_POS), public :: OFFSET2
  !integer(IP_POS), public :: SHIFT_BITS
  !integer(IP_POS), public :: GBLOCK
  !integer(IP_POS), public :: QGRID
  !integer(IP_POS), public :: INVALID_POS

  ! 8grids, 15bit
  !integer(IP_POS), public, parameter :: SHIFT_BITS = 12
  !integer(IP_POS), public, parameter :: GBLOCK = 8
  !integer(IP_POS), public, parameter :: QGRID = 4096
  integer(IP_POS), public, parameter :: INVALID_POS = -32768

  ! 8grids, 24bit
  integer(4), public, parameter :: SHIFT_BITS = 21
  integer(4), public, parameter :: GBLOCK = 8
  integer(4), public, parameter :: QGRID = 2097152
  real(4),    public, parameter :: INVALID = -2147483648

  ! 8grids, 53bit
  !integer(8), public, parameter :: SHIFT_BITS = 50_8
  !integer(8), public, parameter :: GBLOCK = 8_8
  !integer(8), public, parameter :: QGRID = 1125899906842624_8
  !real(8),    public, parameter :: INVALID = -9223372036854775808_8

   type tracking_id
      integer(SP), allocatable :: id(:)
      integer(SP), allocatable :: irank(:)
      integer(SP), allocatable :: prank(:)
   end type tracking_id

   integer, parameter :: MAX_SPEC_AERO = 1

  !------------------------------------------------------------------------------
  !
  !++ Basic parameter for SDM
  !
  !------------------------------------------------------------------------------
  real(RP_MP), parameter :: LatHet = LHV0            ! Latent heat of water at 273.15K [J/kg]
  real(RP_MP), parameter :: Heat_C = 2.550E-2_RP_MP  ! thermal conductivity at 293K, 100kPa [J/m s K]
  real(RP_MP), parameter :: DNS_RL = DWATR           ! Density of liquid water [kg m-3]
  real(RP_MP), parameter :: Diff_C = 2.52E-5_RP_MP   ! Diffusion Constant [m2/s]
  real(RP_MP), parameter :: LatGas = LatHet / GasV_C
  real(RP_MP), parameter :: L_RL_K = LatHet * DNS_RL / Heat_C
  real(RP_MP), parameter :: RLRv_D = DNS_RL * GasV_C / Diff_C

  real(RP_MP), parameter :: LatHet_S = LHS0                        !< latent heat of sublimation at 0C [J/kg]
  real(RP_MP), parameter :: LatGas_S = LatHet_S / GasV_C
  real(RP_MP), parameter :: L_RL_K_S = LatHet_S * DNS_RL / Heat_C

  !------------------------------------------------------------------------------
  !
  !++ Parameter relating to microphysics
  !
  !------------------------------------------------------------------------------
  !real(RP_MP), parameter :: boltz = 1.38066E-23_RP_MP ! Boltzmann constant

  ! Molecular mass of sea salt (NaCl) contained as water-solble aerosol in S.D. [g]
  real(RP_MP), parameter :: mass_nacl = 58.44277_RP_MP

  ! Molecular mass of ammonium sulfate contained as water-solble aerosol in S.D. [g]
  ! real(RP_MP), parameter :: mass_amsul = 132.14_RP_MP
  ! Molecular mass of ammonium bisulfate contained as water-solble aerosol in S.D. [g]
  real(RP_MP), parameter :: mass_amsul = 115.11_RP_MP

  ! Degree of ion dissociation of ammonium sulfate and sea salt contained
  ! as water-soluble aerosol in super droplets
  real(RP_MP), parameter :: ion_amsul = 2.0_RP_MP, ion_nacl = 2.0_RP_MP

  ! Density of ammonium sulfate and sea salt [g/m3] contained as water-soluble aerosol in super droplets
  ! real(RP_MP), parameter :: rho_amsul = 1.769E+6_RP_MP, rho_nacl = 2.165E+6_RP_MP

  ! Density of ammonium bisulfate and sea salt [g/m3] contained as water-soluble aerosol in super droplets
  real(RP_MP), parameter :: rho_amsul = 1.78E+6_RP_MP, rho_nacl = 2.165E+6_RP_MP

  ! parameter for 3mode log-normal distribution under RICO-observation : Derksen(2009)
  real(RP_MP), parameter :: n1_amsul_derksn   = 118.E+6_RP_MP   !! [1/m3]
  real(RP_MP), parameter :: n2_amsul_derksn   = 11.E+6_RP_MP
  real(RP_MP), parameter :: n3_nacl_derksn    = 0.1E+6_RP_MP
  real(RP_MP), parameter :: rb1_amsul_derksn  = 1.9E-08_RP_MP   !! [m]
  real(RP_MP), parameter :: rb2_amsul_derksn  = 5.6E-08_RP_MP
  real(RP_MP), parameter :: rb3_nacl_derksn   = 8.0E-07_RP_MP
  real(RP_MP), parameter :: sgm1_amsul_derksn = 3.3_RP_MP       !! [-]
  real(RP_MP), parameter :: sgm2_amsul_derksn = 1.6_RP_MP
  real(RP_MP), parameter :: sgm3_nacl_derksn  = 2.2_RP_MP
  real(RP_MP), parameter :: rmax_amsul_derksn = 5.0E-06_RP_MP   !! [m]
  real(RP_MP), parameter :: rmax_nacl_derksn  = 5.0E-06_RP_MP
  real(RP_MP), parameter :: rmin_amsul_derksn = 2.0E-09_RP_MP
  real(RP_MP), parameter :: rmin_nacl_derksn  = 1.0E-07_RP_MP
  ! parameter for 3mode log-nomiral distribution under RICO-observation : vanZanten(2011)
  real(RP_MP), parameter :: n1_amsul_zanten   = 90.E+6_RP_MP    !! [1/m3]
  real(RP_MP), parameter :: n2_amsul_zanten   = 15.E+6_RP_MP
  real(RP_MP), parameter :: rb1_amsul_zanten  = 3.0E-08_RP_MP   !! [m]
  real(RP_MP), parameter :: rb2_amsul_zanten  = 1.4E-07_RP_MP
  real(RP_MP), parameter :: sgm1_amsul_zanten = 1.28_RP_MP      !! [-]
  real(RP_MP), parameter :: sgm2_amsul_zanten = 1.75_RP_MP
  real(RP_MP), parameter :: rmax_amsul_zanten = 5.0E-06_RP_MP   !! [m]
  real(RP_MP), parameter :: rmin_amsul_zanten = 1.0E-08_RP_MP
  ! parameter for 3mode log-nomiral distribution under RICO-observation : modified vanZanten(2011)
  real(RP_MP), parameter :: rb_amsul_zanten_m   = 3.0E-08_RP_MP   !! [m]
  real(RP_MP), parameter :: sgm_amsul_zanten_m  = 1.28_RP_MP      !! [-]
  real(RP_MP), parameter :: rmax_amsul_zanten_m = 1.0E-07_RP_MP   !! [m]
  real(RP_MP), parameter :: rmin_amsul_zanten_m = 1.0E-08_RP_MP

  real(RP_MP), parameter :: Es_T_A = 2.53E+11_RP_MP  ! A[kg/m s2] : Es = A * exp(-B/T)
  real(RP_MP), parameter :: Es_T_B = 5.42E+3_RP_MP   ! B[K] : Es = A * exp(-B/T)
  real(RP_MP), parameter :: CurveF = 3.3E-7_RP_MP    !  Curvature term Const. a=CoruveF/T [m K]
  real(RP_MP), parameter :: ASL_FF = 4.3E-6_RP_MP    !  Cloud Condensation term Const. b=ASL_FF*(Ion*M)/ms [m3]

  integer, save :: num_threads

end module m_sdm_common
