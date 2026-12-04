!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM
!!
!! @par Description
!!          Condensation of water to the particles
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
module m_sdm_condensation_water
   !$ use omp_lib
   use scale_precision
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_IDX
  implicit none
  private
  public :: sdm_condevp, sdm_condevp_calc_coef, sdm_condevp_calc_evolution
  public :: sdm_condevp_mkinit, sdm_condevp_update, sdm_is_activated

contains
!OCL SERIAL
   subroutine sdm_condevp( &
    dim, QV, TEMP, PRES, Qdry, dt, &
    sd_num, sd_numasl, &
    idx, sd_asl, &
    sdm_aslmw, sdm_aslion,&
    sd_r )
    use scale_const, only: &
       t0   => CONST_TEM00, &
       EPSvap => CONST_EPSvap
    use scale_atmos_saturation, only: &
       ATMOS_SATURATION_pres2qsat_liq, &
       ATMOS_SATURATION_psat_liq
    use m_sdm_common, only: &
       RLRv_D, LatGas, L_RL_K, CurveF, ASL_FF, MAX_SPEC_AERO, &
       DNS_RL, LatHet, GasV_C
    ! grid
    integer, intent(in)  :: dim
    real(RP), intent(in) :: QV(dim)   ! Water vapor mixing ratio
    real(RP), intent(in) :: TEMP(dim) ! Temperature
    real(RP), intent(in) :: PRES(dim) ! Pressure
    real(RP), intent(in) :: Qdry(dim)
    real(DP), intent(in) :: dt  ! tims step of {condensation/evaporation} process
    ! particle
    integer,  intent(in)    :: sd_num      ! number of super-droplets
    integer,  intent(in)    :: sd_numasl   ! number of kind of chemical material contained as water-soluble aerosol in super droplets
    integer(IP_IDX), intent(in)  :: idx(1:sd_num)   ! index[k/real] of super-droplets
    real(RP_MP), intent(in) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    real(RP_MP), intent(in) :: sdm_aslmw(sd_numasl)
    real(RP_MP), intent(in) :: sdm_aslion(sd_numasl)

    real(RP_MP), intent(inout) :: sd_r(1:sd_num) ! equivalent radius of super-droplets

    ! Work variables
    real(RP) :: Es(dim)
    real(RP) :: Qsat
    real(RP_MP) :: SS(dim)
    real(RP_MP) :: dtivfdk_grid(dim)
    real(RP_MP) :: eq_a_grid(dim)
    real(RP_MP) :: eq_b_sd(sd_num)
    integer(2) :: substep_sd(sd_num)
    real(RP_MP) :: crd_sd(sd_num)
    real(RP_MP) :: res_sd(sd_num)
    integer(IP_IDX) :: idx_tmp(sd_num)
    real(RP_MP) :: sd_r_tmp(sd_num)
    real(RP_MP) :: eq_b_sd_tmp(sd_num)

    real(RP_MP) :: ivt       ! 1.d0 / t_sd
    real(RP_MP) :: Fac_dd    ! Fd in growth EQ.(R.R.Rogers)
    real(RP_MP) :: Fac_kk    ! Fk in growth EQ.(R.R.Rogers)
    real(RP_MP) :: Rc        ! Rc
    real(RP_MP) :: Ri        ! Ri
    real(RP_MP) :: dtivfdk   ! dt / ( Fk + Td )
    real(RP_MP) :: a         ! temporary
    real(RP_MP) :: a3        ! temporary
    real(RP_MP) :: b         ! temporary
    real(RP_MP) :: eq_a      ! temporary for growth EQ.
    real(RP_MP) :: eq_b      ! temporary for growth EQ.
    real(RP_MP) :: eq_c      ! temporary for growth EQ.
    ! for implicit euler method
    real(RP_MP) :: crd       ! sd_r before interation
    real(RP_MP) :: rdi       ! sd_r after interation
    real(RP_MP) :: rd2       ! temporary for interation
    real(RP_MP) :: rd3       ! temporary for interation
    real(RP_MP) :: rd5       ! temporary for interation
    real(RP_MP) :: dterm1    ! temporary for interation
    real(RP_MP) :: dterm2    ! temporary for interation
    real(RP_MP) :: f
    real(RP_MP) :: dr2
    real(RP_MP) :: res
    real(RP_MP) :: tendency
    real(RP_MP) :: ivtd_ri2
    real(RP_MP) :: dtivfdk_sub
    real(RP_MP) :: limit
    real(RP_MP) :: r2
    real(RP_MP) :: sol
    integer :: substep
    integer :: steps
    logical :: flag_ss
    real(RP_MP) :: res_max
    integer :: nlist, mlist
    integer :: list(sd_num), list2(sd_num)

    ! factorization
    integer(DP) :: fac, fac_cubed, fac_aero
    real(RP_MP) :: RLRv_D_fac, L_RL_K_fac, CurveF_fac, ASL_FF_fac
    real(RP_MP) :: tdeg, Heat_dry, Heat_vapor, Heat_C_new, Diff_C_new
    real(RP_MP) :: RLRv_D_fac_new, L_RL_K_fac_new

    ! Parameters
    integer, parameter :: itr = 20   ! iteration number
    real(RP_MP) :: error

    integer :: i, l, n, m, s, t
    logical :: flag_is_cloud_droplet

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3
    fac_aero  = 10_8**12 ! [g to pg]
    ! factorization
    RLRv_D_fac = RLRv_D * fac / fac_cubed ! [m to um]
    L_RL_K_fac = L_RL_K * fac / fac_cubed ! [m to um] and 10**(-6) for saturation water vapor pressure
    CurveF_fac = CurveF * fac       ! [m to um]
    ASL_FF_fac = ASL_FF * fac_cubed / fac_aero ! [m to um] and 10**(-12) [pg to g]
    ! factor
    r2 = 2.0_RP_MP

    if( RP_MP == DP ) then
       error = 1.0E-6_RP_MP
    elseif( RP_MP == SP ) then
       error = 1.0E-2_RP_MP
    endif

    !### Calculate degree of super-saturation ###!
    call ATMOS_SATURATION_psat_liq( dim, 1, dim, TEMP(:), Es(:) )
    !call ATMOS_SATURATION_pres2qsat_liq( dim, 1, dim, TEMP(:), PRES(:), Qdry(:), Qsat(:) )
    do n = 1, dim
       Qsat = EPSvap * Qdry(n) * Es(n) / ( PRES(n) - Es(n) )
       Ss(n) = QV(n) / Qsat - 1.0_RP
    enddo

    do n = 1, dim
       ivt     = 1.0_RP_MP / TEMP(n)

       Fac_dd  = RLRv_D_fac * TEMP(n) / Es(n)
       Fac_kk  = ( LatGas*ivt - 1.0_RP ) * L_RL_K_fac * ivt

!!$       ! original SDM code
!!$       !!!!!!! Diffusion coefficient [m^2/s] (Beard and Pruppacher, 1971) !!!!!!!
!!$       Diff_C_new = ( 0.211_RP * (( TEMP(n) / t0 ) ** 1.94_RP )*( 1013.25E2_RP / PRES(n) )) * 1.0E-4_RP
!!$
!!$       !!!!!! Thermal conductivity [J/(m s K)] (Beard and Pruppacher, 1971) !!!!!!!!!
!!$       tdeg = TEMP(n) - t0
!!$       Heat_dry   = (( 5.69_RP + 1.68E-2_RP * tdeg ) * 1.0E-5_RP )  ! Thermal conductivity of dry air [cal/(cm*s*C)]
!!$       Heat_vapor = (( 3.73_RP + 2.00E-2_RP * tdeg ) * 1.0E-5_RP )  ! Thermal conductivity of vapor [cal/(cm*s*C)]
!!$       ! Thermal conductivity of moist air [J/(m*s*K)]
!!$       ! It is not clear which definition of cal was used in Beard and Pruppacher (1971)
!!$       ! We adopted the thermochemical calorie: 1 cal_th = 4.184 J
!!$       Heat_C_new = ( Heat_dry * ( 1.0_RP - ( 1.17_RP - 1.02_RP * ( Heat_vapor / Heat_dry )) * QV(n) )) * 4.184_RP * 1.0E+2_RP
!!$
!!$       L_RL_K_fac_new = LatHet * DNS_RL / Heat_C_new * fac / fac_cubed
!!$       RLRv_D_fac_new = DNS_RL * GasV_C / Diff_C_new * fac / fac_cubed
!!$
!!$       Fac_dd  = RLRv_D_fac_new * TEMP(n) / Es(n)
!!$       Fac_kk  = ( LatGas*ivt - 1.0_RP ) * L_RL_K_fac_new * ivt

       eq_a_grid(n)    = CurveF_fac * ivt
       dtivFdk_grid(n) = dt / ( Fac_dd + Fac_kk )
    enddo

    ! curvature effect term
    do n = 1, sd_num
       eq_b_sd(n) = 0.0_RP_MP
!OCL UNROLL('full'),NOSWP
       do t = 1, MAX_SPEC_AERO
          eq_b_sd(n) = eq_b_sd(n) + sd_asl(n,t) * sdm_aslion(t) / sdm_aslmw(t)
       end do
       eq_b_sd(n) = eq_b_sd(n) * ASL_FF_fac
    enddo

    l=0
    do i = 1, dim
       if( Ss(i) >= 0 ) then
          l = l + 1
       endif
    enddo

    ! case that all grids meet unsaturated condition
    if( l == 0 ) then

       !$omp simd
       do n = 1, sd_num
          ! current equivalent radius
          crd_sd(n) = sd_r(n)
          ! residual
          res_sd(n) = 0
       enddo

       limit = 0.8_RP_MP
       ! haze droplets
       ! vectorization with redundant calculation
       flag_is_cloud_droplet = .false.
       !$omp simd
       do n=1,sd_num

          !### Skip invalid super-droplets ###!

          i = idx(n)
          if( i<=0 ) cycle

          !### Get the location and variables of Super-Droplets ###!

          dtivFdk = dtivFdk_grid(i)
          eq_a    = eq_a_grid(i)
          eq_c    = Ss(i)

          !### Set parameters for growth EQ. of the radius ###!
          eq_b    = eq_b_sd(n)

          !### advance the particle radius ###!

          ! current equivalent radius
          crd = sd_r(n)

          ! critical radius
          if( crd * crd * eq_a >= 3*eq_b ) then
             ! dt = 0
             dtivFdk = 0
             flag_is_cloud_droplet = .true.
          endif

          ! initial value
          rdi = crd
          rd2 = rdi * rdi

          !== iteration ( newton-raphson method ) ==!

          ! Considering Kohler-curve (R.R.Rogers)

          ! 1st iteration
          rd3 = rd2 * rdi
          dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
          dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

          f = rd3 * ( rd2 -  crd * crd ) - dterm1
          dr2 = f / dterm2
          !res = abs(dr2)

          ! limiter
          dr2 = min(dr2, limit)
          ! update
          rd2 = rd2 - rd2 * dr2
          rdi = sqrt(rd2)

          ! 2nd iteration
          rd3 = rd2 * rdi
          dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
          dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

          f = rd3 * ( rd2 -  crd * crd ) - dterm1
          dr2 = f / dterm2
          res = abs(dr2)

          ! limiter
          dr2 = min(dr2, limit)
          ! update
          rd2 = rd2 - rd2 * dr2
          rdi = sqrt(rd2)

          ! store current value and residual
          sd_r(n) = rdi
          res_sd(n) = res

       enddo

       res_max = maxval(res_sd)
       m = 2
       do while( res_max>= error .and. m<=itr )

          !$omp simd
          do n = 1, sd_num
             ! residual
             res_sd(n) = 0
          enddo

          !$omp simd
          do n=1,sd_num

             !### Skip invalid super-droplets ###!

             i = idx(n)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i)
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd(n)

             !### advance the particle radius ###!

             ! current equivalent radius
             crd = crd_sd(n)

             ! critical radius
             if( crd * crd * eq_a >= 3*eq_b ) then
                ! dt = 0
                dtivFdk = 0
             endif

             ! initial value
             rdi = sd_r(n)
             rd2 = rdi * rdi

             !== iteration ( newton-raphson method ) ==!

             ! Considering Kohler-curve (R.R.Rogers)

             ! 1st iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             !res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! 2nd iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! store current value and residual
             sd_r(n) = rdi
             res_sd(n) = res

          enddo

          res_max = maxval(res_sd)
          m = m + 2

       enddo

       if( flag_is_cloud_droplet ) then

          ! cloud and rain droplets
          ! one by one calculation
          do n=1, sd_num

             !### Skip invalid super-droplets ###!

             i = idx(n)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i)
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd(n)

             !### advance the particle radius ###!

             ! current equivalent radius
             rdi = sd_r(n)

             ! critical radius
             Rc = 3* eq_b / eq_a
             if( rdi*rdi < Rc ) cycle

             Rc = sqrt(eq_b/eq_a*3)

             ! inflection point radius of equation for newton method
             Ri = sqrt(eq_b/eq_a*5)

             ! stable step for newton method (unique solution for f=0 and f' is always positive)
             !substep = substep_sd(n)
             substep = ceiling( 1.1_RP_MP / (12.5_RP_MP/(dtivFdk)*eq_b/eq_a**2*Ri))
             dtivFdk_sub = dtivFdk / substep

             ! for bisection method
             if( substep>=4 ) then

                ! Radius where dissolution effect is negligible compared to the curvature effect
                rdi = Ri * r2
                rd2 = rdi * rdi
                rd3 = rd2 * rdi
                ! inverse of tendency for condensational growth
                dterm1 = 2.0_RP_MP * dtivFdk_sub * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                ivtd_ri2 = rd3 / dterm1

                rdi = Rc
                crd = sd_r(n)
                rd2 = rdi * rdi
                rd3 = rd2 * rdi
                rd5 = rd3 * rd2

                dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                sol = ( rd5 - rd3 * crd * crd - dterm1 )

             endif

             rdi = sd_r(n)
             rd2 = rdi * rdi

             s=0
             ! loop for substep
             do

                crd = rdi
                ! tendency for condensational growth (divided by factor)
                tendency = ( rdi*rd2*eq_c + (eq_b-eq_a*rd2) )

                ! unique solution in whole domain
                if( substep -s <= 1 ) then
                   steps = 1
                   rdi = crd

                   ! for unresolved activation / deactivation process
                   ! at most one solution in R < Rc
                elseif( crd < Rc ) then ! stable
                   steps = substep-s
                   rdi = crd

                elseif( substep <= 3 ) then
                   steps = 1
                   rdi = crd

                   ! position of the solution is unknown case
                   ! search using bisection method
                   ! if a solution exists where R < Rc
                elseif( crd >= Rc .and. tendency < 0 .and. sol > 0 ) then
                   steps = substep - s
                   rdi = Rc*0.5_RP_MP
                   rd2 = rdi * rdi

                   ! search position of a solution for fast evaporation
                elseif( crd >= Ri*r2 .and. tendency < 0 ) then
                   steps = int( abs( ( (Ri*r2)**2 - crd * crd ) *ivtd_ri2 ) )
                   steps = min( max(steps,1), substep-s)
                   rdi = crd

                   ! small step search
                else
                   steps = 1
                   rdi = crd
                endif

                s = s + steps
                dtivFdk = dtivFdk_sub * steps

                !== iteration ( newton-raphson method ) ==!
                do l=1,itr

                   ! Considering Kohler-curve (R.R.Rogers)

                   rd3 = rd2 * rdi
                   dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                   dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

                   f = rd3 * ( rd2 -  crd * crd ) - dterm1
                   dr2 = f / dterm2
                   res = abs(dr2)

                   ! limiter
                   dr2 = min(dr2, limit)
                   ! update
                   rd2 = rd2 - rd2 * dr2
                   rdi = sqrt(rd2)

                   if( res < error ) then
                      exit
                   endif

                enddo

                if( s == substep ) then
                   exit
                endif

             enddo

             sd_r(n) = rdi

          end do

       endif

    else

       ! number of substeps to guarantee unique solution for newton method
       !$omp simd
       do n = 1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          dtivFdk = dtivFdk_grid(i)
          eq_a    = eq_a_grid(i)
          eq_b    = eq_b_sd(n)
          !eq_c    = Ss(i)

          ! inflection point radius of equation for newton method
          Ri = sqrt(eq_b/eq_a*5)

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          ! 1.1 => stablization factor
          substep_sd(n) = ceiling( 1.1_RP_MP / (12.5_RP_MP/(dtivFdk)*eq_b/eq_a**2*Ri))

       enddo

       l = 0
       m = 0
       !OCL SIMD
       do n = 1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          ! 1.1 => stablization factor
          substep = substep_sd(n)

          if( substep == 1 ) then
             l = l + 1
             list(l) = n
          else
             m = m + 1
             list2(m) = n
          endif

       enddo

       nlist = l
       mlist = m

       !$omp simd
       do l = 1, nlist
          n = list(l)
          ! current equivalent radius
          crd_sd(l) = sd_r(n)
          sd_r_tmp(l) = sd_r(n)
          eq_b_sd_tmp(l) = eq_b_sd(n)
          idx_tmp(l) = idx(n)
       enddo

       limit = 0.8_RP_MP

       ! substep = 1
       ! vectorization with redundant calculation
       res_max = error + 1.0_RP_MP
       m = 0
       do while( res_max>= error .and. m<=itr )

          !$omp simd
          do l = 1, nlist
             ! residual
             res_sd(l) = 0
          enddo

          !$omp simd
          do l = 1, nlist

             !### Skip invalid super-droplets ###!

             i = idx_tmp(l)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i)
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd_tmp(l)

             !### advance the particle radius ###!

             ! current equivalent radius
             crd = crd_sd(l)

             ! initial value
             rdi = sd_r_tmp(l)
             rd2 = rdi * rdi

             !== iteration ( newton-raphson method ) ==!

             ! Considering Kohler-curve (R.R.Rogers)

             ! 1st iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             !res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! 2nd iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! store current value and residual
             sd_r_tmp(l) = rdi
             res_sd(l) = res

          enddo

          res_max = maxval(res_sd(1:nlist))
          m = m + 2

       enddo

       !$omp simd
       do l = 1, nlist
          n = list(l)
          sd_r(n) = sd_r_tmp(l)
       enddo

       ! substep > 1
       ! one by one calculation
       do m=1, mlist
          n = list2(m)

          !### Skip invalid super-droplets ###!

          i = idx(n)

          !### Get the location and variables of Super-Droplets ###!

          dtivFdk = dtivFdk_grid(i)
          eq_a    = eq_a_grid(i)
          eq_c    = Ss(i)

          !### Set parameters for growth EQ. of the radius ###!
          eq_b    = eq_b_sd(n)

          !### advance the particle radius ###!

          ! critical radius
          Rc = sqrt(eq_b/eq_a*3)
          ! inflection point radius of equation for newton method
          Ri = sqrt(eq_b/eq_a*5)

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          substep = substep_sd(n)
          dtivFdk_sub = dtivFdk / substep

          ! whether super saturation is greater than critical super saturation or not
          a  = 0
          a3 = 7
          b  = 1
          if( eq_c > 0 ) then
             a  = eq_a / eq_c
             b  = eq_b / eq_c
             a3 = a * a * a
          endif
          if( a3 < b*(27.0_RP_MP/4.0_RP_MP) ) then
             flag_ss = .true.
          else
             flag_ss = .false.
          endif

          ! for bisection method
          if( substep>=4 ) then

             ! Radius where dissolution effect is negligible compared to the curvature effect
             rdi = Ri * r2
             rd2 = rdi * rdi
             rd3 = rd2 * rdi
             ! inverse of tendency for condensational growth
             dterm1 = 2.0_RP_MP * dtivFdk_sub * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             ivtd_ri2 = rd3 / dterm1

             if( .not. flag_ss ) then
                rdi = Rc
             elseif( flag_ss ) then
                rdi = Ri
             endif

             crd = sd_r(n)
             rd2 = rdi * rdi
             rd3 = rd2 * rdi
             rd5 = rd3 * rd2

             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             sol = ( rd5 - rd3 * crd * crd - dterm1 )

          endif

          rdi = sd_r(n)
          rd2 = rdi * rdi

          s=0
          ! loop for substep
          do

             crd = rdi
             ! tendency for condensational growth (divided by factor)
             if( .not. flag_ss ) then
                tendency = ( rdi*rd2*eq_c + (eq_b-eq_a*rd2) )
             endif

             ! unique solution in whole domain
             if( substep -s <= 1 ) then
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP

                ! for unresolved activation / deactivation process
                ! at most one solution in R < Rc
             elseif( .not. flag_ss .and. crd < Rc ) then ! stable
                steps = substep-s
                rdi = crd
                limit = 0.8_RP_MP
                ! at most one solution in R >> Ri
             elseif( .not. flag_ss .and. crd >= Ri*r2 .and. tendency >= 0) then ! unstable
                steps = substep-s
                ! set large initial value to avoid computational mode
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP
             elseif( flag_ss .and. crd >= Ri*r2 ) then ! activated
                steps = substep-s
                ! set large initial value to avoid computational mode
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP

             elseif( substep <= 3 ) then
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP

                ! position of the solution is unknown case
                ! search using bisection method
                ! if a solution exists where R < Rc
             elseif( .not. flag_ss .and. crd >= Rc .and. tendency < 0 .and. sol > 0 ) then
                steps = substep - s
                rdi = Rc*0.5_RP_MP
                rd2 = rdi * rdi
                limit = 0.8_RP_MP
                ! if a droplet is activated and solution exists where R > Ri
             elseif( flag_ss .and. crd >= Rc .and. sol < 0 ) then
                ! set large initial value
                steps = substep - s
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP
                ! large step for R < Rc
             elseif( flag_ss .and. sol < 0 ) then
                ! set large initial value
                steps = substep - s
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP

                ! search position of a solution for fast evaporation
             elseif( .not. flag_ss .and. crd >= Ri*r2 .and. tendency < 0 ) then
                steps = int( abs( ( (Ri*r2)**2 - crd * crd ) *ivtd_ri2 ) )
                steps = min( max(steps,1), substep-s)
                rdi = crd
                limit = 0.8_RP_MP

                ! small step search
             else
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP
             endif

             s = s + steps
             dtivFdk = dtivFdk_sub * steps

             !== iteration ( newton-raphson method ) ==!
             do l=1,itr

                ! Considering Kohler-curve (R.R.Rogers)

                rd3 = rd2 * rdi
                dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

                f = rd3 * ( rd2 -  crd * crd ) - dterm1
                dr2 = f / dterm2
                res = abs(dr2)

                ! limiter
                dr2 = min(dr2, limit)
                ! update
                rd2 = rd2 - rd2 * dr2
                rdi = sqrt(rd2)

                if( res < error ) then
                   exit
                endif

             enddo

             if( s == substep ) then
                exit
             endif

          enddo

          sd_r(n) = rdi

       end do

    endif

    return
  end subroutine sdm_condevp

!OCL SERIAL
   subroutine sdm_condevp_calc_coef( &
    dim, QV, TEMP, PRES, Qdry, dt, &
    SS, eq_a_grid, dtivfdk_grid )
    use scale_const, only: &
       t0   => CONST_TEM00, &
       EPSvap => CONST_EPSvap
    use scale_atmos_saturation, only: &
       ATMOS_SATURATION_pres2qsat_liq, &
       ATMOS_SATURATION_psat_liq
    use m_sdm_common, only: &
       RLRv_D, LatGas, L_RL_K, CurveF, ASL_FF, MAX_SPEC_AERO, &
       DNS_RL, LatHet, GasV_C
    ! grid
    integer, intent(in)  :: dim
    real(RP), intent(in) :: QV(dim)   ! Water vapor mixing ratio
    real(RP), intent(in) :: TEMP(dim) ! Temperature
    real(RP), intent(in) :: PRES(dim) ! Pressure
    real(RP), intent(in) :: Qdry(dim)
    real(DP), intent(in) :: dt  ! tims step of {condensation/evaporation} process

    real(RP_MP), intent(out) :: SS(dim)
    real(RP_MP), intent(out) :: eq_a_grid(dim)
    real(RP_MP), intent(out) :: dtivfdk_grid(dim)

    ! Work variables
    real(RP) :: Es(dim)
    real(RP) :: Qsat
    real(RP_MP) :: ivt       ! 1.d0 / t_sd
    real(RP_MP) :: Fac_dd    ! Fd in growth EQ.(R.R.Rogers)
    real(RP_MP) :: Fac_kk    ! Fk in growth EQ.(R.R.Rogers)

    ! factorization
    integer(DP) :: fac, fac_cubed, fac_aero
    real(RP_MP) :: RLRv_D_fac, L_RL_K_fac, CurveF_fac, ASL_FF_fac
    real(RP_MP) :: tdeg, Heat_dry, Heat_vapor, Heat_C_new, Diff_C_new
    real(RP_MP) :: RLRv_D_fac_new, L_RL_K_fac_new

    integer :: i, l, n, m, s, t
    logical :: flag_is_cloud_droplet

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3
    fac_aero  = 10_8**12 ! [g to pg]
    ! factorization
    RLRv_D_fac = RLRv_D * fac / fac_cubed ! [m to um]
    L_RL_K_fac = L_RL_K * fac / fac_cubed ! [m to um] and 10**(-6) for saturation water vapor pressure
    CurveF_fac = CurveF * fac             ! [m to um]
    ASL_FF_fac = ASL_FF * fac_cubed / fac_aero ! [m to um] and 10**(-12) [pg to g]

    !### Calculate degree of super-saturation ###!
    call ATMOS_SATURATION_psat_liq( dim, 1, dim, TEMP(:), Es(:) )
    !call ATMOS_SATURATION_pres2qsat_liq( dim, 1, dim, TEMP(:), PRES(:), Qdry(:), Qsat(:) )
    do n = 1, dim
       Qsat = EPSvap * Qdry(n) * Es(n) / ( PRES(n) - Es(n) )
       Ss(n) = QV(n) / Qsat - 1.0_RP
    enddo

    do n = 1, dim
       ivt     = 1.0_RP_MP / TEMP(n)

       Fac_dd  = RLRv_D_fac * TEMP(n) / Es(n)
       Fac_kk  = ( LatGas*ivt - 1.0_RP ) * L_RL_K_fac * ivt

!!$       ! original SDM code
!!$       !!!!!!! Diffusion coefficient [m^2/s] (Beard and Pruppacher, 1971) !!!!!!!
!!$       Diff_C_new = ( 0.211_RP * (( TEMP(n) / t0 ) ** 1.94_RP )*( 1013.25E2_RP / PRES(n) )) * 1.0E-4_RP
!!$
!!$       !!!!!! Thermal conductivity [J/(m s K)] (Beard and Pruppacher, 1971) !!!!!!!!!
!!$       tdeg = TEMP(n) - t0
!!$       Heat_dry   = (( 5.69_RP + 1.68E-2_RP * tdeg ) * 1.0E-5_RP )  ! Thermal conductivity of dry air [cal/(cm*s*C)]
!!$       Heat_vapor = (( 3.73_RP + 2.00E-2_RP * tdeg ) * 1.0E-5_RP )  ! Thermal conductivity of vapor [cal/(cm*s*C)]
!!$       ! Thermal conductivity of moist air [J/(m*s*K)]
!!$       ! It is not clear which definition of cal was used in Beard and Pruppacher (1971)
!!$       ! We adopted the thermochemical calorie: 1 cal_th = 4.184 J
!!$       Heat_C_new = ( Heat_dry * ( 1.0_RP - ( 1.17_RP - 1.02_RP * ( Heat_vapor / Heat_dry )) * QV(n) )) * 4.184_RP * 1.0E+2_RP
!!$
!!$       L_RL_K_fac_new = LatHet * DNS_RL / Heat_C_new * fac / fac_cubed
!!$       RLRv_D_fac_new = DNS_RL * GasV_C / Diff_C_new * fac / fac_cubed
!!$
!!$       Fac_dd  = RLRv_D_fac_new * TEMP(n) / Es(n)
!!$       Fac_kk  = ( LatGas*ivt - 1.0_RP ) * L_RL_K_fac_new * ivt

       eq_a_grid(n)    = CurveF_fac * ivt
       dtivFdk_grid(n) = dt / ( Fac_dd + Fac_kk )
    enddo

    return
 end subroutine sdm_condevp_calc_coef

!OCL SERIAL
   subroutine sdm_condevp_calc_evolution( &
    dim, SS, eq_a_grid, dtivfdk_grid, dt, ventilation, &
    sd_num, sd_numasl, &
    idx, sd_asl, &
    sdm_aslmw, sdm_aslion,&
    sd_r )
    ! use scale_const, only: &
    !     t0   => CONST_TEM00
    use scale_const, only: &
       EPSvap => CONST_EPSvap
    use scale_atmos_saturation, only: &
       ATMOS_SATURATION_pres2qsat_liq, &
       ATMOS_SATURATION_psat_liq
    use m_sdm_common, only: &
       RLRv_D, LatGas, L_RL_K, CurveF, ASL_FF, MAX_SPEC_AERO
    ! grid
    integer, intent(in)  :: dim
    real(RP_MP), intent(in) :: SS(dim)
    real(RP_MP), intent(in) :: eq_a_grid(dim)
    real(RP_MP), intent(in) :: dtivfdk_grid(dim)
    real(DP), intent(in) :: dt  ! tims step of {condensation/evaporation} process
    logical,  intent(in) :: ventilation ! ventilation factor of the super-droplets (SDM_condensation_ventilation)
    ! particle
    integer,  intent(in)    :: sd_num      ! number of super-droplets
    integer,  intent(in)    :: sd_numasl   ! number of kind of chemical material contained as water-soluble aerosol in super droplets
    integer(IP_IDX), intent(in)  :: idx(1:sd_num)   ! index[k/real] of super-droplets
    real(RP_MP), intent(in) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    real(RP_MP), intent(in) :: sdm_aslmw(sd_numasl)
    real(RP_MP), intent(in) :: sdm_aslion(sd_numasl)

    real(RP_MP), intent(inout) :: sd_r(1:sd_num) ! equivalent radius of super-droplets

    ! Work variables
    real(RP_MP) :: eq_b_sd(sd_num)
    integer(2) :: substep_sd(sd_num)
    real(RP_MP) :: crd_sd(sd_num)
    real(RP_MP) :: res_sd(sd_num)
    integer(IP_IDX) :: idx_tmp(sd_num)
    real(RP_MP) :: sd_r_tmp(sd_num)
    real(RP_MP) :: eq_b_sd_tmp(sd_num)
    real(RP_MP) :: fv_sd(sd_num)   ! ventilation factor at the radius before the step (1 without ventilation)

    real(RP_MP) :: ivt       ! 1.d0 / t_sd
    real(RP_MP) :: Fac_dd    ! Fd in growth EQ.(R.R.Rogers)
    real(RP_MP) :: Fac_kk    ! Fk in growth EQ.(R.R.Rogers)
    real(RP_MP) :: Rc        ! Rc
    real(RP_MP) :: Ri        ! Ri
    real(RP_MP) :: dtivfdk   ! dt / ( Fk + Td )
    real(RP_MP) :: a         ! temporary
    real(RP_MP) :: a3        ! temporary
    real(RP_MP) :: b         ! temporary
    real(RP_MP) :: eq_a      ! temporary for growth EQ.
    real(RP_MP) :: eq_b      ! temporary for growth EQ.
    real(RP_MP) :: eq_c      ! temporary for growth EQ.
    ! for implicit euler method
    real(RP_MP) :: crd       ! sd_r before interation
    real(RP_MP) :: rdi       ! sd_r after interation
    real(RP_MP) :: rd2       ! temporary for interation
    real(RP_MP) :: rd3       ! temporary for interation
    real(RP_MP) :: rd5       ! temporary for interation
    real(RP_MP) :: dterm1    ! temporary for interation
    real(RP_MP) :: dterm2    ! temporary for interation
    real(RP_MP) :: f
    real(RP_MP) :: dr2
    real(RP_MP) :: res
    real(RP_MP) :: tendency
    real(RP_MP) :: ivtd_ri2
    real(RP_MP) :: dtivfdk_sub
    real(RP_MP) :: limit
    real(RP_MP) :: r2
    real(RP_MP) :: sol
    integer :: substep
    integer :: steps
    logical :: flag_ss
    real(RP_MP) :: res_max
    integer :: nlist, mlist
    integer :: list(sd_num), list2(sd_num)

    ! factorization
    integer(DP) :: fac, fac_cubed, fac_aero
    real(RP_MP) :: RLRv_D_fac, L_RL_K_fac, CurveF_fac, ASL_FF_fac

    ! Parameters
    integer, parameter :: itr = 20   ! iteration number
    real(RP_MP) :: error

    integer :: i, l, n, m, s, t
    logical :: flag_is_cloud_droplet

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3
    fac_aero  = 10_8**12 ! [g to pg]
    ! factorization
    !RLRv_D_fac = RLRv_D * fac / fac_cubed ! [m to um]
    !L_RL_K_fac = L_RL_K * fac / fac_cubed ! [m to um] and 10**(-6) for saturation water vapor pressure
    !CurveF_fac = CurveF * fac       ! [m to um]
    ASL_FF_fac = ASL_FF * fac_cubed / fac_aero ! [m to um] and 10**(-12) [pg to g]
    ! factor
    r2 = 2.0_RP_MP

    if( RP_MP == DP ) then
       error = 1.0E-6_RP_MP
    elseif( RP_MP == SP ) then
       error = 1.0E-2_RP_MP
    endif

    ! curvature effect term
    do n = 1, sd_num
       eq_b_sd(n) = 0.0_RP_MP
!OCL UNROLL('full'),NOSWP
       do t = 1, MAX_SPEC_AERO
          eq_b_sd(n) = eq_b_sd(n) + sd_asl(n,t) * sdm_aslion(t) / sdm_aslmw(t)
       end do
       eq_b_sd(n) = eq_b_sd(n) * ASL_FF_fac
    enddo

    if( ventilation ) then
       do n = 1, sd_num
          fv_sd(n) = sdm_ventilation_factor( sd_r(n) )
       enddo
    else
       fv_sd(:) = 1.0_RP_MP
    endif

    l=0
    do i = 1, dim
       if( Ss(i) >= 0 ) then
          l = l + 1
       endif
    enddo

    ! case that all grids meet unsaturated condition
    if( l == 0 ) then

       !$omp simd
       do n = 1, sd_num
          ! current equivalent radius
          crd_sd(n) = sd_r(n)
          ! residual
          res_sd(n) = 0
       enddo

       limit = 0.8_RP_MP
       ! haze droplets
       ! vectorization with redundant calculation
       flag_is_cloud_droplet = .false.
       !$omp simd
       do n=1,sd_num

          !### Skip invalid super-droplets ###!

          i = idx(n)
          if( i<=0 ) cycle

          !### Get the location and variables of Super-Droplets ###!

          dtivFdk = dtivFdk_grid(i) * fv_sd(n)
          eq_a    = eq_a_grid(i)
          eq_c    = Ss(i)

          !### Set parameters for growth EQ. of the radius ###!
          eq_b    = eq_b_sd(n)

          !### advance the particle radius ###!

          ! current equivalent radius
          crd = sd_r(n)

          ! critical radius
          if( crd * crd * eq_a >= 3*eq_b ) then
             ! dt = 0
             dtivFdk = 0
             flag_is_cloud_droplet = .true.
          endif

          ! initial value
          rdi = crd
          rd2 = rdi * rdi

          !== iteration ( newton-raphson method ) ==!

          ! Considering Kohler-curve (R.R.Rogers)

          ! 1st iteration
          rd3 = rd2 * rdi
          dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
          dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

          f = rd3 * ( rd2 -  crd * crd ) - dterm1
          dr2 = f / dterm2
          !res = abs(dr2)

          ! limiter
          dr2 = min(dr2, limit)
          ! update
          rd2 = rd2 - rd2 * dr2
          rdi = sqrt(rd2)

          ! 2nd iteration
          rd3 = rd2 * rdi
          dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
          dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

          f = rd3 * ( rd2 -  crd * crd ) - dterm1
          dr2 = f / dterm2
          res = abs(dr2)

          ! limiter
          dr2 = min(dr2, limit)
          ! update
          rd2 = rd2 - rd2 * dr2
          rdi = sqrt(rd2)

          ! store current value and residual
          sd_r(n) = rdi
          res_sd(n) = res

       enddo

       res_max = maxval(res_sd)
       m = 2
       do while( res_max>= error .and. m<=itr )

          !$omp simd
          do n = 1, sd_num
             ! residual
             res_sd(n) = 0
          enddo

          !$omp simd
          do n=1,sd_num

             !### Skip invalid super-droplets ###!

             i = idx(n)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i) * fv_sd(n)
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd(n)

             !### advance the particle radius ###!

             ! current equivalent radius
             crd = crd_sd(n)

             ! critical radius
             if( crd * crd * eq_a >= 3*eq_b ) then
                ! dt = 0
                dtivFdk = 0
             endif

             ! initial value
             rdi = sd_r(n)
             rd2 = rdi * rdi

             !== iteration ( newton-raphson method ) ==!

             ! Considering Kohler-curve (R.R.Rogers)

             ! 1st iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             !res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! 2nd iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! store current value and residual
             sd_r(n) = rdi
             res_sd(n) = res

          enddo

          res_max = maxval(res_sd)
          m = m + 2

       enddo

       if( flag_is_cloud_droplet ) then

          ! cloud and rain droplets
          ! one by one calculation
          do n=1, sd_num

             !### Skip invalid super-droplets ###!

             i = idx(n)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i) * fv_sd(n)
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd(n)

             !### advance the particle radius ###!

             ! current equivalent radius
             rdi = sd_r(n)

             ! critical radius
             Rc = 3* eq_b / eq_a
             if( rdi*rdi < Rc ) cycle

             Rc = sqrt(eq_b/eq_a*3)

             ! inflection point radius of equation for newton method
             Ri = sqrt(eq_b/eq_a*5)

             ! stable step for newton method (unique solution for f=0 and f' is always positive)
             !substep = substep_sd(n)
             substep = ceiling( 1.1_RP_MP / (12.5_RP_MP/(dtivFdk)*eq_b/eq_a**2*Ri))
             dtivFdk_sub = dtivFdk / substep

             ! for bisection method
             if( substep>=4 ) then

                ! Radius where dissolution effect is negligible compared to the curvature effect
                rdi = Ri * r2
                rd2 = rdi * rdi
                rd3 = rd2 * rdi
                ! inverse of tendency for condensational growth
                dterm1 = 2.0_RP_MP * dtivFdk_sub * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                ivtd_ri2 = rd3 / dterm1

                rdi = Rc
                crd = sd_r(n)
                rd2 = rdi * rdi
                rd3 = rd2 * rdi
                rd5 = rd3 * rd2

                dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                sol = ( rd5 - rd3 * crd * crd - dterm1 )

             endif

             rdi = sd_r(n)
             rd2 = rdi * rdi

             s=0
             ! loop for substep
             do

                crd = rdi
                ! tendency for condensational growth (divided by factor)
                tendency = ( rdi*rd2*eq_c + (eq_b-eq_a*rd2) )

                ! unique solution in whole domain
                if( substep -s <= 1 ) then
                   steps = 1
                   rdi = crd

                   ! for unresolved activation / deactivation process
                   ! at most one solution in R < Rc
                elseif( crd < Rc ) then ! stable
                   steps = substep-s
                   rdi = crd

                elseif( substep <= 3 ) then
                   steps = 1
                   rdi = crd

                   ! position of the solution is unknown case
                   ! search using bisection method
                   ! if a solution exists where R < Rc
                elseif( crd >= Rc .and. tendency < 0 .and. sol > 0 ) then
                   steps = substep - s
                   rdi = Rc*0.5_RP_MP
                   rd2 = rdi * rdi

                   ! search position of a solution for fast evaporation
                elseif( crd >= Ri*r2 .and. tendency < 0 ) then
                   steps = int( abs( ( (Ri*r2)**2 - crd * crd ) *ivtd_ri2 ) )
                   steps = min( max(steps,1), substep-s)
                   rdi = crd

                   ! small step search
                else
                   steps = 1
                   rdi = crd
                endif

                s = s + steps
                dtivFdk = dtivFdk_sub * steps

                !== iteration ( newton-raphson method ) ==!
                do l=1,itr

                   ! Considering Kohler-curve (R.R.Rogers)

                   rd3 = rd2 * rdi
                   dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                   dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

                   f = rd3 * ( rd2 -  crd * crd ) - dterm1
                   dr2 = f / dterm2
                   res = abs(dr2)

                   ! limiter
                   dr2 = min(dr2, limit)
                   ! update
                   rd2 = rd2 - rd2 * dr2
                   rdi = sqrt(rd2)

                   if( res < error ) then
                      exit
                   endif

                enddo

                if( s == substep ) then
                   exit
                endif

             enddo

             sd_r(n) = rdi

          end do

       endif

    else

       ! number of substeps to guarantee unique solution for newton method
       !$omp simd
       do n = 1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          dtivFdk = dtivFdk_grid(i) * fv_sd(n)
          eq_a    = eq_a_grid(i)
          eq_b    = eq_b_sd(n)
          !eq_c    = Ss(i)

          ! inflection point radius of equation for newton method
          Ri = sqrt(eq_b/eq_a*5)

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          ! 1.1 => stablization factor
          substep_sd(n) = ceiling( 1.1_RP_MP / (12.5_RP_MP/(dtivFdk)*eq_b/eq_a**2*Ri))

       enddo

       l = 0
       m = 0
       !OCL SIMD
       do n = 1, sd_num

          i = idx(n)
          if( i<=0 ) cycle

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          ! 1.1 => stablization factor
          substep = substep_sd(n)

          if( substep == 1 ) then
             l = l + 1
             list(l) = n
          else
             m = m + 1
             list2(m) = n
          endif

       enddo

       nlist = l
       mlist = m

       !$omp simd
       do l = 1, nlist
          n = list(l)
          ! current equivalent radius
          crd_sd(l) = sd_r(n)
          sd_r_tmp(l) = sd_r(n)
          eq_b_sd_tmp(l) = eq_b_sd(n)
          idx_tmp(l) = idx(n)
       enddo

       limit = 0.8_RP_MP

       ! substep = 1
       ! vectorization with redundant calculation
       res_max = error + 1.0_RP_MP
       m = 0
       do while( res_max>= error .and. m<=itr )

          !$omp simd
          do l = 1, nlist
             ! residual
             res_sd(l) = 0
          enddo

          !$omp simd
          do l = 1, nlist

             !### Skip invalid super-droplets ###!

             i = idx_tmp(l)
             if( i<=0 ) cycle

             !### Get the location and variables of Super-Droplets ###!

             dtivFdk = dtivFdk_grid(i) * fv_sd(list(l))
             eq_a    = eq_a_grid(i)
             eq_c    = Ss(i)

             !### Set parameters for growth EQ. of the radius ###!
             eq_b    = eq_b_sd_tmp(l)

             !### advance the particle radius ###!

             ! current equivalent radius
             crd = crd_sd(l)

             ! initial value
             rdi = sd_r_tmp(l)
             rd2 = rdi * rdi

             !== iteration ( newton-raphson method ) ==!

             ! Considering Kohler-curve (R.R.Rogers)

             ! 1st iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             !res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! 2nd iteration
             rd3 = rd2 * rdi
             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

             f = rd3 * ( rd2 -  crd * crd ) - dterm1
             dr2 = f / dterm2
             res = abs(dr2)

             ! limiter
             dr2 = min(dr2, limit)
             ! update
             rd2 = rd2 - rd2 * dr2
             rdi = sqrt(rd2)

             ! store current value and residual
             sd_r_tmp(l) = rdi
             res_sd(l) = res

          enddo

          res_max = maxval(res_sd(1:nlist))
          m = m + 2

       enddo

       !$omp simd
       do l = 1, nlist
          n = list(l)
          sd_r(n) = sd_r_tmp(l)
       enddo

       ! substep > 1
       ! one by one calculation
       do m=1, mlist
          n = list2(m)

          !### Skip invalid super-droplets ###!

          i = idx(n)

          !### Get the location and variables of Super-Droplets ###!

          dtivFdk = dtivFdk_grid(i) * fv_sd(n)
          eq_a    = eq_a_grid(i)
          eq_c    = Ss(i)

          !### Set parameters for growth EQ. of the radius ###!
          eq_b    = eq_b_sd(n)

          !### advance the particle radius ###!

          ! critical radius
          Rc = sqrt(eq_b/eq_a*3)
          ! inflection point radius of equation for newton method
          Ri = sqrt(eq_b/eq_a*5)

          ! stable step for newton method (unique solution for f=0 and f' is always positive)
          substep = substep_sd(n)
          dtivFdk_sub = dtivFdk / substep

          ! whether super saturation is greater than critical super saturation or not
          a  = 0
          a3 = 7
          b  = 1
          if( eq_c > 0 ) then
             a  = eq_a / eq_c
             b  = eq_b / eq_c
             a3 = a * a * a
          endif
          if( a3 < b*(27.0_RP_MP/4.0_RP_MP) ) then
             flag_ss = .true.
          else
             flag_ss = .false.
          endif

          ! for bisection method
          if( substep>=4 ) then

             ! Radius where dissolution effect is negligible compared to the curvature effect
             rdi = Ri * r2
             rd2 = rdi * rdi
             rd3 = rd2 * rdi
             ! inverse of tendency for condensational growth
             dterm1 = 2.0_RP_MP * dtivFdk_sub * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             ivtd_ri2 = rd3 / dterm1

             if( .not. flag_ss ) then
                rdi = Rc
             elseif( flag_ss ) then
                rdi = Ri
             endif

             crd = sd_r(n)
             rd2 = rdi * rdi
             rd3 = rd2 * rdi
             rd5 = rd3 * rd2

             dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
             sol = ( rd5 - rd3 * crd * crd - dterm1 )

          endif

          ! tendency is set only when flag_ss is false, but the conditions below that use it
          ! may still read it
          tendency = 0.0_RP_MP

          rdi = sd_r(n)
          rd2 = rdi * rdi

          s=0
          ! loop for substep
          do

             crd = rdi
             ! tendency for condensational growth (divided by factor)
             if( .not. flag_ss ) then
                tendency = ( rdi*rd2*eq_c + (eq_b-eq_a*rd2) )
             endif

             ! unique solution in whole domain
             if( substep -s <= 1 ) then
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP

                ! for unresolved activation / deactivation process
                ! at most one solution in R < Rc
             elseif( .not. flag_ss .and. crd < Rc ) then ! stable
                steps = substep-s
                rdi = crd
                limit = 0.8_RP_MP
                ! at most one solution in R >> Ri
             elseif( .not. flag_ss .and. crd >= Ri*r2 .and. tendency >= 0) then ! unstable
                steps = substep-s
                ! set large initial value to avoid computational mode
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP
             elseif( flag_ss .and. crd >= Ri*r2 ) then ! activated
                steps = substep-s
                ! set large initial value to avoid computational mode
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP

             elseif( substep <= 3 ) then
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP

                ! position of the solution is unknown case
                ! search using bisection method
                ! if a solution exists where R < Rc
             elseif( .not. flag_ss .and. crd >= Rc .and. tendency < 0 .and. sol > 0 ) then
                steps = substep - s
                rdi = Rc*0.5_RP_MP
                rd2 = rdi * rdi
                limit = 0.8_RP_MP
                ! if a droplet is activated and solution exists where R > Ri
             elseif( flag_ss .and. crd >= Rc .and. sol < 0 ) then
                ! set large initial value
                steps = substep - s
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP
                ! large step for R < Rc
             elseif( flag_ss .and. sol < 0 ) then
                ! set large initial value
                steps = substep - s
                rdi = 20.0_RP_MP
                rd2 = 400.0_RP_MP
                limit = 0.99_RP_MP

                ! search position of a solution for fast evaporation
             elseif( .not. flag_ss .and. crd >= Ri*r2 .and. tendency < 0 ) then
                steps = int( abs( ( (Ri*r2)**2 - crd * crd ) *ivtd_ri2 ) )
                steps = min( max(steps,1), substep-s)
                rdi = crd
                limit = 0.8_RP_MP

                ! small step search
             else
                steps = 1
                rdi = crd
                limit = 0.8_RP_MP
             endif

             s = s + steps
             dtivFdk = dtivFdk_sub * steps

             !== iteration ( newton-raphson method ) ==!
             do l=1,itr

                ! Considering Kohler-curve (R.R.Rogers)

                rd3 = rd2 * rdi
                dterm1 = 2.0_RP_MP * dtivFdk * ( rd3*eq_c + (eq_b-eq_a*rd2) ) ! tendency
                dterm2 = rd3 * rd2 - dtivFdk*( -3.0_RP_MP*eq_b + eq_a*rd2 )

                f = rd3 * ( rd2 -  crd * crd ) - dterm1
                dr2 = f / dterm2
                res = abs(dr2)

                ! limiter
                dr2 = min(dr2, limit)
                ! update
                rd2 = rd2 - rd2 * dr2
                rdi = sqrt(rd2)

                if( res < error ) then
                   exit
                endif

             enddo

             if( s == substep ) then
                exit
             endif

          enddo

          sd_r(n) = rdi

       end do

    endif

    return
 end subroutine sdm_condevp_calc_evolution

!OCL SERIAL
  subroutine sdm_condevp_mkinit( &
    dim, QV, TEMP, PRES, Qdry, &
    sd_num, sd_numasl, &
    idx, sd_asl, &
    sdm_aslmw, sdm_aslion, &
    sd_r )
    !use scale_const, only: &
    !     t0   => CONST_TEM00
    use scale_const, only: &
       EPSvap => CONST_EPSvap
    use scale_atmos_saturation, only: &
       ATMOS_SATURATION_pres2qsat_liq, &
       ATMOS_SATURATION_psat_liq
    use m_sdm_common, only: &
       RLRv_D, LatGas, L_RL_K, CurveF, ASL_FF, MAX_SPEC_AERO
    ! grid
    integer, intent(in)  :: dim
    real(RP), intent(in) :: QV(dim)   ! Water vapor mixing ratio
    real(RP), intent(in) :: TEMP(dim) ! Temperature
    real(RP), intent(in) :: PRES(dim) ! Pressure
    real(RP), intent(in) :: Qdry(dim)
    ! particle
    integer,  intent(in)    :: sd_num      ! number of super-droplets
    integer,  intent(in)    :: sd_numasl   ! number of kind of chemical material contained as water-soluble aerosol in super droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)   ! index of super-droplets
    real(RP_MP), intent(in) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    real(RP_MP), intent(in) :: sdm_aslmw(sd_numasl)
    real(RP_MP), intent(in) :: sdm_aslion(sd_numasl)

    real(RP_MP), intent(out) :: sd_r(1:sd_num) ! equivalent radius of super-droplets

    ! Work variables
    real(RP) :: Es(dim)
    real(RP) :: Qsat
    real(RP_MP) :: SS(dim)
    real(RP_MP) :: eq_a_grid(dim)
    real(RP_MP) :: eq_b_sd(sd_num)
    real(RP_MP) :: res_sd(sd_num)
    real(RP_MP) :: Rc        ! Rc
    real(RP_MP) :: rdi       ! sd_r after interation
    real(RP_MP) :: a         ! temporary
    real(RP_MP) :: a3        ! temporary
    real(RP_MP) :: b         ! temporary
    real(RP_MP) :: eq_a      ! temporary for growth EQ.
    real(RP_MP) :: eq_b      ! temporary for growth EQ.
    real(RP_MP) :: eq_c      ! temporary for growth EQ.
    ! for mixed precision operation
    real(RP_MP) :: rd2       ! temporary for interation
    real(RP_MP) :: dterm1    ! temporary for interation
    real(RP_MP) :: dterm2    ! temporary for interation
    real(RP_MP) :: res
    real(RP_MP) :: res_max

    integer :: i, l, n, m, t
    ! Parameters
    integer, parameter :: itr = 20   ! iteration number
    real(RP_MP) :: df
    real(RP_MP) :: error

    ! factorization
    integer(DP) :: fac, fac_cubed, fac_aero
    real(RP_MP) :: RLRv_D_fac, L_RL_K_fac, CurveF_fac, ASL_FF_fac

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3
    fac_aero  = 10_8**12 ! [g to pg]
    ! factorization
    RLRv_D_fac = RLRv_D * fac / fac_cubed ! [m to um]
    L_RL_K_fac = L_RL_K * fac / fac_cubed ! [m to um] and 10**(-6) for saturation water vapor pressure
    CurveF_fac = CurveF * fac       ! [m to um]
    ASL_FF_fac = ASL_FF * fac_cubed / fac_aero ! [m to um] and 10**(-12) [pg to g]

    if( RP_MP == DP ) then
       error = 1.0E-12_RP_MP
    elseif( RP_MP == SP ) then
       error = 1.0E-6_RP_MP
    endif

    !### Calculate degree of super-saturation ###!
    call ATMOS_SATURATION_psat_liq( dim, 1, dim, TEMP(:), Es(:) )
    !call ATMOS_SATURATION_pres2qsat_liq( dim, 1, dim, TEMP(:), PRES(:), Qdry(:), Qsat(:) )
    do n = 1, dim
       Qsat = EPSvap * Qdry(n) * Es(n) / ( PRES(n) - Es(n) )
       Ss(n) = QV(n) / Qsat - 1.0_RP
    enddo

    do n = 1, dim
       eq_a_grid(n) = CurveF_fac / TEMP(n)
    enddo

    ! curvature effect term
    do n = 1, sd_num
       eq_b_sd(n) = 0.0_RP_MP
!OCL UNROLL('full'),NOSWP
       do t = 1, MAX_SPEC_AERO
          eq_b_sd(n) = eq_b_sd(n) + sd_asl(n,t) * sdm_aslion(t) / sdm_aslmw(t)
       end do
       eq_b_sd(n) = eq_b_sd(n) * ASL_FF_fac
    enddo

    ! initial value for newton method
    !$omp simd
    do n=1,sd_num

       !### Skip invalid super-droplets ###!

       i = idx(n)
       if( i<=0 ) cycle

       !### Get the location and variables of Super-Droplets ###!

       eq_a = eq_a_grid(i)
       eq_c = Ss(i)

       eq_b = eq_b_sd(n)

       if( eq_c > 0.0_RP_MP ) then
          a  = eq_a / eq_c
          b  = eq_b / eq_c
          a3 = a * a * a
       else
          a = 0
          b = 1
          a3 = 7
       endif

       if( a3 < b*(27.0_RP_MP/4.0_RP_MP) ) then
          rdi = sqrt(eq_b/eq_a*3)
       else
          rdi = sqrt(eq_b/eq_a)
       endif

       sd_r(n) = rdi

    enddo

    ! vectorization with redundant calculation
    res_max = error + 1.0_RP_MP
    m = 2
    do while( res_max>= error .and. m<=itr )

       !$omp simd
       do n = 1, sd_num
          ! residual
          res_sd(n) = 0
       enddo

       !$omp simd
       do n=1,sd_num

          !### Skip invalid super-droplets ###!

          i = idx(n)
          if( i<=0 ) cycle

          !### Get the location and variables of Super-Droplets ###!

          eq_a = eq_a_grid(i)
          eq_c = Ss(i)

          eq_b = eq_b_sd(n)

          Rc   = sqrt(eq_b/eq_a)

          if( eq_c > 0.0_RP_MP ) then
             a  = eq_a / eq_c
             b  = eq_b / eq_c
             a3 = a * a * a
          else
             a = 0
             b = 1
             a3 = 7
          endif

          if( a3 < b*(27.0_RP_MP/4.0_RP_MP) ) cycle

          !== iteration ( newton-raphson method ) ==!

          rdi = sd_r(n)

          ! Considering Kohler-curve (R.R.Rogers)

          ! 1st iteration
          rd2 = rdi * rdi

          dterm1 = ( rd2*rdi*eq_c + (eq_b-eq_a*rd2) )
          dterm2 = rd2 * ( 3*rdi*eq_c - 2*eq_a )

          df = dterm1 / dterm2
          rdi = rdi - rdi * df

          ! 2nd iteration
          rd2 = rdi * rdi

          dterm1 = ( rd2*rdi*eq_c + (eq_b-eq_a*rd2) )
          dterm2 = rd2 * ( 3*rdi*eq_c - 2*eq_a )

          df = dterm1 / dterm2

          rdi = rdi - rdi * df
          res = abs(df)

          ! store current value and residual
          sd_r(n) = rdi
          res_sd(n) = res

       end do

       res_max = maxval(res_sd)
       m = m + 2
    enddo

    return
 end subroutine sdm_condevp_mkinit

!OCL SERIAL
  subroutine sdm_is_activated( &
     dim, TEMP, &
     sd_num,sd_numasl, &
     idx,sd_r,sd_asl, &
     sdm_aslmw,sdm_aslion, &
     is_activated, num_cloud_droplets )
    use m_sdm_common, only: &
       RLRv_D, LatGas, L_RL_K, CurveF, ASL_FF, MAX_SPEC_AERO
    integer, intent(in)  :: dim
    real(RP), intent(in) :: TEMP(dim) ! Temperature
    integer,  intent(in) :: sd_num      ! number of super-droplets
    integer,  intent(in) :: sd_numasl   ! number of kind of chemical material contained as water-soluble aerosol in super droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)   ! index of super-droplets
    real(RP_MP), intent(in) :: sd_r(1:sd_num) ! equivalent radius of super-droplets
    real(RP_MP), intent(in) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    real(RP_MP), intent(in) :: sdm_aslmw(sd_numasl)
    real(RP_MP), intent(in) :: sdm_aslion(sd_numasl)
    logical(1), intent(out) :: is_activated(sd_num)
    integer, intent(out) :: num_cloud_droplets

    ! Work variables
    real(RP_MP) :: eq_ia_grid(dim)
    real(RP_MP) :: Rc2       ! Rc
    real(RP_MP) :: eq_ia     ! temporary for growth EQ.
    real(RP_MP) :: eq_b      ! temporary for growth EQ.
    logical :: act
    integer :: i, n, t, w
    ! factorization
    integer(DP) :: fac, fac_cubed, fac_aero
    real(RP_MP) :: CurveF_fac, ASL_FF_fac

    ! unit conversion [m to um] factor
    fac = 10**6
    fac_cubed = fac**3
    fac_aero  = 10_8**12 ! [g to pg]
    ! factorization
    CurveF_fac = CurveF * fac       ! [m to um]
    ASL_FF_fac = ASL_FF * fac_cubed / fac_aero ! [m to um] and 10**(-12) [pg to g]

    do n = 1, dim
       eq_ia_grid(n) = TEMP(n) / CurveF_fac
    enddo

    num_cloud_droplets = 0

    !OCL SIMD
    do n=1, sd_num

       i = idx(n)
       act = .false.
       w = 0

       if( i>0 ) then

          eq_ia = eq_ia_grid(i)

          eq_b = 0.0_RP_MP
          !OCL UNROLL('full'),NOSWP
          do t = 1, MAX_SPEC_AERO
             eq_b = eq_b + sd_asl(n,t) * sdm_aslion(t) / sdm_aslmw(t)
          end do
          eq_b = eq_b * ASL_FF_fac

          ! squared critical radius
          Rc2 = 3*eq_b*eq_ia

          if( sd_r(n) * sd_r(n) > Rc2 ) then
             act = .true.
             w = 1
          endif

       endif

       is_activated(n) = act
       num_cloud_droplets = num_cloud_droplets + w

    end do

    return
 end subroutine sdm_is_activated

  subroutine sdm_condevp_update( &
    KA, KS, KE, &
    IA, IS, IE, &
    JA, JS, JE, &
    rhowp, rhowc, &
    DENS, RHOT, QV, CPtot, CVtot, TEMP, PRES)
     use scale_const, only: &
        P00 => CONST_PRE00
     use scale_atmos_hydrometeor, only: &
        CP_VAPOR, &
        CV_VAPOR, &
        ATMOS_HYDROMETEOR_LHV
     use scale_atmos_thermodyn, only: &
        ATMOS_THERMODYN_rhot2temp_pres
    integer, intent(in)  :: KA, KS, KE
    integer, intent(in)  :: IA, IS, IE
    integer, intent(in)  :: JA, JS, JE
    real(RP), intent(in) :: rhowp(KA,IA,JA) ! density of liquid water
    real(RP), intent(in) :: rhowc(KA,IA,JA)

    real(RP), intent(inout) :: DENS(KA,IA,JA)        !! Density [kg/m3]
    real(RP), intent(inout) :: RHOT(KA,IA,JA)        !! DENS * POTT [K*kg/m3]
    real(RP), intent(inout) :: QV(KA,IA,JA)    !! Ratio of mass of tracer to total mass[kg/kg]
    real(RP), intent(inout) :: CPtot(KA,IA,JA)
    real(RP), intent(inout) :: CVtot(KA,IA,JA)
    real(RP), intent(out) :: TEMP(KA,IA,JA)
    real(RP), intent(out) :: PRES(KA,IA,JA)

    ! Work variables
    real(RP) :: CPExnr(KA), LHV(KA), Rtot(KA)
    real(RP) :: rhov
    real(RP) :: dens_old
    real(RP) :: rrho, drhoqv, drhoql, dqv, dql
    integer  :: i, j, k

    !$omp parallel do collapse(2) &
    !$omp private(k,i,j,dens_old,rhov) &
    !$omp private(rrho,drhoqv,drhoql,dqv,dql) &
    !$omp private(Rtot, Cpexnr, LHV)
    do j=JS,JE
       do i=IS,IE

          do k=KS,KE

             dens_old = DENS(k,i,j)
             rrho = 1.0_RP/ DENS(k,i,j)
             rhov = DENS(k,i,j)*QV(k,i,j)

             drhoql = rhowc(k,i,j) - rhowp(k,i,j)
             drhoqv = -drhoql

             dqv = drhoqv * rrho
             dql = -dqv

             DENS(k,i,j) = DENS(k,i,j) + drhoqv

             rhov = rhov + drhoqv
             QV(k,i,j) = rhov / DENS(k,i,j)
             RHOT(k,i,j) = RHOT(k,i,j) * (DENS(k,i,j)/dens_old)

             CPtot(k,i,j) = ( dens_old*CPtot(k,i,j) + CP_VAPOR*drhoqv ) / DENS(k,i,j)
             CVtot(k,i,j) = ( dens_old*CVtot(k,i,j) + CV_VAPOR*drhoqv ) / DENS(k,i,j)
             Rtot(k) = CPtot(k,i,j) - CVtot(k,i,j)
          end do

          call ATMOS_THERMODYN_rhot2temp_pres( &
             KA, KS, KE, &
             DENS(:,i,j), RHOT(:,i,j), Rtot(:), CVtot(:,i,j), CPtot(:,i,j), &
             TEMP(:,i,j), PRES(:,i,j) )

          do k = KS, KE
             CPExnr(k) = CPtot(k,i,j)*(RHOT(k,i,j)*Rtot(k)/P00)**(Rtot(k)/CVtot(k,i,j))
          enddo

          call ATMOS_HYDROMETEOR_LHV(KA, KS, KE, TEMP(:,i,j), LHV(:) )

          do k = KS, KE
             drhoql = rhowc(k,i,j) - rhowp(k,i,j)
             RHOT(k,i,j) = RHOT(k,i,j) + LHV(k) * drhoql / CPExnr(k)
          end do

          call ATMOS_THERMODYN_rhot2temp_pres( &
             KA, KS, KE, &
             DENS(:,i,j), RHOT(:,i,j), Rtot(:), CVtot(:,i,j), CPtot(:,i,j), &
             TEMP(:,i,j), PRES(:,i,j) )

       end do
    end do

    return
 end subroutine sdm_condevp_update

  !> Ventilation factor of a falling droplet of radius r [um] (SDM_condensation_ventilation; Bayley et al., 2026, a fit
  !> to Kinzer and Gunn, 1951, and Pruppacher and Rasmussen, 1979): f = 1 + 1 / (1 / (c1 R^1.963) + 1 / (c2 R^0.702))
  !> with R in m, c1 = 6.954e7, c2 = 1.069e3, at most 20 (R about 3.3 mm). It multiplies the growth rate.
  elemental function sdm_ventilation_factor( r ) result( fv )
    real(RP_MP), intent(in) :: r
    real(RP_MP) :: fv
    real(RP_MP) :: rm

    rm = r * 1.0E-6_RP_MP
    fv = min( 1.0_RP_MP + 1.0_RP_MP / ( 1.0_RP_MP / ( 6.954E7_RP_MP * rm**1.963_RP_MP ) &
                                      + 1.0_RP_MP / ( 1.069E3_RP_MP * rm**0.702_RP_MP ) ), 20.0_RP_MP )

  end function sdm_ventilation_factor

end module m_sdm_condensation_water
