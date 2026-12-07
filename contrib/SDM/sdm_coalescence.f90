!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM
!!
!! @par Description
!!          Coalescence subroutines for the SDM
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
module m_sdm_coalescence
   !$ use omp_lib
   use scale_precision
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_IDX
   use scale_prof
  implicit none
  private
  public :: sdm_coales_kernel_table
  public :: sdm_coales_preparation, sdm_coales_rp, sdm_coales_ipos

  !> Since the start of the run: pairs whose events were capped by the multiplicities, collisions lost by the
  !! cap, cells that took substeps (SDM_coalescence_substep = "adaptive"), substeps beyond the first, and the
  !! largest number of substeps of a cell
  real(DP), public, save :: sdm_coales_stats(5) = 0.0_DP

  integer, parameter :: RP_RND = RP_MP
  integer, parameter :: freq_max_limit = 4096
  integer, parameter :: max_substeps = 256  ! substeps of a cell at most (beyond, the cap acts and is counted)
  integer(IP_ND) :: MERGED = (-2_8)**(IP_ND*8-1)
  real(RP_MP), parameter :: CRATE_MAX = 2.0_RP_MP**(IP_ND*8-2) ! largest expected events of a pair taken

  real(RP_MP) :: ratcol(21), r0col(15), ecoll(15,21)
  data r0col /   6.0_RP_MP,  8.0_RP_MP, 10.0_RP_MP, 15.0_RP_MP,  20.0_RP_MP,  25.0_RP_MP,  30.0_RP_MP,  &
                40.0_RP_MP, 50.0_RP_MP, 60.0_RP_MP, 70.0_RP_MP, 100.0_RP_MP, 150.0_RP_MP, 200.0_RP_MP, &
                300.0_RP_MP /
  data ratcol / 0.00_RP_MP, 0.050_RP_MP, 0.10_RP_MP, 0.150_RP_MP, 0.20_RP_MP, 0.250_RP_MP,        &
                0.30_RP_MP, 0.350_RP_MP, 0.40_RP_MP, 0.450_RP_MP, 0.50_RP_MP, 0.550_RP_MP,        &
                0.60_RP_MP, 0.650_RP_MP, 0.70_RP_MP, 0.750_RP_MP, 0.80_RP_MP, 0.850_RP_MP,        &
                0.90_RP_MP, 0.950_RP_MP, 1.00_RP_MP /
  data ecoll /                                                      &
      0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP  &
     ,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0010_RP_MP,0.0030_RP_MP,0.0030_RP_MP,0.0030_RP_MP,0.0040_RP_MP,0.0050_RP_MP  &
     ,0.0050_RP_MP,0.0050_RP_MP,0.0100_RP_MP,0.1000_RP_MP,0.0500_RP_MP,0.2000_RP_MP,0.5000_RP_MP,0.7700_RP_MP,0.8700_RP_MP,0.9700_RP_MP  &
     ,0.0070_RP_MP,0.0070_RP_MP,0.0070_RP_MP,0.0080_RP_MP,0.0090_RP_MP,0.0100_RP_MP,0.0100_RP_MP,0.0700_RP_MP,0.4000_RP_MP,0.4300_RP_MP  &
     ,0.5800_RP_MP,0.7900_RP_MP,0.9300_RP_MP,0.9600_RP_MP,1.0000_RP_MP,0.0090_RP_MP,0.0090_RP_MP,0.0090_RP_MP,0.0120_RP_MP,0.0150_RP_MP  &
     ,0.0100_RP_MP,0.0200_RP_MP,0.2800_RP_MP,0.6000_RP_MP,0.6400_RP_MP,0.7500_RP_MP,0.9100_RP_MP,0.9700_RP_MP,0.9800_RP_MP,1.0000_RP_MP  &
     ,0.0140_RP_MP,0.0140_RP_MP,0.0140_RP_MP,0.0150_RP_MP,0.0160_RP_MP,0.0300_RP_MP,0.0600_RP_MP,0.5000_RP_MP,0.7000_RP_MP,0.7700_RP_MP  &
     ,0.8400_RP_MP,0.9500_RP_MP,0.9700_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0170_RP_MP,0.0170_RP_MP,0.0170_RP_MP,0.0200_RP_MP,0.0220_RP_MP  &
     ,0.0600_RP_MP,0.1000_RP_MP,0.6200_RP_MP,0.7800_RP_MP,0.8400_RP_MP,0.8800_RP_MP,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0300_RP_MP,0.0300_RP_MP,0.0240_RP_MP,0.0220_RP_MP,0.0320_RP_MP,0.0620_RP_MP,0.2000_RP_MP,0.6800_RP_MP,0.8300_RP_MP,0.8700_RP_MP  &
     ,0.9000_RP_MP,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0250_RP_MP,0.0250_RP_MP,0.0250_RP_MP,0.0360_RP_MP,0.0430_RP_MP  &
     ,0.1300_RP_MP,0.2700_RP_MP,0.7400_RP_MP,0.8600_RP_MP,0.8900_RP_MP,0.9200_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0270_RP_MP,0.0270_RP_MP,0.0270_RP_MP,0.0400_RP_MP,0.0520_RP_MP,0.2000_RP_MP,0.4000_RP_MP,0.7800_RP_MP,0.8800_RP_MP,0.9000_RP_MP  &
     ,0.9400_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0300_RP_MP,0.0300_RP_MP,0.0300_RP_MP,0.0470_RP_MP,0.0640_RP_MP  &
     ,0.2500_RP_MP,0.5000_RP_MP,0.8000_RP_MP,0.9000_RP_MP,0.9100_RP_MP,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0400_RP_MP,0.0400_RP_MP,0.0330_RP_MP,0.0370_RP_MP,0.0680_RP_MP,0.2400_RP_MP,0.5500_RP_MP,0.8000_RP_MP,0.9000_RP_MP,0.9100_RP_MP  &
     ,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0350_RP_MP,0.0350_RP_MP,0.0350_RP_MP,0.0550_RP_MP,0.0790_RP_MP  &
     ,0.2900_RP_MP,0.5800_RP_MP,0.8000_RP_MP,0.9000_RP_MP,0.9100_RP_MP,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0370_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0620_RP_MP,0.0820_RP_MP,0.2900_RP_MP,0.5900_RP_MP,0.7800_RP_MP,0.9000_RP_MP,0.9100_RP_MP  &
     ,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0600_RP_MP,0.0800_RP_MP  &
     ,0.2900_RP_MP,0.5800_RP_MP,0.7700_RP_MP,0.8900_RP_MP,0.9100_RP_MP,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0370_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0410_RP_MP,0.0750_RP_MP,0.2500_RP_MP,0.5400_RP_MP,0.7600_RP_MP,0.8800_RP_MP,0.9200_RP_MP  &
     ,0.9500_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0520_RP_MP,0.0670_RP_MP  &
     ,0.2500_RP_MP,0.5100_RP_MP,0.7700_RP_MP,0.8800_RP_MP,0.9300_RP_MP,0.9700_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP  &
     ,0.0370_RP_MP,0.0370_RP_MP,0.0370_RP_MP,0.0470_RP_MP,0.0570_RP_MP,0.2500_RP_MP,0.4900_RP_MP,0.7700_RP_MP,0.8900_RP_MP,0.9500_RP_MP  &
     ,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,1.0000_RP_MP,0.0360_RP_MP,0.0360_RP_MP,0.0360_RP_MP,0.0420_RP_MP,0.0480_RP_MP  &
     ,0.2300_RP_MP,0.4700_RP_MP,0.7800_RP_MP,0.9200_RP_MP,1.0000_RP_MP,1.0200_RP_MP,1.0200_RP_MP,1.0200_RP_MP,1.0200_RP_MP,1.0200_RP_MP  &
     ,0.0400_RP_MP,0.0400_RP_MP,0.0350_RP_MP,0.0330_RP_MP,0.0400_RP_MP,0.1120_RP_MP,0.4500_RP_MP,0.7900_RP_MP,1.0100_RP_MP,1.0300_RP_MP  &
     ,1.0400_RP_MP,1.0400_RP_MP,1.0400_RP_MP,1.0400_RP_MP,1.0400_RP_MP,0.0330_RP_MP,0.0330_RP_MP,0.0330_RP_MP,0.0330_RP_MP,0.0330_RP_MP  &
     ,0.1190_RP_MP,0.4700_RP_MP,0.9500_RP_MP,1.3000_RP_MP,1.7000_RP_MP,2.3000_RP_MP,2.3000_RP_MP,2.3000_RP_MP,2.3000_RP_MP,2.3000_RP_MP  &
     ,0.0270_RP_MP,0.0270_RP_MP,0.0270_RP_MP,0.0270_RP_MP,0.0270_RP_MP,0.1250_RP_MP,0.5200_RP_MP,1.4000_RP_MP,2.3000_RP_MP,3.0000_RP_MP  &
     ,4.0000_RP_MP,4.0000_RP_MP,4.0000_RP_MP,4.0000_RP_MP,4.0000_RP_MP /

contains

!OCL SERIAL
  subroutine sdm_coales_preparation( &
     dim, sd_num, idx, &
     sort_freq, sort_tag, icp, &
     flag_cloudy )
    use m_sdm_random_mt, only: &
       RANDOM_uniform, &
       msize => MINSIZE_RANDOM_SP
    use m_sdm_idutil, only: &
       sdm_sort

    integer, intent(in) :: dim
    integer, intent(in) :: sd_num    ! Number of super-droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num) ! index of super-droplets
    integer, intent(out) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(out) :: sort_tag (dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(out) :: icp(1:sd_num) ! index of coalescence pair

    ! working array
    integer  :: sort_id(1:sd_num)  ! super-droplets sorted by SD-grids
    real(RP_RND) :: sd_rand(max(msize,ceiling(sd_num/real(4))*4))  ! random numbers

    logical, intent(in), optional :: flag_cloudy(dim)

    integer :: perm(freq_max_limit)

    integer :: sort_tagm
    integer :: sort_freqm

    integer :: in1, in2, in3, in4
    integer :: i, m, n
    integer :: tc, tp

    integer :: s1, s2

    ! Sorting super-droplets.

    if( present(flag_cloudy) ) then
       call sdm_sort(dim, sd_num, idx, &
          sort_id, icp, sort_freq, sort_tag, flag_cloudy) ! icp=> sort_key
    else
       call sdm_sort(dim, sd_num, idx, &
          sort_id, icp, sort_freq, sort_tag)
    endif

    i = 1
    !$ i=omp_get_thread_num() + 1
    call RANDOM_uniform( sd_rand, i )

    ! Select a pair of super-droples in random permutation layout

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freq(m) <= 1 ) cycle
       sort_tagm = sort_tag(m)

       ! Fisher–Yates shuffle
       ! shuffle numbers between 1 to sort_freqm
       do s1 = 0, sort_freqm-1
          s2 = sd_rand( sort_tagm + s1 + 1 ) * (s1 + 1) ! 0<=rnd<1, 0<=i<=n
          if(s2 /= s1) then
             perm(s1 + 1) = perm(s2 + 1)
          endif
          !perm(s2 + 1) = source(s1 + 1) = s1 + 1
          perm(s2 + 1) = s1 + 1
       enddo

       !$omp simd
       do n=1, sort_freqm/2

          !### select pair of super-droplets in each grid ###!

          in1 = 2 * n - 1
          in2 = 2 * n

          in3 = perm(in1)
          in4 = perm(in2)

          !### set the random index ###!
          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icp(tc) = sort_id( sort_tagm + in3 )
          icp(tp) = sort_id( sort_tagm + in4 )

       end do

       ! the SD without a pair, so that icp lists all SDs of the cell (sdm_coales_substeps)
       if( mod(sort_freqm,2) == 1 ) then
          icp(sort_tagm + sort_freqm) = sort_id( sort_tagm + perm(sort_freqm) )
       endif

    end do

    return
 end subroutine sdm_coales_preparation

  !> Columns irr-1 and irr of ecoll_t for the larger radius r3 [um] of a pair, with the weight p of the second
  pure subroutine hall_column( r3, irr, p )
    real(RP_MP), intent(in)  :: r3
    integer,     intent(out) :: irr
    real(RP_MP), intent(out) :: p

    if( r3 <= 6.0_RP_MP ) then
       irr = 1
       p = 0.0_RP_MP
    elseif( r3 <= 10.0_RP_MP ) then
       p = 0.5_RP_MP * r3 - 1.0_RP_MP
       irr = p
       p = p - irr
    elseif( r3 <= 30.0_RP_MP ) then
       p = 0.2_RP_MP * r3 + 2.0_RP_MP
       irr = p
       p = p - irr
    elseif( r3 <= 70.0_RP_MP ) then
       p = 0.1_RP_MP * r3 + 5.0_RP_MP
       irr = p
       p = p - irr
    elseif( r3 <= 100.0_RP_MP ) then
       p = ( r3 - 70.0_RP_MP ) / 30.0_RP_MP + 12.0_RP_MP
       irr = p
       p = p - irr
    elseif( r3 <= 200.0_RP_MP ) then
       p = 0.02_RP_MP * r3 + 11.0_RP_MP
       irr = p
       p = p - irr
    elseif( r3 <= 300.0_RP_MP ) then
       p = 0.01_RP_MP * r3 + 13.0_RP_MP
       irr = p
       p = p - irr
    else
       irr = 16
       p = 0.0_RP_MP
    endif

  end subroutine hall_column

  !> Hall's kernel without the velocity difference, (r1 + r2)^2 E [m^2] (r1, r2 in um; ecoll_t of
  !! sdm_coales_kernel_table)
  pure function hall_area( r1, r2, ecoll_t ) result( area )
    real(RP_MP), intent(in) :: r1, r2
    real(RP_MP), intent(in) :: ecoll_t(22,0:16)
    real(RP_MP) :: area
    real(RP_MP) :: sumr, r3, r4, q, p, a, b
    integer :: irr, iqq

    sumr = r1 + r2
    r3 = max( r1, r2 )
    r4 = min( r1, r2 )
    q  = 20.0_RP_MP * ( r4 / r3 ) + 2.0_RP_MP
    call hall_column( r3, irr, p )
    iqq = q
    q = q - iqq

    a = (1.0_RP_MP - q) * ecoll_t(iqq-1,irr-1) + q * ecoll_t(iqq,irr-1)
    b = (1.0_RP_MP - q) * ecoll_t(iqq-1,irr)   + q * ecoll_t(iqq,irr)
    area = sumr * sumr * ( (1.0_RP_MP - p) * a + p * b )

  end function hall_area

  !> Substeps of each cell for SDM_coalescence_substep = "adaptive": the least M with
  !! p / floor(xi_max / xi_min) <= M for every pair of SDs of the cell, p the expected events of the pair in the
  !! time for which ivolume * dt is given (the time left / cell volume, from sdm_coales_substep_next). An SD with
  !! B = 8 r^2 E v xi ivt premium <= 1 (E: the largest efficiency of its columns of the table, v the largest
  !! terminal velocity of the cell) bounds every pair in which it has the larger radius, since p / floor(xi_max / xi_min) <=
  !! 2 p xi_min / xi_max, (r1 + r2)^2 <= 4 r^2 and |v1 - v2| <= v; the pairs of the other SDs are evaluated.
  !! icp lists the SDs of each cell (sdm_coales_preparation).
!OCL SERIAL
  subroutine sdm_coales_substeps( &
     dim, dt, ivolume, &
     sd_num, sd_vz, &
     sort_freq, sort_tag, icp, &
     sd_n, sd_r, &
     nsub )
    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! time step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
    integer, intent(in) :: sd_num    ! Number of super-droplets
    real(RP_MP), intent(in) :: sd_vz(1:sd_num) ! terminal velocity of super-droplets
    integer, intent(in) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(in) :: sort_tag(dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(in) :: icp(1:sd_num) ! the SDs of each cell
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP),    intent(in) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
    integer, intent(out) :: nsub(dim) ! substeps of each cell

    real(RP_MP) :: ecoll_t(22,0:16), ecol_max(0:16)
    real(RP_MP) :: ivt, pmax, p, e, w, vmax
    integer(IP_ND) :: nmax, nmin
    integer :: freq, tag, ipremium, irr
    integer :: i, j, k, m, si, sj

    call sdm_coales_kernel_table( ecoll_t )
    do k = 0, 16
       ecol_max(k) = maxval( ecoll_t(:,k) )
    enddo

    do m = 1, dim
       nsub(m) = 1
       freq = sort_freq(m)
       if( freq <= 1 ) cycle
       tag = sort_tag(m)
       ivt = ivolume(m) * dt
       ipremium = freq - 1 + mod(freq,2)

       ! the largest terminal velocity of the cell bounds |v1 - v2|: sd_vz is that of the radius at the start of the
       ! step, so it need not grow with the radius in the later substeps
       vmax = 0.0_RP_MP
       do i = 1, freq
          vmax = max( vmax, abs(sd_vz(icp(tag + i))) )
       enddo

       pmax = 0.0_RP_MP
       do i = 1, freq
          si = icp(tag + i)
          call hall_column( sd_r(si), irr, w )
          e = max( ecol_max(irr-1), ecol_max(irr) )
          if( 8.0_RP_MP * sd_r(si) * sd_r(si) * e * vmax * real(sd_n(si),RP_MP) * ivt &
              * real(ipremium,RP_MP) <= 1.0_RP_MP ) cycle
          do j = 1, freq
             if( j == i ) cycle
             sj = icp(tag + j)
             if( sd_r(sj) > sd_r(si) .or. sd_n(sj) <= 0 ) cycle
             nmax = max( sd_n(si), sd_n(sj) )
             nmin = min( sd_n(si), sd_n(sj) )
             p = hall_area( sd_r(si), sd_r(sj), ecoll_t ) * ivt * abs( sd_vz(si) - sd_vz(sj) ) &
                 * real(nmax,RP_MP) * real(ipremium,RP_MP)
             pmax = max( pmax, p / real(nmax/nmin,RP_MP) )
          enddo
       enddo
       ! margin 1.0001 for the rounding of p / M
       if( pmax * 1.0001_RP_MP >= real(max_substeps,RP_MP) ) then
          nsub(m) = max_substeps
       elseif( pmax > 1.0_RP_MP ) then
          nsub(m) = ceiling( pmax * 1.0001_RP_MP )
       endif
    enddo

  end subroutine sdm_coales_substeps

  !> Hall's collision efficiency table scaled to pi*r^2 [m^2] (r in um), extended at the table
  !! boundaries; the same table as ecoll_t in sdm_coales_main (used by the GPU version)
  subroutine sdm_coales_kernel_table( ecoll_t )
    use m_sdm_common, only: &
       ONE_PI
    real(RP_MP), intent(out) :: ecoll_t(22,0:16)
    real(RP_MP), parameter :: micro2m = 1.E-6_RP_MP
    integer :: i, k

    do k = 1, 15
       do i = 1, 21
          ecoll_t(i,k) = ecoll(k,i)
          if( k==15 ) then
             ecoll_t(i,k) = min(ecoll_t(i,k), 1.0_RP_MP)
          endif
          ecoll_t(i,k) = ecoll_t(i,k) * ONE_PI * ( micro2m * micro2m )
       enddo
    enddo
    ecoll_t(:,0) = ecoll_t(:,1)
    ecoll_t(:,16) = ecoll_t(:,15)
    ecoll_t(22,:) = ecoll_t(21,:)

    return
  end subroutine sdm_coales_kernel_table

 ! colkrnl=2, colbrwn=0
!OCL SERIAL
  subroutine sdm_coales_main( &
     dim, dt, ivolume, &
     sd_num, sd_numasl, sd_vz, &
     sort_freq, sort_tag, icp, &
     sd_n,sd_r,sd_asl, &
     ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
    use m_sdm_random_mt, only: &
       RANDOM_uniform, &
       msize => MINSIZE_RANDOM_SP

    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! tims step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
    integer, intent(in) :: sd_num    ! Number of super-droplets
    integer, intent(in) :: sd_numasl ! Number of kind of chemical material contained as water-soluble aerosol in super droplets
    real(RP_MP), intent(in) :: sd_vz(1:sd_num) ! terminal velocity of super-droplets
    integer, intent(in) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(in) :: sort_tag(dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(inout) :: icp(1:sd_num) ! index of coalescence pair
    integer(IP_ND), intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP),    intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
    real(RP_MP),    intent(inout) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets

    ! flags
    logical, intent(out) :: flag_droplet_merged_inbox
    logical, intent(out) :: flag_droplet_merged_incell(dim)
    integer(IP_ND), intent(out) :: ncol(sd_num/2)

    ! working array
    real(RP_RND)   :: sd_rand(max(msize,ceiling(sd_num/2/real(4))*4)) ! random numbers
    real(RP_MP)    :: c_rate(1:sd_num/2) ! coalescence probability

    integer(IP_ND) :: sd_ncol ! how many times coalescence occurs
    integer(IP_ND) :: sd_ncol2 ! how many times coalescence occurs
    integer :: ipremium  ! premium coef. for coalescence
    ! Work variables
    real(RP_MP) :: ivt
    real(RP_MP) :: sd_asl1
    real(RP_MP) :: sd_asl2 ! aerosol mass of super-droplets with large/small multiplicity
    real(RP_MP) :: sd_m1   ! mass of super-droplets
    real(RP_MP) :: sd_m2   ! with large/small multiplicity
    real(RP_MP) :: sd_r1   ! radius of super-droplets
    real(RP_MP) :: sd_r2   ! with large/small multiplicity
    real(RP_MP) :: dvz     ! difference in terminal velocity of a pair of super-droplets
    real(RP_MP) :: frac    ! fraction parts
    real(DP)    :: ncapped ! pairs whose events were capped by the multiplicities
    real(DP)    :: nlost   ! collisions lost by the cap

    integer(IP_ND) :: sd_nmax  ! maximum multiplicity
    integer(IP_ND) :: sd_n1    ! multiplicity of super-droplets with large multiplicity
    integer(IP_ND) :: sd_n2    ! multiplicity of super-droplets  with small multiplicity
    integer(IP_ND) :: sd_n3    ! multiplicity of super-droplets  with small multiplicity

    integer :: i, k, m, n
    integer :: tc, tp             ! index

    integer :: sort_tagm
    integer :: sort_freqm
    integer :: sort_tag2m
    integer :: icptc, icptp

    integer :: sort_tag2(dim+1) ! number of super-droplets in each SD-grid

    real(RP_MP) :: ecoll_t(22,0:16)

    sort_tag2(1) = 0
    do m=2, dim+1
       if( sort_freq(m-1) <= 1 ) then
          sort_tag2(m) = sort_tag2(m-1)
       else
          sort_tag2(m) = sort_tag2(m-1) + sort_freq(m-1)/2
       endif
    enddo

    ncapped = 0.0_DP
    nlost = 0.0_DP

    call sdm_coales_kernel_table( ecoll_t )

    !### Hall's kernel (m^2) ###!

    do m=1, dim

       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       !OCL PREFETCH
       do n=1,sort_freqm/2

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          c_rate(sort_tag2m + n) = hall_area( sd_r(icptc), sd_r(icptp), ecoll_t )

       end do

    end do

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       ivt = ivolume(m) * dt

       ! Hall's kernel
       !OCL PREFETCH
       !$omp simd
       do n=1,sort_freqm/2

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          dvz = abs( sd_vz(icptc) - sd_vz(icptp) )
          c_rate(sort_tag2m + n) = c_rate(sort_tag2m + n) * ivt * dvz

       end do

    end do

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       ! Get total effective collision of droplets

       ! maximum multiplicity
       ipremium = sort_freqm - 1 + mod(sort_freqm,2)

       !OCL PREFETCH
       !$omp simd
       do n=1,sort_freqm/2

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          sd_nmax  = max( sd_n(icptc), sd_n(icptp) )
          c_rate(sort_tag2m + n) = c_rate(sort_tag2m + n) * sd_nmax * ipremium
       end do

    end do

    i = 1
    !$ i=omp_get_thread_num() + 1
    call RANDOM_uniform( sd_rand, i )

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       !$omp simd
       do n=1, sort_freqm/2

          !### set coalescence count ###!
          ! a rate beyond the integers (radii far beyond any drop) would wrap the count around to negative values
          ! (the sign marks the SDs of the same multiplicity, and MERGED); the events beyond the multiplicities
          ! are dropped below
          if( c_rate(sort_tag2m + n) > CRATE_MAX ) c_rate(sort_tag2m + n) = CRATE_MAX
          sd_ncol = c_rate(sort_tag2m + n)
          frac = c_rate(sort_tag2m + n) - sd_ncol

          ! judge coalescence by random number and fractional part
          if( sd_rand(sort_tag2m + n) < frac ) then
             sd_ncol =  sd_ncol + 1
          end if

          ncol(sort_tag2m + n) = sd_ncol

       enddo

       !OCL PREFETCH
       do n = 1, sort_freqm/2

          sd_ncol = ncol(sort_tag2m + n)

          if( sd_ncol==0 ) cycle  !! no coalesecense

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          sd_n1  = sd_n( icptc )
          sd_n2  = sd_n( icptp )

          if( sd_n2 > sd_n1 ) then
             ! flip
             i     = icptp
             icptp = icptc
             icptc = i
             sd_n3 = sd_n2
             sd_n2 = sd_n1
             sd_n1 = sd_n3

             icp(tc) = icptc
             icp(tp) = icptp
             ! sd_n1 >= sd_n2

          endif

          if( sd_ncol > sd_n1/sd_n2 ) then
             ! collision deficit: the events the multiplicities cannot realize are dropped
             ncapped = ncapped + 1.0_DP
             nlost = nlost + real(sd_n2,DP) * real(sd_ncol - sd_n1/sd_n2,DP)
             sd_ncol = sd_n1/sd_n2
          endif

          if( sd_ncol==0 ) then
             ! no coalescence
             sd_ncol = 0
          elseif( sd_n1 <= sd_n2*sd_ncol ) then
             ! coalescent SDs with same multiplicity
             ! use sign of sd_ncol for conditional branch
             sd_ncol = -sd_ncol
          endif

          ncol(sort_tag2m + n) = sd_ncol

       end do

    end do

    ! Stochastic coalescence process.
    ! equivalent radius

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       do n=1, sort_freqm/2

          sd_ncol = ncol(sort_tag2m + n)

          if( sd_ncol==0 ) cycle  !! no coalesecense

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          !### coalescence procudure ###!

          sd_r1  = sd_r( icptc )
          sd_m1  = sd_r1 * sd_r1 * sd_r1

          sd_r2  = sd_r( icptp )
          sd_m2  = sd_r2 * sd_r2 * sd_r2

          sd_ncol2 = abs(sd_ncol)

          sd_r2 = exp( log(sd_m1 * real(sd_ncol2,kind=RP_MP) + sd_m2) / 3.0_RP_MP )
          sd_r( icptp )  = sd_r2

          if( sd_ncol < 0 ) then
             !! coalescent SDs with same multiplicity
             sd_r( icptc )  = sd_r2
          endif

       end do

    end do

    ! Stochastic coalescence process.
    ! aerosol mass

    do k=1, sd_numasl

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol==0 ) cycle  !! no coalesecense

             tc = sort_tagm + n
             tp = tc + sort_freqm/2

             icptc = icp(tc)
             icptp = icp(tp)

             !### coalescence procudure ###!

             sd_asl1 = sd_asl( icptc,k )
             sd_asl2 = sd_asl( icptp,k )

             sd_ncol2 = abs(sd_ncol)

             sd_asl2 = sd_asl2 + sd_asl1 * real(sd_ncol2,kind=RP_MP)
             sd_asl( icptp,k ) = sd_asl2

             if( sd_ncol < 0 ) then
                !! coalescent SDs with same multiplicity
                sd_asl( icptc,k ) = sd_asl2
             endif

          end do

       end do

    enddo

    ! Stochastic coalescence process.
    ! multiplicity

    flag_droplet_merged_inbox = .false.

    do m=1, dim
       sort_freqm = sort_freq(m)
       if( sort_freqm <= 1 ) cycle

       sort_tagm = sort_tag(m)
       sort_tag2m = sort_tag2(m)

       flag_droplet_merged_incell(m) = .false.

       do n=1, sort_freqm/2

          sd_ncol = ncol(sort_tag2m + n)

          if( sd_ncol==0 ) cycle  !! no coalesecense

          tc = sort_tagm + n
          tp = tc + sort_freqm/2

          icptc = icp(tc)
          icptp = icp(tp)

          !### coalescence procudure ###!

          sd_n1  = sd_n( icptc )
          sd_n2  = sd_n( icptp )

          if( sd_ncol > 0 ) then
             sd_n1 = sd_n1 - sd_n2*sd_ncol
             sd_n( icptc )  = sd_n1
          else

             !! coalescent SDs with same multiplicity
             !! sd_n1 = sd_n2*|sd_ncol|: all droplets of icptc are collected, and the sd_n2 droplets formed are
             !! shared by the two SDs (Shima et al., 2009)
             sd_n3 = int( sd_n2/2, kind=IP_ND )
             sd_n1 = sd_n2 - sd_n3
             sd_n2 = sd_n3

             sd_n( icptc )  = sd_n1
             sd_n( icptp )  = sd_n2

             !! sd_n1=sd_n2*sd_ncol and sd_n2=1
             if( sd_n2 == 0 ) then
                flag_droplet_merged_inbox     = .true.
                flag_droplet_merged_incell(m) = .true.
                ncol(sort_tag2m + n)          = MERGED
             endif

          end if

       end do

    end do

    if( ncapped > 0.0_DP ) then
       !$omp atomic
       sdm_coales_stats(1) = sdm_coales_stats(1) + ncapped
       !$omp atomic
       sdm_coales_stats(2) = sdm_coales_stats(2) + nlost
    endif

    return
 end subroutine sdm_coales_main

  !> Next substep of the cells with time left (SDM_coalescence_substep = "adaptive"): from the SDs listed by icp as
  !! they are now, the substeps M for the time left of each cell (sdm_coales_substeps; 1 at the last substep
  !! allowed), and the inverse cell volume for a substep of 1/M of the time left (sdm_coales_main takes
  !! ivolume * dt). The time left and the substeps taken are updated.
!OCL SERIAL
  subroutine sdm_coales_substep_next( &
     dim, dt, ivolume, last, &
     sd_num, sd_vz, &
     sort_freq, sort_tag, icp, &
     sd_n, sd_r, &
     tleft, ntaken, ivolume_sub )
    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! time step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
    logical, intent(in) :: last ! the last substep allowed: the cells take all their time left
    integer, intent(in) :: sd_num    ! Number of super-droplets
    real(RP_MP), intent(in) :: sd_vz(1:sd_num) ! terminal velocity of super-droplets
    integer, intent(in) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(in) :: sort_tag(dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(in) :: icp(1:sd_num) ! the SDs of each cell
    integer(IP_ND), intent(in) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP),    intent(in) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
    real(DP), intent(inout) :: tleft(dim) ! time of the step left of each cell (0: done)
    integer, intent(inout) :: ntaken(dim) ! substeps taken by each cell
    real(RP), intent(out) :: ivolume_sub(dim) ! inverse of cell volume * time of this substep / dt

    real(RP) :: ivolume_left(dim) ! inverse of cell volume * time left / dt
    integer :: nsub(dim)
    integer :: m

    ivolume_left(:) = ivolume(:) * real(tleft(:) / dt, RP)
    if( last ) then
       nsub(:) = 1
    else
       call sdm_coales_substeps( dim, dt, ivolume_left, sd_num, sd_vz, sort_freq, sort_tag, icp, sd_n, sd_r, nsub )
    endif

    do m = 1, dim
       if( tleft(m) <= 0.0_DP ) then
          ivolume_sub(m) = 0.0_RP
       elseif( nsub(m) == 1 ) then
          ivolume_sub(m) = ivolume_left(m)
          tleft(m) = 0.0_DP
          ntaken(m) = ntaken(m) + 1
       else
          ivolume_sub(m) = ivolume_left(m) / real(nsub(m),RP)
          tleft(m) = tleft(m) - tleft(m) / real(nsub(m),DP)
          ntaken(m) = ntaken(m) + 1
       endif
    enddo

  end subroutine sdm_coales_substep_next

  !> Add the substeps taken by the cells in a step to sdm_coales_stats
!OCL SERIAL
  subroutine sdm_coales_substep_stats( dim, ntaken )
    integer, intent(in) :: dim
    integer, intent(in) :: ntaken(dim) ! substeps taken by each cell

    real(DP) :: ncells, nextra, nmax

    ncells = real(count(ntaken(:) > 1),DP)
    if( ncells > 0.0_DP ) then
       nextra = real(sum(ntaken(:) - 1, mask=ntaken(:) > 1),DP)
       nmax = real(maxval(ntaken(:)),DP)
       !$omp atomic
       sdm_coales_stats(3) = sdm_coales_stats(3) + ncells
       !$omp atomic
       sdm_coales_stats(4) = sdm_coales_stats(4) + nextra
       !$omp critical (sdm_coales_stats_max)
       sdm_coales_stats(5) = max( sdm_coales_stats(5), nmax )
       !$omp end critical (sdm_coales_stats_max)
    endif

  end subroutine sdm_coales_substep_stats

!OCL SERIAL
  subroutine sdm_coales_rp( &
     dim, dt, ivolume, substep, &
     sd_num, sd_numasl, sd_vz, &
     sort_freq, sort_tag, icp, &
     idx, sd_rk, sd_ri, sd_rj, &
     sd_n,sd_r,sd_asl, &
     num_merged )
    use m_sdm_common, only: &
       INVALID

    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! tims step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
    logical, intent(in) :: substep ! SDM_coalescence_substep = "adaptive"
    integer, intent(in) :: sd_num    ! Number of super-droplets
    integer, intent(in) :: sd_numasl ! Number of kind of chemical material contained as water-soluble aerosol in super droplets
    real(RP_MP), intent(in) :: sd_vz(1:sd_num) ! terminal velocity of super-droplets
    integer, intent(in) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(in) :: sort_tag(dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(inout) :: icp(1:sd_num) ! index of coalescence pair
    integer(IP_IDX), intent(inout) :: idx(sd_num)
    real(RP_MP),    intent(inout) :: sd_rk(1:sd_num)
    real(RP_MP),    intent(inout) :: sd_ri(1:sd_num)
    real(RP_MP),    intent(inout) :: sd_rj(1:sd_num)
    integer(IP_ND), intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP),    intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
    real(RP_MP),    intent(inout) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    integer, intent(out) :: num_merged

    ! flags
    logical :: flag_droplet_merged_inbox
    logical :: flag_droplet_merged_incell(dim)

    ! working array
    integer(IP_ND) :: ncol(sd_num/2)

    real(DP) :: tleft(dim) ! time of the step left of each cell
    integer :: ntaken(dim) ! substeps taken by each cell
    real(RP) :: ivolume_sub(dim) ! inverse of cell volume * time of the substep / dt
    integer, allocatable :: sort_freq_s(:), sort_tag_s(:), icp_s(:) ! pairs of the later substeps
    integer :: s

    num_merged = 0

    if( .not. substep ) then
       call sdm_coales_main( &
          dim, dt, ivolume, &
          sd_num, sd_numasl, sd_vz, &
          sort_freq, sort_tag, icp, &
          sd_n,sd_r,sd_asl, &
          ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
       call set_merged_invalid( sort_freq, sort_tag, icp )
       return
    endif

    ! substeps: each takes 1/M of the time left of a cell, M from its SDs as they are then
    tleft(:) = dt
    ntaken(:) = 0
    call sdm_coales_substep_next( dim, dt, ivolume, .false., sd_num, sd_vz, sort_freq, sort_tag, icp, &
                                  sd_n, sd_r, tleft, ntaken, ivolume_sub )
    call sdm_coales_main( &
       dim, dt, ivolume_sub, &
       sd_num, sd_numasl, sd_vz, &
       sort_freq, sort_tag, icp, &
       sd_n,sd_r,sd_asl, &
       ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
    call set_merged_invalid( sort_freq, sort_tag, icp )

    if( any(tleft(:) > 0.0_DP) ) then
       allocate( sort_freq_s(dim+1), sort_tag_s(dim+1), icp_s(sd_num) )
       s = 1
       do while( any(tleft(:) > 0.0_DP) )
          s = s + 1
          ! a new random pairing of the SDs still present in the cells with time left
          call sdm_coales_preparation( dim, sd_num, idx, sort_freq_s, sort_tag_s, icp_s, tleft(:) > 0.0_DP )
          call sdm_coales_substep_next( dim, dt, ivolume, s == max_substeps, sd_num, sd_vz, &
                                        sort_freq_s, sort_tag_s, icp_s, sd_n, sd_r, tleft, ntaken, ivolume_sub )
          call sdm_coales_main( &
             dim, dt, ivolume_sub, &
             sd_num, sd_numasl, sd_vz, &
             sort_freq_s, sort_tag_s, icp_s, &
             sd_n,sd_r,sd_asl, &
             ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
          call set_merged_invalid( sort_freq_s, sort_tag_s, icp_s )
       enddo
       deallocate( sort_freq_s, sort_tag_s, icp_s )
    endif
    call sdm_coales_substep_stats( dim, ntaken )

    return

  contains

    !> Set the SDs merged by sdm_coales_main (multiplicity 0) to INVALID
    subroutine set_merged_invalid( freq, tag, pair )
      integer, intent(in) :: freq(dim+1), tag(dim+1), pair(1:sd_num)

      integer :: tag2(dim+1)
      integer :: m, n, tp

      if( .not. flag_droplet_merged_inbox ) return

      tag2(1) = 0
      do m=2, dim+1
         if( freq(m-1) <= 1 ) then
            tag2(m) = tag2(m-1)
         else
            tag2(m) = tag2(m-1) + freq(m-1)/2
         endif
      enddo

      do m=1, dim
         if( freq(m) <= 1 ) cycle
         if( .not. flag_droplet_merged_incell(m) ) cycle

         do n=1, freq(m)/2
            if( ncol(tag2(m) + n) == MERGED ) then
               tp = pair( tag(m) + n + freq(m)/2 )
               idx( tp ) = 0
               sd_rk( tp ) = INVALID
               sd_ri( tp ) = INVALID
               sd_rj( tp ) = INVALID
               num_merged = num_merged + 1
            endif
         end do
      enddo

    end subroutine set_merged_invalid

 end subroutine sdm_coales_rp

!OCL SERIAL
 subroutine sdm_coales_ipos( &
     dim, dt, ivolume, substep, &
     sd_num, sd_numasl, sd_vz, &
     sort_freq, sort_tag, icp, &
     idx, sd_qk, sd_qi, sd_qj, &
     sd_n, sd_r, sd_asl, &
     num_merged )
    use m_sdm_common, only: &
       IP_POS, &
       INVALID => INVALID_POS

    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! tims step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
    logical, intent(in) :: substep ! SDM_coalescence_substep = "adaptive"
    integer, intent(in) :: sd_num    ! Number of super-droplets
    integer, intent(in) :: sd_numasl ! Number of kind of chemical material contained as water-soluble aerosol in super droplets
    real(RP_MP), intent(in) :: sd_vz(1:sd_num) ! terminal velocity of super-droplets
    integer, intent(in) :: sort_freq(dim+1) ! number of super-droplets in each SD-grid
    integer, intent(in) :: sort_tag(dim+1) ! accumulated number of super-droplets in each SD-grid -1
    integer, intent(inout) :: icp(1:sd_num) ! index of coalescence pair
    integer(IP_IDX), intent(inout) :: idx(sd_num)
    integer(IP_POS), intent(inout) :: sd_qk(1:sd_num)
    integer(IP_POS), intent(inout) :: sd_qi(1:sd_num)
    integer(IP_POS), intent(inout) :: sd_qj(1:sd_num)
    integer(IP_ND), intent(inout) :: sd_n(1:sd_num)  ! multiplicity of super-droplets
    real(RP_MP),    intent(inout) :: sd_r(1:sd_num)  ! equivalent radius of super-droplets
    real(RP_MP),    intent(inout) :: sd_asl(1:sd_num,1:sd_numasl) ! aerosol mass of super-droplets
    integer, intent(out) :: num_merged

    ! flags
    logical :: flag_droplet_merged_inbox
    logical :: flag_droplet_merged_incell(dim)

    ! working array
    integer(IP_ND) :: ncol(sd_num/2)

    real(DP) :: tleft(dim) ! time of the step left of each cell
    integer :: ntaken(dim) ! substeps taken by each cell
    real(RP) :: ivolume_sub(dim) ! inverse of cell volume * time of the substep / dt
    integer, allocatable :: sort_freq_s(:), sort_tag_s(:), icp_s(:) ! pairs of the later substeps
    integer :: s

    num_merged = 0

    if( .not. substep ) then
       call sdm_coales_main( &
          dim, dt, ivolume, &
          sd_num, sd_numasl, sd_vz, &
          sort_freq, sort_tag, icp, &
          sd_n,sd_r,sd_asl, &
          ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
       call set_merged_invalid( sort_freq, sort_tag, icp )
       return
    endif

    ! substeps: each takes 1/M of the time left of a cell, M from its SDs as they are then
    tleft(:) = dt
    ntaken(:) = 0
    call sdm_coales_substep_next( dim, dt, ivolume, .false., sd_num, sd_vz, sort_freq, sort_tag, icp, &
                                  sd_n, sd_r, tleft, ntaken, ivolume_sub )
    call sdm_coales_main( &
       dim, dt, ivolume_sub, &
       sd_num, sd_numasl, sd_vz, &
       sort_freq, sort_tag, icp, &
       sd_n,sd_r,sd_asl, &
       ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
    call set_merged_invalid( sort_freq, sort_tag, icp )

    if( any(tleft(:) > 0.0_DP) ) then
       allocate( sort_freq_s(dim+1), sort_tag_s(dim+1), icp_s(sd_num) )
       s = 1
       do while( any(tleft(:) > 0.0_DP) )
          s = s + 1
          ! a new random pairing of the SDs still present in the cells with time left
          call sdm_coales_preparation( dim, sd_num, idx, sort_freq_s, sort_tag_s, icp_s, tleft(:) > 0.0_DP )
          call sdm_coales_substep_next( dim, dt, ivolume, s == max_substeps, sd_num, sd_vz, &
                                        sort_freq_s, sort_tag_s, icp_s, sd_n, sd_r, tleft, ntaken, ivolume_sub )
          call sdm_coales_main( &
             dim, dt, ivolume_sub, &
             sd_num, sd_numasl, sd_vz, &
             sort_freq_s, sort_tag_s, icp_s, &
             sd_n,sd_r,sd_asl, &
             ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )
          call set_merged_invalid( sort_freq_s, sort_tag_s, icp_s )
       enddo
       deallocate( sort_freq_s, sort_tag_s, icp_s )
    endif
    call sdm_coales_substep_stats( dim, ntaken )

    return

  contains

    !> Set the SDs merged by sdm_coales_main (multiplicity 0) to INVALID
    subroutine set_merged_invalid( freq, tag, pair )
      integer, intent(in) :: freq(dim+1), tag(dim+1), pair(1:sd_num)

      integer :: tag2(dim+1)
      integer :: m, n, tp

      if( .not. flag_droplet_merged_inbox ) return

      tag2(1) = 0
      do m=2, dim+1
         if( freq(m-1) <= 1 ) then
            tag2(m) = tag2(m-1)
         else
            tag2(m) = tag2(m-1) + freq(m-1)/2
         endif
      enddo

      do m=1, dim
         if( freq(m) <= 1 ) cycle
         if( .not. flag_droplet_merged_incell(m) ) cycle

         do n=1, freq(m)/2
            if( ncol(tag2(m) + n) == MERGED ) then
               tp = pair( tag(m) + n + freq(m)/2 )
               idx( tp ) = 0
               sd_qk( tp ) = INVALID
               sd_qi( tp ) = INVALID
               sd_qj( tp ) = INVALID
               num_merged = num_merged + 1
            endif
         end do
      enddo

    end subroutine set_merged_invalid

 end subroutine sdm_coales_ipos

end module m_sdm_coalescence
