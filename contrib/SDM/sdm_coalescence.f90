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

  integer, parameter :: RP_RND = RP_MP
  integer, parameter :: freq_max_limit = 4096
  integer(IP_ND) :: MERGED = (-2_8)**(IP_ND*8-1)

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

    end do

    return
 end subroutine sdm_coales_preparation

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
    use m_sdm_common, only: &
       ONE_PI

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

    real(RP_MP), parameter :: micro2m = 1.E-6_RP_MP           ! converter of unit [micro m] => [m]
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
    real(RP_MP) :: sd_r3   ! radius of super-droplets
    real(RP_MP) :: sd_r4   ! with large/small multiplicity
    !real(RP_MP) :: sd_rk1  ! index[k/real] of super-droplets with large multiplicity
    real(RP_MP) :: dvz     ! difference in terminal velocity of a pair of super-droplets
    real(RP_MP) :: sumr
    real(RP_MP) :: frac    ! fraction parts
    real(RP_MP) :: rq      ! radius ratio of a pair of super-droplets
    real(RP_MP) :: p       ! temporary
    real(RP_MP) :: q       ! temporary

    integer(IP_ND) :: sd_nmax  ! maximum multiplicity
    integer(IP_ND) :: sd_n1    ! multiplicity of super-droplets with large multiplicity
    integer(IP_ND) :: sd_n2    ! multiplicity of super-droplets  with small multiplicity
    integer(IP_ND) :: sd_n3    ! multiplicity of super-droplets  with small multiplicity

    integer :: irr, iqq           ! index of coef.
    integer :: i, k, m, n
    integer :: tc, tp             ! index

    integer :: sort_tagm
    integer :: sort_freqm
    integer :: sort_tag2m
    integer :: icptc, icptp

    integer :: sort_tag2(dim+1) ! number of super-droplets in each SD-grid

    real(RP_MP) :: a, b, c
    real(RP_MP) :: ecoll_t(22,0:16)
    real(RP_MP) :: e1, e2, e3, e4
    !real(RP_MP) :: scale(8), offset1(8), offset2(8)

    sort_tag2(1) = 0
    do m=2, dim+1
       if( sort_freq(m-1) <= 1 ) then
          sort_tag2(m) = sort_tag2(m-1)
       else
          sort_tag2(m) = sort_tag2(m-1) + sort_freq(m-1)/2
       endif
    enddo

    ! modify kernel table for table boundary
    do k = 1, 15
       do i = 1, 21
          ecoll_t(i,k) = ecoll(k,i)
          if( k==15 ) then
             ! limiter
             ecoll_t(i,k) = min(ecoll_t(i,k), 1.0_RP_MP)
          endif
          ! scaling
          ecoll_t(i,k) = ecoll_t(i,k) * ONE_PI * ( micro2m * micro2m )
       enddo
    enddo
    ecoll_t(:,0) = ecoll_t(:,1)
    ecoll_t(:,16) = ecoll_t(:,15)
    ecoll_t(22,:) = ecoll_t(21,:)

!!$    scale(1) = 0.0_RP_MP
!!$    scale(2) = 0.5_RP_MP
!!$    scale(3) = 0.2_RP_MP
!!$    scale(4) = 0.1_RP_MP
!!$    scale(5) = 1.0_RP_MP / 30.0_RP_MP
!!$    scale(6) = 0.02_RP_MP
!!$    scale(7) = 0.01_RP_MP
!!$    scale(8) = 0.0_RP_MP
!!$
!!$    offset1(1) = 0
!!$    offset1(2) = r0col(1)
!!$    offset1(3) = r0col(3)
!!$    offset1(4) = r0col(7)
!!$    offset1(5) = r0col(11)
!!$    offset1(6) = r0col(12)
!!$    offset1(7) = r0col(14)
!!$    offset1(8) = r0col(15)
!!$
!!$    offset2(1) = 1.0_RP_MP
!!$    offset2(2) = 2.0_RP_MP
!!$    offset2(3) = 4.0_RP_MP
!!$    offset2(4) = 8.0_RP_MP
!!$    offset2(5) = 12.0_RP_MP
!!$    offset2(6) = 13.0_RP_MP
!!$    offset2(7) = 15.0_RP_MP
!!$    offset2(8) = 16.0_RP_MP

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

          sd_r1 = sd_r(icptc)
          sd_r2 = sd_r(icptp)

          sumr = sd_r1 + sd_r2
          sd_r3 = max( sd_r1, sd_r2 )
          sd_r4 = min( sd_r1, sd_r2 )

          rq = sd_r4 / sd_r3
          q  = 20.0_RP_MP * rq + 2.0_RP_MP

          !! Get index of the array {r0,rat}.

          if( sd_r3 <= 6.0_RP_MP ) then
             irr = 1
             p = 0.0_RP_MP
          elseif( sd_r3 <= 10.0_RP_MP ) then
             !p = 0.5_RP_MP * ( sd_r3 - 6.0_RP_MP ) + 2.0_RP_MP
             p = 0.5_RP_MP * sd_r3 - 1.0_RP_MP
             irr = p
             p = p - irr
          elseif( sd_r3 <= 30.0_RP_MP ) then
             !p = 0.2_RP_MP * ( sd_r3 - 10.0_RP_MP ) + 4.0_RP_MP
             p = 0.2_RP_MP * sd_r3 + 2.0_RP_MP
             irr = p
             p = p - irr
          elseif( sd_r3 <= 70.0_RP_MP ) then
             !p = 0.1_RP_MP * ( sd_r3 - 30.0_RP_MP ) + 8.0_RP_MP
             p = 0.1_RP_MP * sd_r3 + 5.0_RP_MP
             irr = p
             p = p - irr
          elseif( sd_r3 <= 100.0_RP_MP ) then
             p = ( sd_r3 - 70.0_RP_MP ) / 30.0_RP_MP + 12.0_RP_MP
             irr = p
             p = p - irr
          elseif( sd_r3 <= 200.0_RP_MP ) then
             !p = 0.02_RP_MP * ( sd_r3 - 100.0_RP_MP ) + 13.0_RP_MP
             p = 0.02_RP_MP * sd_r3 + 11.0_RP_MP
             irr = p
             p = p - irr
          elseif( sd_r3 <= 300.0_RP_MP ) then
             !p = 0.01_RP_MP * ( sd_r3 - 200.0_RP_MP ) + 15.0_RP_MP
             p = 0.01_RP_MP * sd_r3 + 13.0_RP_MP
             irr = p
             p = p - irr
          else
             irr = 16
             p = 0.0_RP_MP
          endif

!!$          if( sd_r3 <= 6.0_RP_MP ) then
!!$             i=1
!!$          elseif( sd_r3 <= 10.0_RP_MP ) then
!!$             i=2
!!$          elseif( sd_r3 <= 30.0_RP_MP ) then
!!$             i=3
!!$          elseif( sd_r3 <= 70.0_RP_MP ) then
!!$             i=4
!!$          elseif( sd_r3 <= 100.0_RP_MP ) then
!!$             i=5
!!$          elseif( sd_r3 <= 200.0_RP_MP ) then
!!$             i=6
!!$          elseif( sd_r3 <= 300.0_RP_MP ) then
!!$             i=7
!!$          else
!!$             i=8
!!$          endif
!!$
!!$          p = scale(i) * ( sd_r3 - offset1(i) ) + offset2(i)
!!$          irr = int(p)
!!$          p = p - irr

          iqq = q
          q = q - iqq

          e1 = ecoll_t(iqq-1,irr-1)
          e2 = ecoll_t(iqq,  irr-1)
          e3 = ecoll_t(iqq-1,irr)
          e4 = ecoll_t(iqq,  irr)

          a = (1.0_RP_MP - q) * e1 + q * e2
          b = (1.0_RP_MP - q) * e3 + q * e4
          c = (1.0_RP_MP - p) * a  + p * b

          !! Get c_rate
          c_rate(sort_tag2m + n) = sumr * sumr * c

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

          sd_ncol = min( sd_ncol, int(sd_n1/sd_n2,kind=IP_ND) )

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
             sd_n3 = int( sd_n2/2, kind=IP_ND )
             sd_n1 = sd_n1 - sd_n3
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

    return
 end subroutine sdm_coales_main

!OCL SERIAL
  subroutine sdm_coales_rp( &
     dim, dt, ivolume, &
     sd_num, sd_numasl, sd_vz, &
     sort_freq, sort_tag, icp, &
     idx, sd_rk, sd_ri, sd_rj, &
     sd_n,sd_r,sd_asl, &
     num_merged )
    use m_sdm_random_mt, only: &
       RANDOM_uniform
    use m_sdm_common, only: &
       INVALID

    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! tims step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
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
    integer(IP_ND) :: sd_ncol ! how many times coalescence occurs

    integer :: m, n
    integer :: tc, tp             ! index
    integer :: icptp
    integer :: sort_tagm
    integer :: sort_freqm
    integer :: sort_tag2m

    integer :: sort_tag2(dim+1) ! number of super-droplets in each SD-grid

    call sdm_coales_main( &
       dim, dt, ivolume, &
       sd_num, sd_numasl, sd_vz, &
       sort_freq, sort_tag, icp, &
       sd_n,sd_r,sd_asl, &
       ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )

    ! set merged SD to INVALID

    num_merged = 0
    if( flag_droplet_merged_inbox ) then

       sort_tag2(1) = 0
       do m=2, dim+1
          if( sort_freq(m-1) <= 1 ) then
             sort_tag2(m) = sort_tag2(m-1)
          else
             sort_tag2(m) = sort_tag2(m-1) + sort_freq(m-1)/2
          endif
       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                idx( icptp ) = 0
                num_merged = num_merged + 1
             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_rk( icptp ) = INVALID

             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_ri( icptp ) = INVALID

             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_rj( icptp ) = INVALID

             endif

          end do

       enddo

    endif

    return
 end subroutine sdm_coales_rp

!OCL SERIAL
 subroutine sdm_coales_ipos( &
     dim, dt, ivolume, &
     sd_num, sd_numasl, sd_vz, &
     sort_freq, sort_tag, icp, &
     idx, sd_qk, sd_qi, sd_qj, &
     sd_n, sd_r, sd_asl, &
     num_merged )
    use m_sdm_random_mt, only: &
       RANDOM_uniform
    use m_sdm_common, only: &
       IP_POS, &
       INVALID => INVALID_POS

    integer, intent(in) :: dim
    real(DP), intent(in) :: dt              ! tims step
    real(RP), intent(in) :: ivolume(dim) ! inverse of cell volume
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
    integer(IP_ND) :: sd_ncol ! how many times coalescence occurs

    integer :: m, n
    integer :: tc, tp             ! index
    integer :: icptp
    integer :: sort_tagm
    integer :: sort_freqm
    integer :: sort_tag2m

    integer :: sort_tag2(dim+1) ! number of super-droplets in each SD-grid

    call sdm_coales_main( &
       dim, dt, ivolume, &
       sd_num, sd_numasl, sd_vz, &
       sort_freq, sort_tag, icp, &
       sd_n,sd_r,sd_asl, &
       ncol, flag_droplet_merged_inbox, flag_droplet_merged_incell )

    ! set merged SD to INVALID

    num_merged = 0
    if( flag_droplet_merged_inbox ) then

       sort_tag2(1) = 0
       do m=2, dim+1
          if( sort_freq(m-1) <= 1 ) then
             sort_tag2(m) = sort_tag2(m-1)
          else
             sort_tag2(m) = sort_tag2(m-1) + sort_freq(m-1)/2
          endif
       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                idx( icptp ) = 0
                num_merged = num_merged + 1
             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_qk( icptp ) = INVALID

             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_qi( icptp ) = INVALID

             endif

          end do

       enddo

       do m=1, dim
          sort_freqm = sort_freq(m)
          if( sort_freqm <= 1 ) cycle

          if( .not. flag_droplet_merged_incell(m) ) cycle

          sort_tagm = sort_tag(m)
          sort_tag2m = sort_tag2(m)

          do n=1, sort_freqm/2

             sd_ncol = ncol(sort_tag2m + n)

             if( sd_ncol == MERGED ) then

                tp = sort_tagm + n + sort_freqm/2
                icptp = icp(tp)
                sd_qj( icptp ) = INVALID

             endif

          end do

       enddo

    endif

    return
 end subroutine sdm_coales_ipos

end module m_sdm_coalescence
