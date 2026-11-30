#include "sdm_shifta.h"
!-------------------------------------------------------------------------------
!> module ATMOSPHERE / Physics Cloud Microphysics / SDM
!!
!! @par Description
!!          Utility subroutines dealing super-droplet IDs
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
module m_sdm_idutil
   !$ use omp_lib
   use scale_precision
   use m_sdm_common, only: &
      RP_MP, &
      IP_ND, &
      IP_POS, &
      IP_IDX

  implicit none
  private
  public :: get_particle_cell_index
  public :: sdm_sort
  public :: count_sort

  interface get_particle_cell_index
     module procedure get_particle_cell_index_ip
     module procedure get_particle_cell_index_rp
  end interface get_particle_cell_index

contains

!OCL SERIAL
   subroutine get_particle_cell_index_ip( &
      KA, KS, KE, IA, IS, IE, JA, JS, JE,&
      sd_num, ik, ii, ij, &
      index )
      use m_sdm_common, only: &
         ! To vectorize loop for a64fx, SHIFT should be parameter
         INVALID => INVALID_POS, &
         SHIFT => SHIFT_BITS
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: sd_num  ! number of super-droplets
    integer(IP_POS), intent(in) :: ik(1:sd_num)  ! index[k/real] of super-droplets
    integer(IP_POS), intent(in) :: ii(1:sd_num)  ! index[i/real] of super-droplets
    integer(IP_POS), intent(in) :: ij(1:sd_num)  ! index[j/real] of super-droplets
    integer(IP_IDX), intent(out) :: index(1:sd_num)   ! id that super-droplets sorted by sd-grids

    integer :: n
    integer(IP_POS) :: i, j, k, p, q, r, s, t

    p = (IE-IS+1)/2
    q = (JE-JS+1)/2
    r = (KE-KS+1)/2

    s = (KE-KS+1)*(IE-IS+1)
    t = (KE-KS+1)

    !$omp simd
    do n=1, sd_num

       index(n) = 0

       if( ik(n) /= INVALID ) then

          i = shifta(ii(n), SHIFT) + p
          j = shifta(ij(n), SHIFT) + q
          k = shifta(ik(n), SHIFT) + r

          index(n) = s*j + t*i + k + 1_IP_POS
          !index(n) = (JE-JS+1)*(IE-IS+1)*k + (IE-IS+1)*j + i + 1

       end if

    end do


    return
 end subroutine get_particle_cell_index_ip

!!$!OCL SERIAL
!!$ subroutine get_particle_cell_index_rp( &
!!$    KA, KS, KE, IA, IS, IE, JA, JS, JE, &
!!$    sd_num, sd_rk, sd_ri ,sd_rj, &
!!$    index )
!!$    use m_sdm_common, only: &
!!$       INVALID
!!$    integer, intent(in) :: KA, KS, KE
!!$    integer, intent(in) :: IA, IS, IE
!!$    integer, intent(in) :: JA, JS, JE
!!$    integer, intent(in) :: sd_num  ! number of super-droplets
!!$    real(RP_MP), intent(in) :: sd_rk(1:sd_num)  ! index[k/real] of super-droplets
!!$    real(RP_MP), intent(in) :: sd_ri(1:sd_num)  ! index[i/real] of super-droplets
!!$    real(RP_MP), intent(in) :: sd_rj(1:sd_num)  ! index[j/real] of super-droplets
!!$    integer(IP_IDX), intent(out) :: index(1:sd_num)   ! id that super-droplets sorted by sd-grids
!!$
!!$    integer :: i, j, k, n
!!$
!!$    !$omp simd
!!$    do n=1, sd_num
!!$
!!$       index(n) = 0
!!$
!!$       if( sd_rk(n) /= INVALID ) then
!!$
!!$          i = int(sd_ri(n)) - (IS-1)
!!$          j = int(sd_rj(n)) - (JS-1)
!!$          k = int(sd_rk(n)) - (KS-1)
!!$
!!$          index(n) = (KE-KS+1)*(IE-IS+1)*j + (KE-KS+1)*i + k + 1
!!$          !index(n) = (JE-JS+1)*(IE-IS+1)*k + (IE-IS+1)*j + i + 1
!!$
!!$       end if
!!$
!!$    end do
!!$
!!$
!!$    return
!!$ end subroutine get_particle_cell_index_rp

!OCL SERIAL
 subroutine get_particle_cell_index_rp( &
    KA, KS, KE, IA, IS, IE, JA, JS, JE,&
    sd_num, ik, ii, ij, &
    index )
    use m_sdm_common, only: &
       ! To vectorize loop for a64fx, SHIFT should be parameter
       RP_MP, &
       INVALID, &
       SHIFT => SHIFT_BITS
    integer, intent(in) :: KA, KS, KE
    integer, intent(in) :: IA, IS, IE
    integer, intent(in) :: JA, JS, JE
    integer, intent(in) :: sd_num  ! number of super-droplets
    real(RP_MP), intent(in) :: ik(1:sd_num)  ! index[k/real] of super-droplets
    real(RP_MP), intent(in) :: ii(1:sd_num)  ! index[i/real] of super-droplets
    real(RP_MP), intent(in) :: ij(1:sd_num)  ! index[j/real] of super-droplets
    integer(IP_IDX), intent(out) :: index(1:sd_num)   ! id that super-droplets sorted by sd-grids

    integer :: n
    integer :: i, j, k, s, t
    integer :: p, q, r
    real(RP_MP) :: fac_shift

    fac_shift = 1.0_RP_MP / 2.0_RP_MP ** SHIFT

    p = (IE-IS+1)/2
    q = (JE-JS+1)/2
    r = (KE-KS+1)/2

    s = (KE-KS+1)*(IE-IS+1)
    t = (KE-KS+1)

    !$omp simd
    do n=1, sd_num

       index(n) = 0

       if( ik(n) /= INVALID ) then

          ! the floor of the scaled position (exact: an integer number of 2^-SHIFT cells times
          ! 2^-SHIFT), then the half block width as an integer. Adding the width in floating point
          ! first rounds a position one unit below a cell boundary up to the next cell once the sum
          ! reaches 8 (blocks of more than 8 cells).
          i = int(floor(ii(n)*fac_shift)) + p
          j = int(floor(ij(n)*fac_shift)) + q
          k = int(floor(ik(n)*fac_shift)) + r

          index(n) = s*j + t*i + k + 1
          !index(n) = (JE-JS+1)*(IE-IS+1)*k + (IE-IS+1)*j + i + 1

       end if

    end do


    return
 end subroutine get_particle_cell_index_rp

!OCL SERIAL
  subroutine sdm_sort( dim, sd_num, idx, &
     sort_id, sort_key, sort_freq, sort_tag, flag)
    integer, intent(in) :: dim
    integer, intent(in) :: sd_num  ! number of super-droplets
    integer(IP_IDX), intent(in) :: idx(1:sd_num)  ! index of super-droplets
    integer, intent(out) :: sort_id(1:sd_num)   ! id that super-droplets sorted by sd-grids
    integer, intent(out) :: sort_key(1:sd_num)  ! sort key
    integer, intent(out) :: sort_freq(dim+1)  ! number of super-droplets in each sd-grid
    integer, intent(out) :: sort_tag(dim+1)     ! accumulated number of super-droplets in each sd-grid
    logical, intent(in), optional :: flag(dim)

    integer :: max_key, key
    integer :: i, n

    max_key = dim + 1

    if( present(flag) ) then

       !$omp simd
       do n=1, sd_num

          key = max_key
          i = idx(n)
          if( i>0 ) then
             if( flag(i) ) then
                key = i
             endif
          end if
          sort_key(n) = key

       end do

    else

       !$omp simd
       do n=1, sd_num

          key = max_key
          i = idx(n)
          if( i>0 ) then
             key = i
          end if
          sort_key(n) = key

       end do

    endif

    call count_sort( sort_key, 1, max_key, &
       sort_freq, sort_tag, sort_id )

    return
 end subroutine sdm_sort

!OCL SERIAL
 subroutine count_sort( sort_key, min_key, max_key, sort_freq, sort_tag, sort_id )
    integer, intent(in)    :: sort_key(:) ! key
    integer, intent(in)    :: min_key
    integer, intent(in)    :: max_key
    integer, intent(out)   :: sort_freq(min_key:max_key)  ! frequency
    integer, intent(out)   :: sort_tag(min_key:max_key) ! accumulated
    integer, intent(inout) :: sort_id(:)
    integer                :: pos(min_key:max_key) ! accumulated

    integer :: n, m, nn

    nn = size(sort_key)

    ! count numbers in each bin
    sort_freq(:) = 0
    do n = 1, nn
       m = sort_key(n)
       sort_freq(m) = sort_freq(m) + 1
    enddo

    ! cumulative distribution
    sort_tag(min_key) = 0
    do m = min_key, max_key-1
       sort_tag(m+1) = sort_tag(m) + sort_freq(m)
    enddo

    ! find location
    pos(:) = sort_tag(:)
    do n = 1, nn
       m   = sort_key(n)
       pos(m) = pos(m) + 1
       sort_id( pos(m) ) = n
    enddo

 end subroutine count_sort

end module m_sdm_idutil
