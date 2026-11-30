module test_comm

  !-----------------------------------------------------------------------------
  use scale_precision
  !-----------------------------------------------------------------------------
  implicit none
  private
  !-----------------------------------------------------------------------------
  public :: test_comm_run
  public :: test_comm_run_2Dtopology
  public :: test_gconv_run

  real(RP) :: data_P
  real(RP) :: data_W
  real(RP) :: data_N
  real(RP) :: data_E
  real(RP) :: data_S
  real(RP) :: data_NW
  real(RP) :: data_NE
  real(RP) :: data_SW
  real(RP) :: data_SE
  real(RP) :: data_D
  real(RP) :: data_WD
  real(RP) :: data_ND
  real(RP) :: data_ED
  real(RP) :: data_SD
  real(RP) :: data_NWD
  real(RP) :: data_NED
  real(RP) :: data_SWD
  real(RP) :: data_SED
  real(RP) :: data_U
  real(RP) :: data_WU
  real(RP) :: data_NU
  real(RP) :: data_EU
  real(RP) :: data_SU
  real(RP) :: data_NWU
  real(RP) :: data_NEU
  real(RP) :: data_SWU
  real(RP) :: data_SEU

contains

  subroutine test_comm_run_2Dtopology
    use scale_atmos_grid_cartesC_index
    use scale_prc, only: &
       PRC_LOCAL_COMM_WORLD, &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_next => PRC_next_2Dtopology, &
       PRC_W, &
       PRC_N, &
       PRC_E, &
       PRC_S, &
       PRC_NW, &
       PRC_NE, &
       PRC_SW, &
       PRC_SE, &
       PRC_HAS_W => PRC_HAS_W_2Dtopology, &
       PRC_HAS_N => PRC_HAS_N_2Dtopology, &
       PRC_HAS_E => PRC_HAS_E_2Dtopology, &
       PRC_HAS_S => PRC_HAS_S_2Dtopology
    use scale_comm_cartesC, only: &
       COMM_regist
    implicit none

    integer, parameter :: KA2 = 10, IA2 = 12, IHALO2 = 4, JA2 = 9, JHALO2 = 3
    integer :: IS2, IE2, JS2, JE2
    integer :: gid
    !===========================================================================

    data_P = real(PRC_myrank, RP)
    if ( PRC_HAS_W ) then
       data_W = real(PRC_next(PRC_W), RP)
    else
       data_W = data_P
    end if
    if ( PRC_HAS_N ) then
       data_N = real(PRC_next(PRC_N), RP)
    else
       data_N = data_P
    end if
    if ( PRC_HAS_E ) then
       data_E = real(PRC_next(PRC_E), RP)
    else
       data_E = data_P
    end if
    if ( PRC_HAS_S ) then
       data_S = real(PRC_next(PRC_S), RP)
    else
       data_S = data_P
    end if
    if ( PRC_HAS_N ) then
       if ( PRC_HAS_W ) then
          data_NW = real(PRC_next(PRC_NW), RP)
       else
          data_NW = real(PRC_next(PRC_N), RP)
       end if
       if ( PRC_HAS_E ) then
          data_NE = real(PRC_next(PRC_NE), RP)
       else
          data_NE = real(PRC_next(PRC_N), RP)
       end if
    else
       if ( PRC_HAS_W ) then
          data_NW = real(PRC_next(PRC_W), RP)
       else
          data_NW = data_P
       end if
       if ( PRC_HAS_E ) then
          data_NE = real(PRC_next(PRC_E), RP)
       else
          data_NE = data_P
       end if
    end if
    if ( PRC_HAS_S ) then
       if ( PRC_HAS_W ) then
          data_SW = real(PRC_next(PRC_SW), RP)
       else
          data_SW = real(PRC_next(PRC_S), RP)
       end if
       if ( PRC_HAS_E ) then
          data_SE = real(PRC_next(PRC_SE), RP)
       else
          data_SE = real(PRC_next(PRC_S), RP)
       end if
    else
       if ( PRC_HAS_W ) then
          data_SW = real(PRC_next(PRC_W), RP)
       else
          data_SW = data_P
       end if
       if ( PRC_HAS_E ) then
          data_SE = real(PRC_next(PRC_E), RP)
       else
          data_SE = data_P
       end if
    end if

    IS2 = IHALO2 + 1
    IE2 = IA2 - IHALO2
    JS2 = JHALO2 + 1
    JE2 = JA2 - JHALO2

    call COMM_regist( KA2, IA2, JA2, IHALO2, JHALO2, gid, &
       COMM_world_in = PRC_LOCAL_COMM_WORLD, PRC_next_in = PRC_next )

    call test_vars( KA2, IA2, IS2, IE2, JA2, JS2, JE2, gid )

    call test_vars8( KA2, IA2, IS2, IE2, JA2, JS2, JE2, gid )

 end subroutine test_comm_run_2Dtopology

  subroutine test_comm_run
    use scale_atmos_grid_cartesC_index
    use scale_prc, only: &
       PRC_LOCAL_COMM_WORLD, &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_next, &
       PRC_W, &
       PRC_N, &
       PRC_E, &
       PRC_S, &
       PRC_NW, &
       PRC_NE, &
       PRC_SW, &
       PRC_SE, &
       PRC_D,    &
       PRC_WD,   &
       PRC_ND,   &
       PRC_ED,   &
       PRC_SD,   &
       PRC_NWD,  &
       PRC_NED,  &
       PRC_SWD,  &
       PRC_SED,  &
       PRC_U,    &
       PRC_WU,   &
       PRC_NU,   &
       PRC_EU,   &
       PRC_SU,   &
       PRC_NWU,  &
       PRC_NEU,  &
       PRC_SWU,  &
       PRC_SEU,  &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_D, &
       PRC_HAS_U
    use scale_comm_cartesC, only: &
       COMM_regist
    implicit none

    integer, parameter :: KA2 = 10, IA2 = 12, IHALO2 = 4, JA2 = 9, JHALO2 = 3, KHALO2 = 2
    integer :: IS2, IE2, JS2, JE2, KS2, KE2
    integer :: gid
    !===========================================================================

    data_P = real(PRC_myrank, RP)
    if ( PRC_HAS_W ) then
       data_W = real(PRC_next(PRC_W), RP)
    else
       data_W = data_P
    end if
    if ( PRC_HAS_N ) then
       data_N = real(PRC_next(PRC_N), RP)
    else
       data_N = data_P
    end if
    if ( PRC_HAS_E ) then
       data_E = real(PRC_next(PRC_E), RP)
    else
       data_E = data_P
    end if
    if ( PRC_HAS_S ) then
       data_S = real(PRC_next(PRC_S), RP)
    else
       data_S = data_P
    end if

    if ( PRC_HAS_N ) then
       if ( PRC_HAS_W ) then
          data_NW = real(PRC_next(PRC_NW), RP)
       else
          data_NW = real(PRC_next(PRC_N), RP)
       end if
       if ( PRC_HAS_E ) then
          data_NE = real(PRC_next(PRC_NE), RP)
       else
          data_NE = real(PRC_next(PRC_N), RP)
       end if
    else
       if ( PRC_HAS_W ) then
          data_NW = real(PRC_next(PRC_W), RP)
       else
          data_NW = data_P
       end if
       if ( PRC_HAS_E ) then
          data_NE = real(PRC_next(PRC_E), RP)
       else
          data_NE = data_P
       end if
    end if
    if ( PRC_HAS_S ) then
       if ( PRC_HAS_W ) then
          data_SW = real(PRC_next(PRC_SW), RP)
       else
          data_SW = real(PRC_next(PRC_S), RP)
       end if
       if ( PRC_HAS_E ) then
          data_SE = real(PRC_next(PRC_SE), RP)
       else
          data_SE = real(PRC_next(PRC_S), RP)
       end if
    else
       if ( PRC_HAS_W ) then
          data_SW = real(PRC_next(PRC_W), RP)
       else
          data_SW = data_P
       end if
       if ( PRC_HAS_E ) then
          data_SE = real(PRC_next(PRC_E), RP)
       else
          data_SE = data_P
       end if
    end if

    if ( PRC_HAS_D ) then
       data_D = real(PRC_next(PRC_D), RP)
    else
       data_D = data_P
    end if
    if ( PRC_HAS_U ) then
       data_U = real(PRC_next(PRC_U), RP)
    else
       data_U = data_P
    end if

    if( PRC_HAS_D ) then

       if ( PRC_HAS_W ) then
          data_WD = real(PRC_next(PRC_WD), RP)
       else
          data_WD = data_P
       end if
       if ( PRC_HAS_N ) then
          data_ND = real(PRC_next(PRC_ND), RP)
       else
          data_ND = data_P
       end if
       if ( PRC_HAS_E ) then
          data_ED = real(PRC_next(PRC_ED), RP)
       else
          data_ED = data_P
       end if
       if ( PRC_HAS_S ) then
          data_SD = real(PRC_next(PRC_SD), RP)
       else
          data_SD = data_P
       end if

       if ( PRC_HAS_N ) then
          if ( PRC_HAS_W ) then
             data_NWD = real(PRC_next(PRC_NWD), RP)
          else
             data_NWD = real(PRC_next(PRC_ND), RP)
          end if
          if ( PRC_HAS_E ) then
             data_NED = real(PRC_next(PRC_NED), RP)
          else
             data_NED = real(PRC_next(PRC_ND), RP)
          end if
       else
          if ( PRC_HAS_W ) then
             data_NWD = real(PRC_next(PRC_WD), RP)
          else
             data_NWD = data_P
          end if
          if ( PRC_HAS_E ) then
             data_NED = real(PRC_next(PRC_ED), RP)
          else
             data_NED = data_P
          end if
       end if
       if ( PRC_HAS_S ) then
          if ( PRC_HAS_W ) then
             data_SWD = real(PRC_next(PRC_SWD), RP)
          else
             data_SWD = real(PRC_next(PRC_SD), RP)
          end if
          if ( PRC_HAS_E ) then
             data_SED = real(PRC_next(PRC_SED), RP)
          else
             data_SED = real(PRC_next(PRC_SD), RP)
          end if
       else
          if ( PRC_HAS_W ) then
             data_SWD = real(PRC_next(PRC_WD), RP)
          else
             data_SWD = data_P
          end if
          if ( PRC_HAS_E ) then
             data_SED = real(PRC_next(PRC_ED), RP)
          else
             data_SED = data_P
          end if
       end if

    else

       data_WD = data_W
       data_ND = data_N
       data_ED = data_E
       data_SD = data_S
       data_NWD = data_NW
       data_NED = data_NE
       data_SWD = data_SW
       data_SED = data_SE

    endif

    if( PRC_HAS_U ) then

       if ( PRC_HAS_W ) then
          data_WU = real(PRC_next(PRC_WU), RP)
       else
          data_WU = data_P
       end if
       if ( PRC_HAS_N ) then
          data_NU = real(PRC_next(PRC_NU), RP)
       else
          data_NU = data_P
       end if
       if ( PRC_HAS_E ) then
          data_EU = real(PRC_next(PRC_EU), RP)
       else
          data_EU = data_P
       end if
       if ( PRC_HAS_S ) then
          data_SU = real(PRC_next(PRC_SU), RP)
       else
          data_SU = data_P
       end if

       if ( PRC_HAS_N ) then
          if ( PRC_HAS_W ) then
             data_NWU = real(PRC_next(PRC_NWU), RP)
          else
             data_NWU = real(PRC_next(PRC_NU), RP)
          end if
          if ( PRC_HAS_E ) then
             data_NEU = real(PRC_next(PRC_NEU), RP)
          else
             data_NEU = real(PRC_next(PRC_NU), RP)
          end if
       else
          if ( PRC_HAS_W ) then
             data_NWU = real(PRC_next(PRC_WU), RP)
          else
             data_NWU = data_P
          end if
          if ( PRC_HAS_E ) then
             data_NEU = real(PRC_next(PRC_EU), RP)
          else
             data_NEU = data_P
          end if
       end if
       if ( PRC_HAS_S ) then
          if ( PRC_HAS_W ) then
             data_SWU = real(PRC_next(PRC_SWU), RP)
          else
             data_SWU = real(PRC_next(PRC_SU), RP)
          end if
          if ( PRC_HAS_E ) then
             data_SEU = real(PRC_next(PRC_SEU), RP)
          else
             data_SEU = real(PRC_next(PRC_SU), RP)
          end if
       else
          if ( PRC_HAS_W ) then
             data_SWU = real(PRC_next(PRC_WU), RP)
          else
             data_SWU = data_P
          end if
          if ( PRC_HAS_E ) then
             data_SEU = real(PRC_next(PRC_EU), RP)
          else
             data_SEU = data_P
          end if
       end if

    else

       data_WU = data_W
       data_NU = data_N
       data_EU = data_E
       data_SU = data_S
       data_NWU = data_NW
       data_NEU = data_NE
       data_SWU = data_SW
       data_SEU = data_SE

    endif

    gid = 1
    call test_vars_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, gid )

    call test_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, gid )

    IS2 = IHALO2 + 1
    IE2 = IA2 - IHALO2
    JS2 = JHALO2 + 1
    JE2 = JA2 - JHALO2
    KS2 = KHALO2 + 1
    KE2 = KA2 - KHALO2

    call COMM_regist( KA2, IA2, JA2, IHALO2, JHALO2, gid, KHALO = KHALO2, &
       COMM_world_in = PRC_LOCAL_COMM_WORLD, PRC_next_in = PRC_next )

    call test_vars_3D( KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, gid )

    call test_vars8_3D( KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, gid )

  end subroutine test_comm_run

  subroutine test_gconv_run
    use scale_atmos_grid_cartesC_index
    use scale_prc, only: &
       PRC_LOCAL_COMM_WORLD, &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_NUM_Z, &
       PRC_NUM_XL, &
       PRC_NUM_YL, &
       PRC_next, &
       PRC_W, &
       PRC_N, &
       PRC_E, &
       PRC_S, &
       PRC_NW, &
       PRC_NE, &
       PRC_SW, &
       PRC_SE, &
       PRC_D,    &
       PRC_WD,   &
       PRC_ND,   &
       PRC_ED,   &
       PRC_SD,   &
       PRC_NWD,  &
       PRC_NED,  &
       PRC_SWD,  &
       PRC_SED,  &
       PRC_U,    &
       PRC_WU,   &
       PRC_NU,   &
       PRC_EU,   &
       PRC_SU,   &
       PRC_NWU,  &
       PRC_NEU,  &
       PRC_SWU,  &
       PRC_SEU,  &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_D, &
       PRC_HAS_U
    implicit none

    integer :: KA2, IA2, IHALO2, JA2, JHALO2, KHALO2
    integer :: IS2, IE2, JS2, JE2, KS2, KE2
    integer :: KA3, KS3, KE3, IA3, IS3, IE3, JA3, JS3, JE3

    !===========================================================================

    IHALO2 = 2
    JHALO2 = 2
    KHALO2 = 2

    KA2 = 2 + KHALO2 * 2
    KS2 = KHALO2 + 1
    KE2 = KA2 - KHALO2

    IA2 = PRC_NUM_XL * 2 + 2 * IHALO2
    JA2 = PRC_NUM_YL * 2 + 2 * JHALO2
    IS2 = IHALO2 + 1
    IE2 = IA2 - IHALO2
    JS2 = JHALO2 + 1
    JE2 = JA2 - JHALO2

    KA3 = 2*PRC_NUM_Z + KHALO2 * 2
    KS3 = KHALO2 + 1
    KE3 = KA3 - KHALO2

    IA3 = 2 + IHALO2 * 2
    JA3 = 2 + JHALO2 * 2
    IS3 = IHALO2 + 1
    IE3 = IA3 - IHALO2
    JS3 = JHALO2 + 1
    JE3 = JA3 - JHALO2

    call test_gconv( KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
       KA3, KS3, KE3, IA3, IS3, IE3, JA3, JS3, JE3 )

 end subroutine test_gconv_run
  !=============================================================================

 subroutine test_gconv( KA, KS, KE, IA, IS, IE, JA, JS, JE, &
    KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2 )
    use mpi
    use scale_prc, only: &
       PRC_myrank
    use scale_prc_cartesC, only: &
       PRC_2Drank, &
       PRC_LOCAL_COMM_Z, &
       PRC_NUM_Z, &
       PRC_NUM_XL, &
       PRC_NUM_YL, &
       PRC_HAS_W, &
       PRC_HAS_N, &
       PRC_HAS_E, &
       PRC_HAS_S, &
       PRC_HAS_W_2Dtopology, &
       PRC_HAS_N_2Dtopology, &
       PRC_HAS_E_2Dtopology, &
       PRC_HAS_S_2Dtopology
    use scale_comm_cartesC, only: &
       COMM_datatype
    use dc_test, only: &
         AssertEqual
    use scale_atmos_grid_cartesC_gconv

    implicit none
    integer, intent(in) :: KA, KS, KE, IA, IS, IE, JA, JS, JE
    integer, intent(in) :: KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2
    real(RP) :: data(KA,IA,JA)
    real(RP) :: data2(KA2,IA2,JA2)
    real(RP) :: check(KA2,IA2,JA2)
    real(RP) :: check2(KA,IA,JA)
    real(RP) :: pack1(KA*IA*JA)
    real(RP) :: pack2(KA*IA*JA)
    integer:: cntf_ij(0:PRC_NUM_Z-1)
    integer:: dspf_ij(0:PRC_NUM_Z-1)
    integer:: cntb_ij(0:PRC_NUM_Z-1)
    integer:: dspb_ij(0:PRC_NUM_Z-1)
    logical :: COMM_z_boundary = .false.
    integer :: k, i, j, p, p1, p2, ierr

    write(*,*) "Test gconv: from 3D to 2D"

    data(:,:,:)  = PRC_2Drank(PRC_myrank,3)
    data2(:,:,:) = 0
    p = 0
    check = 0
    do k = KS2, KE2, KE-KS+1
       do j = k, k+KE-KS
          check(j,IS2:IE2,JS2:JE2) = p
       enddo
       p = p + 1
    enddo

    call gconv_3Dto2Dtopology_pack( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
       PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
       PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
       COMM_z_boundary, &
       data, pack1(:) )

    if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N  .AND. (.NOT. COMM_z_boundary) ) then

       call MPI_Alltoall(pack1(:), (KE-KS+1) * (IE2-IS2+1) * (JE2-JS2+1), COMM_datatype, &
          pack2(:), (KE-KS+1) * (IE2-IS2+1) * (JE2-JS2+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)

      else

         call gconv_alltoallv_setup( &
            KA, KS, KE, IA, IS, IE, JA, JS, JE, &
            KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
            PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
            PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
            PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
            COMM_z_boundary, &
            cntf_ij(:), dspf_ij(:), cntb_ij(:), dspb_ij(:) )

         call MPI_Alltoallv(pack1(:), cntf_ij(:), dspf_ij(:), COMM_datatype, &
            pack2(:), cntb_ij(:), dspb_ij(:), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)

      endif

      call gconv_3Dto2Dtopology_unpack( &
         KA, KS, KE, IA, IS, IE, JA, JS, JE, &
         KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
         PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
         PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
         COMM_z_boundary, &
         pack2, data2 )

    call AssertEqual("grid conversion from 3D to 2D", check(KS2:KE2,IS2:IE2,JS2:JE2), data2(KS2:KE2,IS2:IE2,JS2:JE2) )

    write(*,*) "Test gconv: from 2D to 3D"

    data2(:,:,:) = PRC_2Drank(PRC_myrank,3)
    data(:,:,:)  = 0
    p = 0
    check2 = 0
    do j = JS, JE, JE2-JS2+1
       do i = IS, IE, IE2-IS2+1
          do p2 = j,j+JE2-JS2
             do p1 = i,i+IE2-IS2
                check2(KS:KE,p1,p2) = p
             enddo
          enddo
          p = p + 1
       enddo
    enddo

    call gconv_2Dto3Dtopology_pack( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
       PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
       PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
       COMM_z_boundary, &
       data2, pack1 )

    if( PRC_HAS_W .AND. PRC_HAS_E .AND. PRC_HAS_S .AND. PRC_HAS_N .AND. ( .NOT. COMM_z_boundary ) ) then

       call MPI_Alltoall(pack1(:), (KE-KS+1) * (IE2-IS2+1) * (JE2-JS2+1), COMM_datatype, &
          pack2(:), (KE-KS+1) * (IE2-IS2+1) * (JE2-JS2+1), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)

    else

       call gconv_alltoallv_setup( &
          KA, KS, KE, IA, IS, IE, JA, JS, JE, &
          KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
          PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
          PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
          PRC_HAS_W_2Dtopology, PRC_HAS_N_2Dtopology, PRC_HAS_E_2Dtopology, PRC_HAS_S_2Dtopology, &
          COMM_z_boundary, &
          cntf_ij(:), dspf_ij(:), cntb_ij(:), dspb_ij(:) )

       call MPI_Alltoallv(pack1(:), cntb_ij(:), dspb_ij(:), COMM_datatype, &
          pack2(:), cntf_ij(:), dspf_ij(:), COMM_datatype, PRC_LOCAL_COMM_Z, ierr)

      endif

    call gconv_2Dto3Dtopology_unpack( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       KA2, KS2, KE2, IA2, IS2, IE2, JA2, JS2, JE2, &
       PRC_LOCAL_COMM_Z, PRC_NUM_XL, PRC_NUM_YL, &
       PRC_HAS_W, PRC_HAS_N, PRC_HAS_E, PRC_HAS_S, &
       COMM_z_boundary, &
       pack2(:), data )

    call AssertEqual("grid conversion from 2D to 3D", check2(KS:KE,IS:IE,JS:JE), data(KS:KE,IS:IE,JS:JE) )

 end subroutine test_gconv

  subroutine test_vars( KA, IA, IS, IE, JA, JS, JE, gid )
    use scale_prc, only: &
         PRC_myrank
    use scale_comm_cartesC, only: &
         COMM_vars_init, &
         COMM_vars, &
         COMM_wait
    implicit none
    integer, intent(in) :: KA, IA, IS, IE, JA, JS, JE
    integer, intent(in), optional :: gid

    real(RP) :: data(KA,IA,JA)
    integer :: vid

    write(*,*) "Test vars: 2D topology"

    ! MPI
    data(:,:,:) = data_P
    call COMM_vars( data, 1, gid=gid )
    call COMM_wait( data, 1, .false., gid=gid )
    call check_vars( KA, IA, IS, IE, JA, JS, JE, data )

    ! MPI PC
    data(:,:,:) = data_P
    vid = 1
    call COMM_vars_init( 'testdata', data, vid, gid=gid )
    call COMM_vars( data, vid, gid=gid )
    call COMM_wait( data, vid, .false., gid=gid )
    call check_vars( KA, IA, IS, IE, JA, JS, JE, data )

  end subroutine test_vars

  subroutine test_vars8( KA, IA, IS, IE, JA, JS, JE, gid )
    use scale_prc, only: &
         PRC_myrank
    use scale_comm_cartesC, only: &
         COMM_vars8_init, &
         COMM_vars8, &
         COMM_wait
    implicit none
    integer, intent(in) :: KA, IA, IS, IE, JA, JS, JE
    integer, intent(in) :: gid

    integer, parameter :: nmax = 2
!    integer, parameter :: nmax = 5
    real(RP) :: data(KA,IA,JA,nmax)
    integer :: vid(nmax)
    integer :: n

    character(len=18) :: title

    write(*,*) "Test vars8: 2D topology"

    write(title(8:18),'(a3,i2.2,a5,i1)') " @ ", PRC_myrank, " gid=", gid

    ! MPI
    data(:,:,:,:) = data_P
    do n = 1, nmax
       write(title(1:7),'(a5,i2.2)') "MPI1-", n
       call COMM_vars8( data(:,:,:,n), 1, gid=gid )
       call COMM_wait ( data(:,:,:,n), 1, .false., gid=gid )
       call check_vars8( KA, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    data(:,:,:,:) = data_P
    do n = 1, nmax
       call COMM_vars8( data(:,:,:,n), n, gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a5,i2.2)') "MPI2-", n
       call COMM_wait ( data(:,:,:,n), n, .false., gid=gid )
       call check_vars8( KA, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    ! MPI PC
    data(:,:,:,:) = data_P
    vid(:) = 1
    do n = 1, nmax
       call COMM_vars8_init( 'PC1-testdata', data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a4,i2.2,a1)') "PC1-",n," "
       call COMM_vars8( data(:,:,:,n), vid(n), gid=gid )
       call COMM_wait ( data(:,:,:,n), vid(n), .false., gid=gid )
       call check_vars8( KA, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    data(:,:,:,:) = data_P
    do n = 1, nmax
       vid(n) = n
       call COMM_vars8_init( 'PC2-testdata', data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       call COMM_vars8( data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a4,i02,a1)') "PC2-",n," "
       call COMM_wait ( data(:,:,:,n), vid(n), .false., gid=gid )
       call check_vars8( KA, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

  end subroutine test_vars8

  subroutine check_vars( &
       KA, IA, IS, IE, JA, JS, JE, &
       data )
    use dc_test, only: &
         AssertEqual
    implicit none
    integer, intent(in) :: KA, IA, IS, IE, JA, JS, JE
    real(RP), intent(in) :: data(KA,IA,JA)

    real(RP) :: expect(KA,IA,JA)

    integer :: i, j, k

    ! North
    do j = JE+1, JA
    do i = IS, IE
       expect(:,i,j) = data_N
    end do
    end do
    call AssertEqual("North", expect(:,IS:IE,JE+1:JA), data(:,IS:IE,JE+1:JA))

    ! South
    do j = 1, JS-1
    do i = IS, IE
       expect(:,i,j) = data_S
    end do
    end do
    call AssertEqual("South", expect(:,IS:IE,1:JS-1), data(:,IS:IE,1:JS-1))

    ! East
    do j = JS, JE
    do i = IE+1, IA
       expect(:,i,j) = data_E
    end do
    end do
    call AssertEqual("East", expect(:,IE+1:IA,JS:JE), data(:,IE+1:IA,JS:JE))

    ! West
    do j = JS, JE
    do i = 1, IS-1
       expect(:,i,j) = data_W
    end do
    end do
    call AssertEqual("West", expect(:,1:IS-1,JS:JE), data(:,1:IS-1,JS:JE))

  end subroutine check_vars

  subroutine check_vars8( &
       KA, IA, IS, IE, JA, JS, JE, &
       data, title )
    use dc_test, only: &
         AssertEqual
    implicit none
    integer, intent(in) :: KA, IA, IS, IE, JA, JS, JE
    real(RP), intent(in) :: data(KA,IA,JA)
    character(len=*), intent(in) :: title

    real(RP) :: expect(KA,IA,JA)

    integer :: i, j

    do j = JS, JE
    do i = IS, IE
       expect(:,i,j) = data_P
    end do
    end do

    ! North
    do j = JE+1, JA
    do i = IS, IE
       expect(:,i,j) = data_N
    end do
    end do

    ! South
    do j = 1, JS-1
    do i = IS, IE
       expect(:,i,j) = data_S
    end do
    end do

    ! East
    do j = JS, JE
    do i = IE+1, IA
       expect(:,i,j) = data_E
    end do
    end do

    ! West
    do j = JS, JE
    do i = 1, IS-1
       expect(:,i,j) = data_W
    end do
    end do

    ! North-East
    do j = JE+1, JA
    do i = IE+1, IA
       expect(:,i,j) = data_NE
    end do
    end do

    ! North-West
    do j = JE+1, JA
    do i = 1, IS-1
       expect(:,i,j) = data_NW
    end do
    end do

    ! South-East
    do j = 1, JS-1
    do i = IE+1, IA
       expect(:,i,j) = data_SE
    end do
    end do

    ! South-West
    do j = 1, JS-1
    do i = 1, IS-1
       expect(:,i,j) = data_SW
    end do
    end do

    call AssertEqual(title, expect, data)

  end subroutine check_vars8

  subroutine test_vars_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, gid )
    use scale_prc, only: &
         PRC_myrank
    use scale_comm_cartesC, only: &
         COMM_vars_init, &
         COMM_vars, &
         COMM_wait
    implicit none
    integer, intent(in) :: KA, KS, KE, IA, IS, IE, JA, JS, JE
    integer, intent(in), optional :: gid

    real(RP) :: data(KA,IA,JA)
    integer :: vid

    write(*,*) "Test vars: 3D topology"


    ! MPI
    data(:,:,:) = data_P
    call COMM_vars( data, 1, gid=gid )
    call COMM_wait( data, 1, .false., gid=gid )
    call check_vars_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data )

    ! MPI PC
    data(:,:,:) = data_P
    vid = 1
    call COMM_vars_init( 'testdata', data, vid, gid=gid )
    call COMM_vars( data, vid, gid=gid )
    call COMM_wait( data, vid, .false., gid=gid )
    call check_vars_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data )

 end subroutine test_vars_3D

  subroutine test_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, gid )
    use scale_prc, only: &
         PRC_myrank
    use scale_comm_cartesC, only: &
         COMM_vars8_init, &
         COMM_vars8, &
         COMM_wait
    implicit none
    integer, intent(in) :: KA, KS, KE, IA, IS, IE, JA, JS, JE
    integer, intent(in) :: gid

    integer, parameter :: nmax = 2
!    integer, parameter :: nmax = 5
    real(RP) :: data(KA,IA,JA,nmax)
    integer :: vid(nmax)
    integer :: n

    character(len=18) :: title

    write(*,*) "Test vars8:_3D topology"

    write(title(8:18),'(a3,i2.2,a5,i1)') " @ ", PRC_myrank, " gid=", gid

    ! MPI
    data(:,:,:,:) = data_P
    do n = 1, nmax
       write(title(1:7),'(a5,i2.2)') "MPI1-", n
       call COMM_vars8( data(:,:,:,n), 1, gid=gid )
       call COMM_wait ( data(:,:,:,n), 1, .false., gid=gid )
       call check_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    data(:,:,:,:) = data_P
    do n = 1, nmax
       call COMM_vars8( data(:,:,:,n), n, gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a5,i2.2)') "MPI2-", n
       call COMM_wait ( data(:,:,:,n), n, .false., gid=gid )
       call check_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    ! MPI PC
    data(:,:,:,:) = data_P
    vid(:) = 1
    do n = 1, nmax
       call COMM_vars8_init( 'PC1-testdata', data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a4,i2.2,a1)') "PC1-",n," "
       call COMM_vars8( data(:,:,:,n), vid(n), gid=gid )
       call COMM_wait ( data(:,:,:,n), vid(n), .false., gid=gid )
       call check_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

    data(:,:,:,:) = data_P
    do n = 1, nmax
       vid(n) = n
       call COMM_vars8_init( 'PC2-testdata', data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       call COMM_vars8( data(:,:,:,n), vid(n), gid=gid )
    end do
    do n = 1, nmax
       write(title(1:7),'(a4,i02,a1)') "PC2-",n," "
       call COMM_wait ( data(:,:,:,n), vid(n), .false., gid=gid )
       call check_vars8_3D( KA, KS, KE, IA, IS, IE, JA, JS, JE, data(:,:,:,n), title )
    end do

  end subroutine test_vars8_3D

  subroutine check_vars_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       data )
    use dc_test, only: &
         AssertEqual
    implicit none
    integer, intent(in) :: KA, KS, KE, IA, IS, IE, JA, JS, JE
    real(RP), intent(in) :: data(KA,IA,JA)

    real(RP) :: expect(KA,IA,JA)

    integer :: i, j, k

    ! North
    do j = JE+1, JA
       do i = IS, IE
          do k = KS, KE
             expect(k,i,j) = data_N
          enddo
       end do
    end do
    call AssertEqual("North", expect(KS:KE,IS:IE,JE+1:JA), data(KS:KE,IS:IE,JE+1:JA))

    ! South
    do j = 1, JS-1
       do i = IS, IE
          do k = KS, KE
             expect(k,i,j) = data_S
          enddo
       end do
    end do
    call AssertEqual("South", expect(KS:KE,IS:IE,1:JS-1), data(KS:KE,IS:IE,1:JS-1))

    ! East
    do j = JS, JE
       do i = IE+1, IA
          do k = KS, KE
             expect(k,i,j) = data_E
          enddo
       end do
    end do
    call AssertEqual("East", expect(KS:KE,IE+1:IA,JS:JE), data(KS:KE,IE+1:IA,JS:JE))

    ! West
    do j = JS, JE
       do i = 1, IS-1
          do k = KS, KE
             expect(k,i,j) = data_W
          enddo
       end do
    end do
    call AssertEqual("West", expect(KS:KE,1:IS-1,JS:JE), data(KS:KE,1:IS-1,JS:JE))

    ! Down
    do j = JS, JE
       do i = IS, IE
          do k = 1, KS-1
             expect(k,i,j) = data_D
          enddo
       end do
    end do
    call AssertEqual("Down", expect(1:KS-1,IS:IE,JS:JE), data(1:KS-1,IS:IE,JS:JE))

    ! Up
    do j = JS, JE
       do i = IS, IE
          do k = KE+1, KA
             expect(k,i,j) = data_U
          enddo
       end do
    end do
    call AssertEqual("Up", expect(KE+1:KA,IS:IE,JS:JE), data(KE+1:KA,IS:IE,JS:JE))

  end subroutine check_vars_3D

  subroutine check_vars8_3D( &
       KA, KS, KE, IA, IS, IE, JA, JS, JE, &
       data, title )
    use dc_test, only: &
         AssertEqual
    implicit none
    integer, intent(in) :: KA, KS, KE, IA, IS, IE, JA, JS, JE
    real(RP), intent(in) :: data(KA,IA,JA)
    character(len=*), intent(in) :: title
    real(RP) :: expect(KA,IA,JA)

    integer :: i, j, k

    do j = JS, JE
       do i = IS, IE
          do k = KS, KE
             expect(k,i,j) = data_P
          end do
       end do
    enddo

    ! North
    do j = JE+1, JA
       do i = IS, IE
          do k = KS, KE
             expect(k,i,j) = data_N
          enddo
       end do
    end do

    ! South
    do j = 1, JS-1
       do i = IS, IE
          do k = KS, KE
             expect(k,i,j) = data_S
          enddo
       end do
    end do

    ! East
    do j = JS, JE
       do i = IE+1, IA
          do k = KS, KE
             expect(k,i,j) = data_E
          enddo
       end do
    end do

    ! West
    do j = JS, JE
       do i = 1, IS-1
          do k = KS, KE
             expect(k,i,j) = data_W
          enddo
       end do
    end do

    ! North-East
    do j = JE+1, JA
       do i = IE+1, IA
          do k = KS, KE
             expect(k,i,j) = data_NE
          end do
       end do
    enddo
    !call AssertEqual("North East", expect(KS:KE,IE+1:IA,JE+1:JA), data(KS:KE,IE+1:IA,JE+1:JA))

    ! North-West
    do j = JE+1, JA
       do i = 1, IS-1
          do k = KS, KE
             expect(k,i,j) = data_NW
          end do
       end do
    enddo
    !call AssertEqual("North West", expect(KS:KE,1:IS-1,JE+1:JA), data(KS:KE,1:IS-1,JE+1:JA))

    ! South-East
    do j = 1, JS-1
       do i = IE+1, IA
          do k = KS, KE
             expect(k,i,j) = data_SE
          enddo
       end do
    end do
    !call AssertEqual("South East", expect(KS:KE,IE+1:IA,1:JS-1), data(KS:KE,IE+1:IA,1:JS-1))

    ! South-West
    do j = 1, JS-1
       do i = 1, IS-1
          do k = KS, KE
             expect(k,i,j) = data_SW
          enddo
       end do
    end do
    !call AssertEqual("South West", expect(KS:KE,1:IS-1,1:JS-1), data(KS:KE,1:IS-1,1:JS-1))

    ! Down
    do j = JS, JE
       do i = IS, IE
          do k = 1, KS-1
             expect(k,i,j) = data_D
          enddo
       end do
    end do

    ! Up
    do j = JS, JE
       do i = IS, IE
          do k = KE+1, KA
             expect(k,i,j) = data_U
          enddo
       end do
    end do

    ! North Down
    do j = JE+1, JA
       do i = IS, IE
          do k = 1, KS-1
             expect(k,i,j) = data_ND
          enddo
       end do
    end do
    !call AssertEqual("North Down", expect(1:KS-1,IS:IE,JE+1:JA), data(1:KS-1,IS:IE,JE+1:JA))

    ! South Down
    do j = 1, JS-1
       do i = IS, IE
          do k = 1, KS-1
             expect(k,i,j) = data_SD
          enddo
       end do
    end do
    !call AssertEqual("South Down", expect(1:KS-1,IS:IE,1:JS-1), data(1:KS-1,IS:IE,1:JS-1))

    ! East Down
    do j = JS, JE
       do i = IE+1, IA
          do k = 1, KS-1
             expect(k,i,j) = data_ED
          enddo
       end do
    end do
    !call AssertEqual("East Down", expect(1:KS-1,IE+1:IA,JS:JE), data(1:KS-1,IE+1:IA,JS:JE))

    ! West Down
    do j = JS, JE
       do i = 1, IS-1
          do k = 1, KS-1
             expect(k,i,j) = data_WD
          enddo
       end do
    end do
    !call AssertEqual("West Down", expect(1:KS-1,1:IS-1,JS:JE), data(1:KS-1,1:IS-1,JS:JE))

    ! North Up
    do j = JE+1, JA
       do i = IS, IE
          do k = KE+1, KA
             expect(k,i,j) = data_NU
          enddo
       end do
    end do
    !call AssertEqual("North Up", expect(KE+1:KA,IS:IE,JE+1:JA), data(KE+1:KA,IS:IE,JE+1:JA))

    ! South Up
    do j = 1, JS-1
       do i = IS, IE
          do k = KE+1, KA
             expect(k,i,j) = data_SU
          enddo
       end do
    end do
    !call AssertEqual("South Up", expect(KE+1:KA,IS:IE,1:JS-1), data(KE+1:KA,IS:IE,1:JS-1))

    ! East Up
    do j = JS, JE
       do i = IE+1, IA
          do k = KE+1, KA
             expect(k,i,j) = data_EU
          enddo
       end do
    end do
    !call AssertEqual("East Up", expect(KE+1:KA,IE+1:IA,JS:JE), data(KE+1:KA,IE+1:IA,JS:JE))

    ! West Up
    do j = JS, JE
       do i = 1, IS-1
          do k = KE+1, KA
             expect(k,i,j) = data_WU
          enddo
       end do
    end do
    !call AssertEqual("West Up", expect(KE+1:KA,1:IS-1,JS:JE), data(KE+1:KA,1:IS-1,JS:JE))

    ! North-East Down
    do j = JE+1, JA
       do i = IE+1, IA
          do k = 1, KS-1
             expect(k,i,j) = data_NED
          end do
       end do
    enddo
    !call AssertEqual("North East Down", expect(1:KS-1,IE+1:IA,JE+1:JA), data(1:KS-1,IE+1:IA,JE+1:JA))

    ! North-West Down
    do j = JE+1, JA
       do i = 1, IS-1
          do k = 1, KS-1
             expect(k,i,j) = data_NWD
          end do
       end do
    enddo
    !call AssertEqual("North West Down", expect(1:KS-1,1:IS-1,JE+1:JA), data(1:KS-1,1:IS-1,JE+1:JA))

    ! South-East Down
    do j = 1, JS-1
       do i = IE+1, IA
          do k = 1, KS-1
             expect(k,i,j) = data_SED
          enddo
       end do
    end do
    !call AssertEqual("South East Down", expect(1:KS-1,IE+1:IA,1:JS-1), data(1:KS-1,IE+1:IA,1:JS-1))

    ! South-West Down
    do j = 1, JS-1
       do i = 1, IS-1
          do k = 1, KS-1
             expect(k,i,j) = data_SWD
          enddo
       end do
    end do
    !call AssertEqual("South West Down", expect(1:KS-1,1:IS-1,1:JS-1), data(1:KS-1,1:IS-1,1:JS-1))

    ! North-East Up
    do j = JE+1, JA
       do i = IE+1, IA
          do k = KE+1, KA
             expect(k,i,j) = data_NEU
          end do
       end do
    enddo
    !call AssertEqual("North East Up", expect(KE+1:KA,IE+1:IA,JE+1:JA), data(KE+1:KA,IE+1:IA,JE+1:JA))

    ! North-West Up
    do j = JE+1, JA
       do i = 1, IS-1
          do k = KE+1, KA
             expect(k,i,j) = data_NWU
          end do
       end do
    enddo
    !call AssertEqual("North West Up", expect(KE+1:KA,1:IS-1,JE+1:JA), data(KE+1:KA,1:IS-1,JE+1:JA))

    ! South-East Up
    do j = 1, JS-1
       do i = IE+1, IA
          do k = KE+1, KA
             expect(k,i,j) = data_SEU
          enddo
       end do
    end do
    !call AssertEqual("South East Up", expect(KE+1:KA,IE+1:IA,1:JS-1), data(KE+1:KA,IE+1:IA,1:JS-1))

    ! South-West Up
    do j = 1, JS-1
       do i = 1, IS-1
          do k = KE+1, KA
             expect(k,i,j) = data_SWU
          enddo
       end do
    end do
    !call AssertEqual("South West Up", expect(KE+1:KA,1:IS-1,1:JS-1), data(KE+1:KA,1:IS-1,1:JS-1))

    call AssertEqual(title, expect, data)

  end subroutine check_vars8_3D

end module test_comm




