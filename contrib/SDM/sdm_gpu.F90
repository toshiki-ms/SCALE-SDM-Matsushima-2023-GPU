!-------------------------------------------------------------------------------
!> module SDM GPU
!!
!! @par Description
!!          Interface to the CUDA C++ implementation of the super-droplet method
!!          (gpu/sdm_gpu.cu; design in gpu/DESIGN.md). Grid fields are passed as device
!!          addresses (OpenACC host_data use_device) unless noted.
!!
!-------------------------------------------------------------------------------
module m_sdm_gpu
  use iso_c_binding, only: c_int, c_int8_t, c_float, c_double, c_int64_t, c_intptr_t, c_ptr
  implicit none
  private

  public :: sdm_gpu_init
  public :: sdm_gpu_finalize
  public :: sdm_gpu_set_grid
  public :: sdm_gpu_set_stream
  public :: sdm_gpu_set_buffer
  public :: sdm_gpu_load_blocks
  public :: sdm_gpu_motion
  public :: sdm_gpu_compare_positions
  public :: sdm_gpu_condensation
  public :: sdm_gpu_hydrometeors
  public :: sdm_gpu_numbers
  public :: sdm_gpu_compare_condensation
  public :: sdm_gpu_coalescence_setup
  public :: sdm_gpu_coalescence
  public :: sdm_gpu_coalescence_stats
  public :: sdm_gpu_get_rhow
  public :: sdm_gpu_boundary
  public :: sdm_gpu_store_blocks
  public :: sdm_gpu_load_tracking
  public :: sdm_gpu_store_tracking
  public :: sdm_gpu_history_stage, sdm_gpu_history_wait, sdm_gpu_history_buffers, sdm_gpu_history_release
  public :: sdm_gpu_mkinit

  interface

     !> Allocate the device arrays for the SDM grid (Fortran index ranges) and SD capacity
     subroutine sdm_gpu_init( KA, KS, KE, IA, IS, IE, JA, JS, JE, capacity, fit, check ) &
          bind(C, name='sdm_gpu_init')
       import :: c_int
       integer(c_int), value :: KA, KS, KE, IA, IS, IE, JA, JS, JE
       integer(c_int), value :: capacity  !< SD slots of the CPU arrays
       integer(c_int), value :: fit       !< 1: no neighbouring process; the device arrays hold the loaded SDs only
       integer(c_int), value :: check  !< 1: keep the source of every SD for the comparisons with the CPU
     end subroutine sdm_gpu_init

     subroutine sdm_gpu_finalize() bind(C, name='sdm_gpu_finalize')
     end subroutine sdm_gpu_finalize

     !> Inverse cell volume and inverse column area (host or device arrays)
     subroutine sdm_gpu_set_grid( ivolume, iarea ) bind(C, name='sdm_gpu_set_grid')
       import :: c_double
       real(c_double), intent(in) :: ivolume(*), iarea(*)
     end subroutine sdm_gpu_set_grid

     !> Stream of the OpenACC queue: all device work of SDM is queued on it, without waiting
     subroutine sdm_gpu_set_stream( stream ) bind(C, name='sdm_gpu_set_stream')
       import :: c_intptr_t
       integer(c_intptr_t), value :: stream
     end subroutine sdm_gpu_set_stream

     !> Free slots of the device blocks per cell of every level (the buffer of the CPU blocks: sdm_extbuf % of the
     !> SDs of the whole height, proportional to the air density); before the first sdm_gpu_load_blocks
     subroutine sdm_gpu_set_buffer( buf, KA ) bind(C, name='sdm_gpu_set_buffer')
       import :: c_int, c_double
       integer(c_int), value :: KA
       real(c_double), intent(in) :: buf(KA)
     end subroutine sdm_gpu_set_buffer

     !> Copy the SDs from the CPU block layout to the device (host arrays)
     subroutine sdm_gpu_load_blocks( nb, sst, sen2, ksba, isba, jsba, nzb, nxb, nyb, &
          sdrk, sdri, sdrj, sdn, sdr, sdasl ) bind(C, name='sdm_gpu_load_blocks')
       import :: c_int, c_float, c_int64_t
       integer(c_int),     value      :: nb
       integer(c_int),     intent(in) :: sst(*), sen2(*)
       integer(c_int),     intent(in) :: ksba(*), isba(*), jsba(*)
       integer(c_int),     value      :: nzb, nxb, nyb
       real(c_float),      intent(in) :: sdrk(*), sdri(*), sdrj(*)
       integer(c_int64_t), intent(in) :: sdn(*)
       real(c_float),      intent(in) :: sdr(*), sdasl(*)
     end subroutine sdm_gpu_load_blocks

     !> Tracking numbers (SDM_FLAG_tracking) of the SDs of the last sdm_gpu_load_blocks (CPU block layout)
     subroutine sdm_gpu_load_tracking( id, irank, prank ) bind(C, name='sdm_gpu_load_tracking')
       import :: c_int
       integer(c_int), intent(in) :: id(*), irank(*), prank(*)
     end subroutine sdm_gpu_load_tracking

     !> Tracking numbers written to the slots of the last sdm_gpu_store_blocks
     subroutine sdm_gpu_store_tracking( id, irank, prank ) bind(C, name='sdm_gpu_store_tracking')
       import :: c_int
       integer(c_int), intent(inout) :: id(*), irank(*), prank(*)
     end subroutine sdm_gpu_store_tracking

     !> Motion of the SDs on the device for one microphysics step
     subroutine sdm_gpu_motion( velz, velx, vely, velz_dx, velz_dy, velx_dy, velx_dz, &
          vely_dx, vely_dz, dens, temp, pres, dt, dz, dx, dy, do_precipitation, wrap_x, wrap_y ) &
          bind(C, name='sdm_gpu_motion')
       import :: c_int, c_double
       real(c_double), intent(in) :: velz(*), velx(*), vely(*)
       real(c_double), intent(in) :: velz_dx(*), velz_dy(*)
       real(c_double), intent(in) :: velx_dy(*), velx_dz(*)
       real(c_double), intent(in) :: vely_dx(*), vely_dz(*)
       real(c_double), intent(in) :: dens(*), temp(*), pres(*)
       real(c_double), value      :: dt, dz, dx, dy
       integer(c_int), value      :: do_precipitation
       integer(c_int), value      :: wrap_x, wrap_y  !< 1: this process is its own neighbour in x (y)
     end subroutine sdm_gpu_motion

     !> Compare the device positions with the CPU positions (block layout, host arrays)
     subroutine sdm_gpu_compare_positions( sdrk, sdri, sdrj, ncompared, ndiffer, maxdiff ) &
          bind(C, name='sdm_gpu_compare_positions')
       import :: c_int, c_float, c_int64_t
       real(c_float),      intent(in)  :: sdrk(*), sdri(*), sdrj(*)
       integer(c_int),     intent(out) :: ncompared, ndiffer
       integer(c_int64_t), intent(out) :: maxdiff
     end subroutine sdm_gpu_compare_positions

     !> Condensation / evaporation on the device for one microphysics step; ventilation 1: ventilation factor of
     !> the super-droplets
     subroutine sdm_gpu_condensation( ss, eq_a, dtivfdk, aslion, aslmw, one_pi, rho_water, ventilation ) &
          bind(C, name='sdm_gpu_condensation')
       import :: c_float, c_double, c_int
       real(c_float),  intent(in) :: ss(*), eq_a(*), dtivfdk(*)
       real(c_float),  value      :: aslion, aslmw
       real(c_double), value      :: one_pi, rho_water
       integer(c_int), value      :: ventilation
     end subroutine sdm_gpu_condensation

     !> Mass ratios of haze, cloud and rain droplets (history) into q(:,:,:,1:3); device arrays
     subroutine sdm_gpu_hydrometeors( dens, temp, rqc2qr, aslion, aslmw, one_pi, rho_water, q ) &
          bind(C, name='sdm_gpu_hydrometeors')
       import :: c_float, c_double
       real(c_double), intent(in) :: dens(*), temp(*)
       real(c_float),  value      :: rqc2qr, aslion, aslmw
       real(c_double), value      :: one_pi, rho_water
       real(c_double)             :: q(*)
     end subroutine sdm_gpu_hydrometeors

     !> Number densities of haze, cloud and rain droplets and of the SDs (history) into
     !> q(:,:,:,1:4) = NH, NC, NR, SND; device arrays
     subroutine sdm_gpu_numbers( dens, temp, rqc2qr, aslion, aslmw, q ) bind(C, name='sdm_gpu_numbers')
       import :: c_float, c_double
       real(c_double), intent(in) :: dens(*), temp(*)
       real(c_float),  value      :: rqc2qr, aslion, aslmw
       real(c_double)             :: q(*)
     end subroutine sdm_gpu_numbers

     !> Compare the device radii and liquid water densities with the CPU results (host arrays)
     subroutine sdm_gpu_compare_condensation( sdr, rhow_old, rhow_new, ncompared, ndiffer, &
          max_rel_r, max_rel_rhow ) bind(C, name='sdm_gpu_compare_condensation')
       import :: c_int, c_float, c_double
       real(c_float),  intent(in)  :: sdr(*)
       real(c_double), intent(in)  :: rhow_old(*), rhow_new(*)
       integer(c_int), intent(out) :: ncompared, ndiffer
       real(c_float),  intent(out) :: max_rel_r
       real(c_double), intent(out) :: max_rel_rhow
     end subroutine sdm_gpu_compare_condensation

     !> Collision efficiency table (host array), Philox seed and MPI rank for the coalescence
     subroutine sdm_gpu_coalescence_setup( ecoll_t, seed, rank, first_step ) bind(C, name='sdm_gpu_coalescence_setup')
       import :: c_int, c_float, c_int64_t
       real(c_float),  intent(in) :: ecoll_t(*)
       integer(c_int), value      :: seed, rank
       integer(c_int64_t), value  :: first_step  ! counter of the first coalescence step of this run
     end subroutine sdm_gpu_coalescence_setup

     !> Stochastic coalescence on the device for one microphysics step (substep = 1: substeps of
     !! SDM_coalescence_substep = "adaptive")
     subroutine sdm_gpu_coalescence( dens, temp, pres, dt, aslion, aslmw, all_cells, substep, with_totals, &
          n_before, n_after, m_before, m_after, events ) bind(C, name='sdm_gpu_coalescence')
       import :: c_int, c_float, c_double, c_int64_t
       real(c_double),     intent(in)  :: dens(*), temp(*), pres(*)
       real(c_double),     value       :: dt
       real(c_float),      value       :: aslion, aslmw
       integer(c_int),     value       :: all_cells, substep, with_totals
       real(c_double),     intent(out) :: n_before, n_after, m_before, m_after
       integer(c_int64_t), intent(out) :: events
     end subroutine sdm_gpu_coalescence

     !> Coalescence since the start of the run: pairs capped by the multiplicities, collisions lost by the cap,
     !! cells with substeps, substeps beyond the first, largest number of substeps of a cell
     subroutine sdm_gpu_coalescence_stats( stats ) bind(C, name='sdm_gpu_coalescence_stats')
       import :: c_double
       real(c_double), intent(out) :: stats(5)
     end subroutine sdm_gpu_coalescence_stats

     !> Liquid water density before and after the last condensation step (host or device arrays)
     subroutine sdm_gpu_get_rhow( rhow_old, rhow_new ) bind(C, name='sdm_gpu_get_rhow')
       import :: c_double
       real(c_double), intent(out) :: rhow_old(*), rhow_new(*)
     end subroutine sdm_gpu_get_rhow

     !> End of the step: lateral exchange, precipitation, removal and sort by cell
     subroutine sdm_gpu_boundary( comm, west, east, south, north, dt, one_pi, rho_water, &
          sflx_rain ) bind(C, name='sdm_gpu_boundary')
       import :: c_int, c_double
       integer(c_int), value       :: comm, west, east, south, north
       real(c_double), value       :: dt, one_pi, rho_water
       real(c_double), intent(out) :: sflx_rain(*)
     end subroutine sdm_gpu_boundary

     !> Write the device SDs back into the CPU block layout (host arrays)
     subroutine sdm_gpu_store_blocks( nb, nbz, nbx, nby, repack, sst, sen, ksba, isba, jsba, nzb, nxb, nyb, &
          sdrk, sdri, sdrj, sdn, sdr, sdasl, sen2, sdvnum ) bind(C, name='sdm_gpu_store_blocks')
       import :: c_int, c_float, c_int64_t
       integer(c_int),     value         :: nb, nbz, nbx, nby, repack
       integer(c_int),     intent(inout) :: sst(*), sen(*)
       integer(c_int),     intent(in)    :: ksba(*), isba(*), jsba(*)
       integer(c_int),     value         :: nzb, nxb, nyb
       real(c_float),      intent(inout) :: sdrk(*), sdri(*), sdrj(*), sdr(*), sdasl(*)
       integer(c_int64_t), intent(inout) :: sdn(*)
       integer(c_int),     intent(out)   :: sen2(*), sdvnum(*)
     end subroutine sdm_gpu_store_blocks

     !> The initial SDs made on the device straight into its layout (MP_sdm_gpu_mkinit): CPU block b has its first
     !> slot sst(b), nvalid(b) SDs and its first cell (ksba, isba, jsba); cdfb: the CDF of every block; vt: the
     !> Sobol direction numbers of dimensions 1..4, block b starts at point idx0 + (b-1) * advance; table = 1: the
     !> aerosol radius from the proposal distribution of tx, tcdf, tdist (nmesh points, searched in iters steps;
     !> alpha0 = 1: that of the aerosol, whose density is n0 / n12); aer: the aerosol terms; ss, eq_a: the
     !> coefficients of the equilibrium radius per cell. Returns the SDs with a
     !> multiplicity of every block (sdvnum), the range of the multiplicities and over = 1 when one overflows.
     subroutine sdm_gpu_mkinit( nb, sst, nvalid, ksba, isba, jsba, nzb, nxb, nyb, cdfb, use_dens, use_qmc, vt, &
          recipd, idx0, advance, table, nmesh, iters, tx, tcdf, tdist, alpha0, n12, aer, dens_ref, dens50,      &
          stochastic, check, do_cond, ss, eq_a, aslion, aslmw, asl_ff_fac, error, track, sdvnum, nmax, nmin,    &
          over ) bind(C, name='sdm_gpu_mkinit')
       import :: c_int, c_float, c_double, c_int64_t
       integer(c_int),     value       :: nb
       integer(c_int),     intent(in)  :: sst(*), nvalid(*), ksba(*), isba(*), jsba(*)
       integer(c_int),     value       :: nzb, nxb, nyb
       real(c_double),     intent(in)  :: cdfb(*)
       integer(c_int),     value       :: use_dens, use_qmc
       integer(c_int64_t), intent(in)  :: vt(*)
       real(c_double),     value       :: recipd
       integer(c_int64_t), value       :: idx0, advance
       integer(c_int),     value       :: table, nmesh, iters
       real(c_double),     intent(in)  :: tx(*), tcdf(*), tdist(*)
       integer(c_int),     value       :: alpha0
       real(c_double),     value       :: n12
       real(c_double),     intent(in)  :: aer(*), dens_ref(*)
       real(c_double),     value       :: dens50
       integer(c_int),     value       :: stochastic
       real(c_double),     value       :: check
       integer(c_int),     value       :: do_cond
       real(c_float),      intent(in)  :: ss(*), eq_a(*)
       real(c_float),      value       :: aslion, aslmw, asl_ff_fac, error
       integer(c_int),     value       :: track
       integer(c_int),     intent(out) :: sdvnum(*)
       real(c_double),     intent(out) :: nmax(*), nmin(*)
       integer(c_int),     intent(out) :: over
     end subroutine sdm_gpu_mkinit

     !> The SDs of the SD history (all = 0: the activated ones, all = 1: every live SD) in pinned host
     !> memory for the output worker, in the order of the CPU block layout; with track = 1 the tracking
     !> numbers, and the prank of every device SD becomes rank. temp: device address of the SDM-grid
     !> temperature; time: the time of the output; nsel: the SDs. The host waits only for nsel.
     function sdm_gpu_history_stage( temp, aslion, aslmw, all, nb, nbx, nby, ksba, isba, jsba, nzb, nxb, nyb, &
          track, rank, time, nsel ) result( stage ) bind(C, name='sdm_gpu_history_stage')
       import :: c_int, c_float, c_double, c_ptr
       real(c_double),     intent(in)    :: temp(*)
       real(c_float),      value         :: aslion, aslmw
       integer(c_int),     value         :: all, nb, nbx, nby
       integer(c_int),     intent(in)    :: ksba(*), isba(*), jsba(*)
       integer(c_int),     value         :: nzb, nxb, nyb
       integer(c_int),     value         :: track, rank
       real(c_double),     value         :: time
       integer(c_int),     intent(out)   :: nsel
       type(c_ptr)                       :: stage
     end function sdm_gpu_history_stage

     !> Wait for the data of a stage of sdm_gpu_history_stage (output worker); 0: valid
     function sdm_gpu_history_wait( stage ) result( error ) bind(C, name='sdm_gpu_history_wait')
       import :: c_int, c_ptr
       type(c_ptr), value :: stage
       integer(c_int)     :: error
     end function sdm_gpu_history_wait

     !> The data of a stage: nsel SDs (arrays with room for nsel + 1), the 0-based starts of the
     !> CPU blocks (nb + 1) and the time of the output
     subroutine sdm_gpu_history_buffers( stage, nsel, time, start, n, rk, ri, rj, r, asl, act, id, irank, prank ) &
          bind(C, name='sdm_gpu_history_buffers')
       import :: c_int, c_double, c_ptr
       type(c_ptr), value          :: stage
       integer(c_int), intent(out) :: nsel
       real(c_double), intent(out) :: time
       type(c_ptr),    intent(out) :: start, n, rk, ri, rj, r, asl, act, id, irank, prank
     end subroutine sdm_gpu_history_buffers

     !> Return a stage of sdm_gpu_history_stage after its write
     subroutine sdm_gpu_history_release( stage ) bind(C, name='sdm_gpu_history_release')
       import :: c_ptr
       type(c_ptr), value :: stage
     end subroutine sdm_gpu_history_release

  end interface

end module m_sdm_gpu
