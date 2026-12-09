# GPU version of SCALE-SDM

This version of the SCALE-SDM of Matsushima et al. (2023, GMD 16, 6211–6245; Zenodo 8103369) runs on NVIDIA GPUs.
The numerical methods are those of the paper.
During the time integration, all computation is done on the GPU; the CPU only launches GPU work, calls MPI and writes files.
The CPU version (OpenMP, including A64FX) can still be built from the same source.

The GPU version was developed and tested on Miyabi-G, the GPU nodes of the Miyabi supercomputer operated by JCAHPC
(Joint Center for Advanced High Performance Computing, University of Tsukuba and the University of Tokyo).
Each Miyabi-G node has one NVIDIA GH200 Grace Hopper Superchip.

## 1. Overview

### What runs on the GPU

The GPU version covers the schemes used by the three cases of the paper (warm bubble, SCMS, BOMEX):

- dynamics: HEVE with RK4 short time steps and UD5;
- tracer advection: RK3WS2002 with FCT;
- turbulence: Smagorinsky;
- microphysics: SDM with real-number positions (Kessler is also available, for testing);
- the user modules of these cases (surface fluxes, large-scale forcing, radiation).

The two-moment bulk microphysics SN14 (`ATMOS_PHY_MP_TYPE = "SN14"`, with ice) and the spectral bin microphysics SUZUKI10 (`ATMOS_PHY_MP_TYPE = "SUZUKI10"`, liquid water or with ice: `ICEFLG = 0` or `1`, with `NCCN = 0`, without the lightning component) also run on the GPU, with the sedimentation (`MP_do_precipitation`) and the negative fixer (`MP_do_negative_fixer`) of the microphysics driver, which also work with Kessler.

Other schemes have not been ported (see Limitations).

### Design

- The dynamics and physics are the original Fortran code with OpenACC directives.
- The most expensive parts are written in CUDA C++ and work directly on the arrays that OpenACC keeps on the GPU:
  - one RK4 stage of the short time step;
  - Smagorinsky turbulence and its tendencies;
  - the tendencies of the microphysics SN14 and SUZUKI10;
  - packing and unpacking of halos;
  - hydrostatic pressure;
  - the reductions of the value checks.
- The SDM is rewritten in CUDA C++ (`contrib/SDM/gpu/sdm_gpu.cu`). It follows the steps and formulas of the CPU version and the data layout of Sect. 3.3 of the paper: the super-droplets are kept in blocks of cells, and in each step only those that leave their block are moved (SDM on the GPU, in Implementation).
- The model state stays in GPU memory. Data are copied to the CPU only when the CPU needs them: for output, or when a value check finds an invalid value.
- GPU work is queued asynchronously, so the CPU does not wait for the GPU within a time step.

### Builds

The CUDA C++ parts work on the arrays that OpenACC placed on the GPU, and run on the same stream as OpenACC.
Therefore CUDA cannot be used without OpenACC; for example, there is no build with the dynamics on the CPU and the SDM on the GPU.

| Build | Settings | Dynamics and physics | SDM |
|---|---|---|---|
| CPU | `SCALE_ENABLE_OPENMP=T` | CPU | CPU |
| OpenACC | `SCALE_ENABLE_OPENACC=T` | GPU (OpenACC only) | CPU |
| GPU | `SCALE_ENABLE_OPENACC=T`, `SCALE_ENABLE_CUDA=T` | GPU (OpenACC and CUDA C++) | GPU (CPU with `SDM_use_cuda = .false.`) |

Use the GPU build for production runs.
The OpenACC build is meant for comparisons and debugging.
It is slower, because for example the CPU waits for the value checks in every step.
When the SDM runs on the CPU in a GPU-enabled build, the fluid fields are copied to the CPU before the SDM, and the tendencies are copied back after it.

## 2. Requirements

| Item | Tested with |
|---|---|
| NVIDIA GPU (developed for compute capability 9.0, Hopper) | GH200 (Miyabi-G); A100-SXM4-40GB (compute capability 8.0, Wisteria-Aquarius) |
| NVIDIA HPC SDK (`nvfortran`, `nvcc`) | 25.9 (CUDA 13.0) |
| CUDA-aware MPI | HPC-X 2.24 (Open MPI 4.1) bundled with the HPC SDK |
| netCDF-C, netCDF-Fortran | 4.9.2, 4.6.1 |
| c-blosc 1.x (Zarr stores; README.md, Installing c-blosc) | 1.21.7 |
| Optional: HDF5 1.10.2 or later and libdeflate (multithreaded compression of SD restart files) | HDF5 1.14.6 |

The target GPU is set by `-gpu=cc90` in `FFLAGS_OPENACC` (`sysdep/Makedef.Linux64-nvidia`) and by `-arch=sm_90` in `NVCCFLAGS` (`Mkinclude`; can be overridden from the environment).
For another GPU, give its compute capability in both places from the command line, without editing the files.
For example, for the A100 (compute capability 8.0) with the CUDA 13.0 of the HPC SDK:

```
export NVCC=<HPC SDK>/cuda/13.0/bin/nvcc
export NVCCFLAGS="-O3 -std=c++17 -arch=sm_80 $(for d in $(mpicc --showme:incdirs); do printf -- '-I%s ' $d; done)"
make -j 16 FFLAGS_OPENACC="-acc=gpu -gpu=cc80,cuda13.0 -Minfo=accel"
```

`nvcc` must be of the same CUDA version as `nvfortran`: an HPC SDK with several CUDA versions may put the `nvcc` of another version first in `PATH`.
Other GPUs have not been tested.

## 3. Build

```
export SCALE_SYS=Linux64-nvidia
export SCALE_ENABLE_OPENACC=T          # OpenACC (the OpenACC and GPU builds do not use OpenMP)
export SCALE_ENABLE_CUDA=T             # CUDA C++ parts, including the SDM on the GPU
export SCALE_NETCDF_INCLUDE="-I$(nc-config --includedir) -I$(nf-config --includedir)"
export SCALE_NETCDF_LIBS="$(nf-config --flibs) $(nc-config --libs)"
export SCALE_BLOSC=<install directory of c-blosc 1.x>   # Zarr stores (README.md, Installing c-blosc); without it, NetCDF
# optional, for the multithreaded compression of SD restart files
# export SCALE_HDF5_INCLUDE="-I<hdf5>/include"
# export SCALE_HDF5_LIBS="-L<hdf5>/lib -lhdf5 -ldeflate -lpthread"
cd scale-rm/test/case/matsu2023-sdm/SCMS/50m_sdm
make -j 16
```

- On Miyabi-G, the modules are `nvidia/25.9 nv-hpcx/25.9 netcdf/4.9.2 netcdf-fortran/4.6.1`.
- For the CPU version, set `SCALE_ENABLE_OPENMP=T` instead of `SCALE_ENABLE_OPENACC` and `SCALE_ENABLE_CUDA`. For the OpenACC version, leave out `SCALE_ENABLE_CUDA`.
  `SCALE_ENABLE_OPENMP=T` together with `SCALE_ENABLE_OPENACC=T` stops the build with a message.
- The CUDA C++ parts include `mpi.h` from the directory given by `mpicc --showme:incdirs` (Open MPI, as HPC-X of the HPC SDK). With another MPI, or if the build stops there, set `NVCCFLAGS`, e.g. `NVCCFLAGS="-O3 -std=c++17 -arch=sm_90 -I<include directory of the MPI>"`.
- All builds install into the same `lib/` and `include/`, so build each version in its own copy of the source tree.
- Build each case in its directory: `warmbubble`, `SCMS/50m_sdm`, `shallowcloud/bomex-50m`.

## 4. Run

- Run one MPI process per GPU.
  Each process uses the GPU numbered (rank of the process within the node) mod (number of GPUs it sees); a process that sees one GPU (one GPU per node, or `CUDA_VISIBLE_DEVICES` set for each process) uses that GPU.
  On a node with 8 GPUs (Wisteria-Aquarius), 4 and 8 processes each used their own GPU; when `CUDA_VISIBLE_DEVICES` lists a subset of the GPUs for all processes (for example `4,5,6,7`), the processes use the listed GPUs in turn.
- Each case directory has the configuration files of the paper (`init.conf`, `run.conf`, written for A64FX) and the files used on Miyabi-G:
  `init.miyabi-cpu.conf`, `run.miyabi-cpu.conf` (CPU version on the Grace CPU), `init.miyabi-gpu.conf`, `run.miyabi-gpu.conf` (GPU version).
  The header of each of these files lists its differences from the A64FX file (process layout, no Fujitsu-specific settings, GPU options); use them as a starting point on other systems.
- In the GPU build the SDM runs on the GPU by default (`SDM_use_cuda`). Built with c-blosc, the history is written as Zarr stores (`FILE_HISTORY_FORMAT = 'ZARR'` by default); the GPU files write it with an output thread (`zarr:async=1&netcdf:async=1`).
  `SCMS/50m_sdm/run.miyabi-gpu.conf` runs on 4 GPUs (2×2 processes).
- With the SD history, SDM blocks may span at most 15 cells in each direction: `IMAX/nbx`, `JMAX/nby` and `KMAX/nbz` of a process at most 15.
  The SD history stores positions as 16-bit integers relative to the cell n/2 of a block of n cells (4096 per cell, rounded down), and -32768 is the fill value, so the block needs n/2 ≤ 7 cells below and n − n/2 ≤ 8 above.
  This holds for the CPU version as well; with larger blocks the run stops at its first SDM step.
  For example, SCMS 50 m on one GPU (one process, `IMAX = JMAX = 200`) needs `nbx = 20`, `nby = 40`.

## 5. Namelist items added for the GPU

Every part with a CUDA C++ version has the same two items in its own namelist: `*_use_cuda` (on by default in the GPU build; `.false.` selects the OpenACC or CPU version) and `*_check_cuda` (comparison mode).

| Namelist | Item | Default | Meaning |
|---|---|---|---|
| `PARAM_ATMOS_DYN` | `ATMOS_DYN_use_cuda` | `.true.` in the GPU build | CUDA C++ version of the short time step |
| | `ATMOS_DYN_check_cuda` | `.false.` | Compute every stage with the OpenACC version as well, and write the differences to the LOG |
| | `ATMOS_DYN_overlap_cuda` | `.true.` | With MPI neighbours, compute the halo strips first and overlap their exchange with the rest of the stage |
| | `ATMOS_DYN_use_graph` | `.false.` | Run each call of the dynamics as a CUDA graph. Needs the environment variable `NVCOMPILER_ACC_USE_GRAPH=1` and one process in each horizontal direction |
| `PARAM_ATMOS_PHY_TB_SMG` | `ATMOS_PHY_TB_SMG_use_cuda` | `.true.` in the GPU build | CUDA C++ version of the Smagorinsky scheme |
| | `ATMOS_PHY_TB_SMG_check_cuda` | `.false.` | Write the differences to the OpenACC version to the LOG |
| `PARAM_ATMOS_PHY_MP_SN14` | `ATMOS_PHY_MP_SN14_use_cuda` | `.true.` in the GPU build | CUDA C++ version of the SN14 tendencies, with all the options of the scheme in `PARAM_ATMOS_PHY_MP_SN14*` (the sedimentation is computed by the driver, as before) |
| | `ATMOS_PHY_MP_SN14_check_cuda` | `.false.` | Compute every call with both versions from the same input and continue with the OpenACC results; write the largest difference of each field, relative to its largest value, to the LOG (tendencies of the 11 tracers, of the internal energy, CPtot and CVtot, and the evaporated cloud droplets) for the first 12 calls and every 100th |
| `PARAM_ATMOS_PHY_MP_SUZUKI10` | `ATMOS_PHY_MP_SUZUKI10_use_cuda` | `.true.` in the GPU build | CUDA C++ version of the SUZUKI10 tendencies |
| | `ATMOS_PHY_MP_SUZUKI10_check_cuda` | `.false.` | As `ATMOS_PHY_MP_SN14_check_cuda`, with the pairs of bins of the stochastic collision-coagulation of the OpenACC version used in both (where the two versions differ at rounding level on whether a grid point or a species takes part, the CUDA version may use another set there, and the difference in the LOG is then that of two samples); the fields in the LOG are the tendencies of water vapour and of the bins (together), of the internal energy, CPtot and CVtot, and the evaporated cloud droplets |
| `PARAM_ATMOS_PHY_MP_SDM` | `SDM_use_cuda` | `.true.` in the GPU build | Run the SDM on the GPU, with the super-droplets kept in GPU memory; `.false.` runs it on the CPU |
| | `SDM_check_cuda` | `.false.` | Check mode: the SDM runs on the CPU, each of its processes is also computed on the GPU from the same input, and the differences are written to the LOG |
| | `SDM_cuda_seed` | `20231102` | Seed of the Philox random numbers of the GPU SDM. Their counter continues after a restart (it starts from the start time divided by the time step of the microphysics) |
| `PARAM_FILE_HISTORY` | `FILE_HISTORY_FORMAT` | `'ZARR'` when built with c-blosc (`SCALE_BLOSC`), otherwise `'NETCDF'` | The history and the SD history in Zarr stores (`history.zarr`, `history_sd.zarr`); `'NETCDF'`: NetCDF files of each process |
| | `zarr:async=1`, `netcdf:async=1` in `FILE_HISTORY_OPTIONS` | not set | Write the history with an output thread, overlapped with the computation |
| | `zarr:time_shard=N` in `FILE_HISTORY_OPTIONS` | 1 | Output times in one shard (one file per process and variable) |
| | `FILE_HISTORY_use_cuda` | `.true.` in the GPU build | Prepare the history data of arrays that are on the GPU there: the part that the file holds, in its order and stored type, in pinned host memory, written when the GPU has finished it (File output, in Implementation) |
| | `FILE_HISTORY_check_cuda` | `.false.` | Check mode: prepare the data on the GPU and on the CPU, write the number of values that differ to the LOG, and write the CPU data |
| `PARAM_FILE_CARTESC` | `FILE_CARTESC_FORMAT` | `'ZARR'` when built with c-blosc (`SCALE_BLOSC`), otherwise `'NETCDF'` | The initial and restart files (grid, SDs, random numbers) in Zarr stores, which a restart with other processes can read; `'NETCDF'`: NetCDF files of each process |
| `PARAM_FILE_PARTICLE` | `FILE_PARTICLE_PARALLEL_CHUNKS` | `.true.` when built with HDF5 | Compress and decompress SD restart files with several threads |

The `*_use_cuda` and `*_check_cuda` items stop the model with a message when they are set to `.true.` in a build without `SCALE_ENABLE_CUDA`.
The SDM on the GPU needs `SDM_Movement_Use_int = .false.` and `SDM_DCI_Order = 2`; with other settings the GPU build stops with a message (set them, or `SDM_use_cuda = .false.`).
The existing item `sdm_extbuf` (`PARAM_ATMOS_PHY_MP_SDM`) also sets the free slots of the blocks on the GPU (SDM on the GPU).

Environment variables of the SDM on the GPU (for tuning):

| Variable | Default | Meaning |
|---|---|---|
| `SDM_GPU_BLOCK=bz,bx,by` | `4,4,4`, with the longest side halved while there are fewer than 4 blocks per streaming multiprocessor | Cells of a block in z, x and y (at most 256 cells) |
| `SDM_GPU_DEFRAG=n` | `60` | The super-droplets of every block are rewritten in cell order every `n` steps; `0`: never |

## 6. Implementation

| Part | Method | Main files |
|---|---|---|
| Data on the GPU | Prognostic and diagnostic variables, tendencies, grid, metrics and constants are placed on the GPU with `enter data`. Local work arrays are kept on the GPU between calls (`allocatable, save`), because allocating and freeing them on every call makes NVHPC wait for the asynchronous kernels | `mod_atmos_vars.F90`, the other `*_vars.F90`, grid and constant modules |
| Asynchronous execution | Compute and data constructs that use only GPU data have `async`. The OpenACC queue is placed on the stream of the synchronous operations, so the GPU executes the work in program order. The CUDA kernels are launched on the same stream | all ported routines; `scale_comm_cartesC.F90` (`COMM_setup`) |
| Halo exchange | Halos of arrays on the GPU are packed on the GPU, sent with CUDA-aware MPI and unpacked on the GPU. All directions are handled by one kernel; directions whose neighbour is the same process are copied directly. In the GPU build, up to 32 variables are packed by one CUDA kernel (more variables, for example the tracers of a bin scheme, by one kernel per 32); the OpenACC build handles one variable per kernel | `scale_comm_cartesC.F90`, `scale_comm_cartesC_cuda.cu` |
| Dynamics | The large time step, tracer advection, FCT, UD1 and UD5 use OpenACC. One RK4 stage of the short time step is one CUDA kernel (one thread per grid point and variable; face fluxes are computed where they are used) | `scalelib/src/atmos-rm/dynamics/*`, `scale_atmos_dyn_tstep_short_fvm_heve_cuda.cu` |
| Turbulence and diagnostics | The Smagorinsky scheme and its tendencies are four CUDA kernels. Hydrostatic pressure (`get_phyd`) is a CUDA kernel with one warp per column. Other diagnostics, saturation and thermodynamics use OpenACC | `scale_atmos_phy_tb_smg_cuda.cu`, `scale_atmos_diagnostic_cuda.cu`, `scalelib/src/atmosphere/common/*` |
| Microphysics (SN14, Kessler) | SN14 tendencies (nucleation, freezing, deposition and melting, warm rain, mixed-phase collection, ice multiplication): in the GPU build one CUDA kernel with one thread per grid point, in the OpenACC build one thread per column. The processes act on each level separately; the only reference to another level, the supersaturation below for the nucleation with `inucl_w`, is computed again in the kernel from the input state of that level. Both use the operations of the CPU version in the same order. The options that add work to the CUDA kernel are template parameters of the kernel: `opt_collection_bin` (collection integrated over the Gauss–Legendre points of the size distributions of the two categories, with the points and weights in constant memory; skipped at grid points without cloud ice, snow and graupel, where all its rates are 0), and `so22_het` or `opt_nucleation_ice_hom` (the ice nucleation needs the terminal velocities and diameters of the input state and its vapour deposition onto ice). The launch selects one of the four instances, so the instance without these options is the kernel of the default settings unchanged. The sedimentation of the driver runs over all the columns at once with OpenACC: the terminal velocities of Kessler or SN14 and the `Semilag` scheme with one gang per column and its levels over the threads, the `Upwind-Euler` scheme and the momentum fluxes with one thread per grid point (`ATMOS_PHY_MP_precipitation_upwind_3D`, `ATMOS_PHY_MP_precipitation_momentum_3D`: in each step of the sedimentation every level reads the tracers at the start of the step from a copy, and computes the fluxes at its two faces with the operations of the column routines). The negative fixer, the effective radius (one gang per column, its levels over the threads), the cloud fraction and the mixing ratios for the history are computed on the GPU with OpenACC; in the preprocessor (initial states), where the state is on the host, it is copied to the GPU for these diagnostics | `scale_atmos_phy_mp_sn14.F90`, `scale_atmos_phy_mp_sn14_cuda.cu`, `scale_atmos_phy_mp_kessler.F90`, `scale_atmos_phy_mp_common.F90`, `mod_atmos_phy_mp_driver.F90`, `mod_atmos_phy_mp_vars.F90` |
| Microphysics (SUZUKI10) | Liquid water, and with ice (`ICEFLG = 1`) the six ice species. Nucleation, freezing and ice nucleation below 0 °C or melting above, condensation / evaporation, deposition / sublimation, and both together for mixed-phase points: one warp per grid point in the GPU build and one gang per grid point in the OpenACC build, with the bins over its threads, in the order of the CPU version; the sums over the bins are reductions, and the other operations are those of the CPU version in the same order. Collision-coagulation: one thread per grid point, sequentially over the pairs of species present at the point and over the pairs of their bins as in the CPU version. With the stochastic collision-coagulation (`S10_FLAG_RNDM = .true.`), the set of pairs of bins of each pair of species of each grid point is drawn on the CPU between these two kernels, in the order of the CPU version. The routines of one grid point are shared by the CPU and OpenACC versions, and the CUDA kernels follow them line by line. The terminal velocities of the sedimentation (one gang per column), and the cloud fraction, effective radius and mixing ratios for the history are computed on the GPU | `scale_atmos_phy_mp_suzuki10.F90`, `scale_atmos_phy_mp_suzuki10_cuda.cu`, `mod_atmos_phy_mp_driver.F90`, `mod_atmos_phy_mp_vars.F90` |
| Checks without waiting | Range checks, CFL check and the statistics of W, U, V are computed by two-stage CUDA reductions, copied asynchronously to pinned host memory and evaluated at the end of the step. The OpenACC build evaluates them at once with OpenACC reductions. Surface precipitation and time-averaged 2-D history items are computed on the GPU | `mod_atmos_vars.F90`, `scale_statistics.F90`, `scale_statistics_cuda.cu`, `scale_file_history.F90` |
| SDM | Super-droplets kept in blocks of cells on the GPU, as in Sect. 3.3 of the paper (SDM on the GPU, below): motion, condensation, coalescence, boundary conditions and the exchange with neighbouring processes (CUDA-aware MPI). The coupling with the fluid (velocities, condensation coefficients, tendencies) is an OpenACC version of the formulas of the CPU version | `contrib/SDM/gpu/sdm_gpu.cu`, `contrib/SDM/sdm_gpu.F90`, `contrib/SDM/scale_atmos_phy_mp_sdm.F90` |
| SDM initialization | The initial super-droplets are made on the GPU straight into its blocks, from the numbers of the CPU version: for the position and the aerosol radius the point of the Sobol sequence that the CPU version gives the super-droplet (`SDM_Use_qmc`), otherwise Philox random numbers, which also round the multiplicities stochastically. The operations follow the CPU version in order and precision; the equilibrium radii of a CPU block are iterated until all of them converge, as there. One kernel makes the super-droplets of every CPU block and the keys of their GPU blocks and cells; after a stable sort, a second kernel makes each again into its slot | `sdm_gpu.cu` (`sdm_gpu_mkinit`), `scale_atmos_phy_mp_sdm.F90` (`MP_sdm_gpu_mkinit`) |
| SDM output | Grid quantities (QC, QR, NC, SND, ...) are summed per cell on the GPU. For the SD history, the super-droplets to be written are selected on the GPU in the block order of the CPU version and copied asynchronously to pinned host memory; the output thread writes them after the copy, and the CPU waits only for their number. All super-droplets are copied to the CPU layout only for restart files | `sdm_gpu.cu`, `scale_atmos_phy_mp_sdm.F90`, `sdm_file.F90` |
| File output | The history in one Zarr store: chunks of one process and output time, sharded and compressed by Blosc, written by their process; compression and writes are queued to an output thread (`zarr:async=1`). netCDF writes likewise (`netcdf:async=1`). For a history item whose array is on the GPU, a CUDA kernel takes the part of the array that the file holds, in the order of the file and converted to its stored type, into pinned host memory; the output thread waits for the kernel (a CUDA event) and writes these data, so the CPU neither waits for the GPU nor copies the data. The SD history is written by the same thread | `scale_file_history.F90`, `scale_file_history_cuda.cu`, `scale_file_zarr.c`, `scale_file_netcdf.c`, `scale_file.F90`, `sdm_file.F90` |
| SD restart files | Optional multithreaded compression with direct HDF5 chunk I/O | `contrib/SDM/sdm_h5chunk.c`, `sdm_file.F90` |
| Build | `SCALE_ENABLE_CUDA=T` compiles the `.cu` files with `nvcc` into the same libraries and defines the macro `SCALE_CUDA` for the Fortran code. The files generated from the ERB templates (`scale_file.F90`, `scale_file_history.F90`, `scale_atmos_dyn_fvm_flux*.F90`) are part of the source tree and are not regenerated by the build; after editing a template, run `make erb` in `scalelib/src` | `Mkinclude`, `scalelib/src/Makefile`, `contrib/SDM/Makefile` |

### SDM on the GPU

The SDM on the GPU keeps the super-droplets as the paper does (Sect. 3.3): in blocks of cells, each with its own range of slots in the arrays.
The table lists the parts of the paper and how the GPU version does them.

| Part (paper) | Paper (A64FX) | GPU version |
|---|---|---|
| Blocks of cells (3.3.1) | The super-droplets of a block of cells (at most 8×8×8) are processed together in the cache | Blocks of 4×4×4 cells (`SDM_GPU_BLOCK`). One CUDA thread block works on one block of cells; the sums over the cells of a block (liquid water before and after condensation, the cells that take part in coalescence) are kept in shared memory and added in a fixed order, so repeated runs give identical results |
| Super-droplet data (3.3.2) | Less information per super-droplet (positions relative to the block) | The cell (index in the full grid), the cell within the block (1 byte), and the position within the cell in units of 2⁻²¹ cell, as the CPU version (three 21-bit fractions in one 64-bit word) |
| Activation–condensation (3.3.3) | BDF1 with Newton iterations; the uniqueness of the solution decides between the iteration (two Newton steps per loop, until all super-droplets of the group converge) and substeps; the super-droplets are listed per case so that the loops are SIMD vectors | The same solver, uniqueness condition, two Newton steps per loop, and substeps, with one thread per super-droplet: a warp (32 super-droplets) iterates until all its super-droplets converge. No lists: a warp runs its threads that need substeps by itself while other warps go on, and they are rare (0.005 % of the super-droplets per step in SCMS 100 m). Blocks that are entirely subsaturated use the same solver (no separate loop). Divisions and square roots use the approximate single-precision instructions of the GPU (`__fdividef`, `sqrt.approx.f32`) |
| Coalescence (3.3.4) | Only in blocks with clouds; only the cell indices are sorted, not the attributes | Only the cells with two or more super-droplets and an activated droplet, and only the blocks that have such a cell: in these blocks an index of the slots by cell is built (the attributes are not sorted); one warp per cell, Philox random numbers per cell. These cells are found without another pass over the super-droplets: when the liquid water after condensation is summed per cell, the number of super-droplets and the largest r²/(3b) of the cell (b: solute term) are kept too, and the cell has an activated droplet when this exceeds T/A (curvature term A/T), that is, when a radius exceeds the critical radius |
| Movement between blocks (3.3.5) | Only the super-droplets that move to an adjacent block are copied; every block has buffer slots | In each step only the super-droplets that leave their block are moved: to a neighbouring block, to another process (exchanged with CUDA-aware MPI from GPU buffers), out at the bottom (surface precipitation, summed per column on the GPU), or removed by coalescence. A super-droplet that leaves through a lateral face of the process and the bottom in the same step is sent to the neighbouring process, which counts it as precipitation of its column, as in the CPU version. Each block takes the super-droplets that arrive from its 26 neighbours into its free slots, and fills the slots of those that left with its last super-droplets. The others are not moved. With one process (periodic boundaries), the host does not wait for the GPU in this step |
| Free slots | `sdm_extbuf` % of the super-droplets of the whole height, distributed in proportion to the air density (as the buffer of the CPU blocks); the paper notes that adapting the block sizes to the air density and to fluctuations would reduce the buffer | Each block gets its super-droplets, the same density-proportional share of `sdm_extbuf`, and a fixed part of 1/8 of the mean number per block. In SCMS, the fixed part covers the super-droplets that updrafts lift above the top of the initial super-droplets (`sdm_zupper`) and the rain that collects in the lowest blocks. When a block has fewer free slots than 1/16 of its slots (at least 32), all blocks get new ranges from their current numbers in the same step, on the GPU (the arrays keep their addresses; the host only writes a line to the LOG) |
| Order within a block | No explicit defragmentation: the movement and the sorting with blocks as the key in every step are expected to defragment the arrays | Every 60 steps (`SDM_GPU_DEFRAG`) the super-droplets of every block are rewritten in cell order, since the super-droplets that change their cell within a block stay in their slots |

GPU memory for the super-droplets: about 56 bytes per slot (68 with SD tracking), including the buffers for the super-droplets that move.
The arrays have the slots of the blocks and room for later new ranges (32 slots per block and 1/32 of the super-droplets).
In SCMS with the size of the paper on one GPU (7.17×10⁸ super-droplets, 1.04×10⁹ slots), the GPU used 69.9 GB after the first step and at most 71.7 GiB (Performance).

Changes to the original code that also concern the CPU version:

- `sdm_idutil.f90`: with SDM blocks of more than 8 cells, single-precision rounding put a super-droplet just below a cell boundary into the next cell, which led to a NaN radius. The cell index is now computed exactly.
- `sdm_coalescence.f90`: when the events of a pair take all droplets of the SD with the larger multiplicity (ξ_j = γ̃ ξ_k), the ξ_k droplets formed are shared by the two SDs, ξ'_j = ξ_k − ⌊ξ_k/2⌋ and ξ'_k = ⌊ξ_k/2⌋ (Shima et al., 2009). The original code set ξ'_j = ξ_j − ⌊ξ_k/2⌋: the same for γ̃ = 1, but for γ̃ ≥ 2 it added (γ̃ − 1) ξ_k droplets of the new radius. The GPU version, which followed it, is changed likewise.
  - This needs γ̃ ≥ 2 events in a pair whose multiplicities are exact multiples (ξ_k = 1 divides all). It did not happen in the warm bubble: the results are bitwise identical before and after the change (CPU and GPU versions, 1800 s).
  - In a box of 8 cells of 1 m³ with 128 SDs each, multiplicities of 1–2×10⁷ and radii of 5–500 µm (about 70 kg of water per m³), with steps of 30 s, the water Σ ξ R³ grew 1.7×10¹² times in 100 steps (5400 times on the GPU). With `SDM_coalescence_substep = "adaptive"`, it grew more than 10¹⁹ times in the first step, until radii became infinite and then NaN.
- `sdm_coalescence.f90`: the expected events of a pair are converted to a 64-bit integer, and its sign marks the pairs that end with the same multiplicity. A rate of 2⁶³ or more (radii of kilometers, as above) became −2⁶³ when rounded up: the new radius was the cube root of a negative mass (NaN), and the pair was removed with nonzero multiplicities, since −2⁶³ marks a merged SD. The rate is now limited to 2⁶² before the conversion; the events beyond the multiplicities are dropped in any case. Below 2⁶², nothing changes. The GPU version is changed likewise.
- `sdm_shifta.h`: a replacement for `SHIFTA`, which nvfortran does not provide.
- `scale_prof.F90`: a Fortran interface to the Fujitsu Power API (`module pwrf`), for systems that provide only the C library `libpwr`.
- `shallowcloud/bomex-50m/Makefile`: a build directory for BOMEX (the relative paths of `shallowcloud/bomex-2m/Makefile` do not match its location).
- `scale_atmos_grid_cartesC_gconv.F90`: two OpenMP loops were collapsed over loops whose bounds depend on the outer loop variables, which OpenMP does not allow. With ifx, the initial profiles were not copied between the 2-D and 3-D process layouts, and the initialization stopped. Only the inner loop is parallel now.
- `SCMS/mod_user.F90`: the surface fluxes are computed in one loop over the columns, which also runs on the GPU. With vertical domain decomposition (CPU version), the lowest process computes the velocity fluxes and sends them to the processes above, as before.
- `mod_mkinit.F90` of the warm bubble, shallow cloud and SCMS cases: the saturation mixing ratio of the environment is computed on the inner levels only (the halo levels of its inputs are not set).
- `scale_atmos_phy_mp_sdm.F90`: the proposal distribution of the aerosol radius (Sect. 3.2 of the paper) is computed at the start of the run for `alpha` of `PARAM_ATMOS_PHY_MP_SDM_aerosol` (0: the aerosol distribution, 1: uniform in log r, the default), with the operations of the supplement of the paper, instead of being read from data files (the items `read_from_datafile`, `filename_cdf`, `filename_dist`, `nal` and `index` are removed; `index = k` was `alpha = (k-1)/10`). Its density is taken from the interval of the radius: the interval was computed for `nmesh` instead of `nmesh - 1` intervals, so that it could be the next one, and for radii near `rmax` the values behind the tables were read.
- `scale_atmos_phy_mp_sdm.F90`: the stochastic rounding of the initial multiplicities (`rounding_mode = "stochastic"`) rounds up with the probability of the fractional part; it rounded up with one minus it.
- `sdm_condensation_water.f90`: the number of substeps of the condensation of a super-droplet is kept as a default integer. It was a 16-bit integer, so counts above 32767 (super-droplets with very small dry radii, or long condensation steps) wrapped around to negative or too small numbers. The GPU version had followed the 16-bit type.
- `mod_atmos_phy_mp_driver.F90`: the sedimentation computed the distances between the levels up to the level `KE+2`. With the default `KHALO = 2` this is the last level of the column (`KA`), and the height above it was read outside the column (from the next column, or outside the array in the last one). The distances are now computed only from heights and faces within the column, for any `KHALO`. The results are unchanged.
- `scale_atmos_phy_mp_common.F90`: the semi-Lagrangian sedimentation (`ATMOS_PHY_PRECIP_TYPE = "Semilag"`) read the fall velocity at the top face (`vtermh(KE)`) without setting it; it enters the distance of the cell wall below the top level. It is the terminal velocity of the top level now, as in current SCALE. The results of `Semilag` depended on the contents of the memory; in a run of the warm bubble case with SN14 they changed at 1800 s by 3×10⁻¹⁶ of the largest value of the terminal velocity of graupel and by 10⁻²² of the largest values of the masses. The default upwind scheme is not affected.
- `scale_atmos_dyn_fvm_flux_*.F90` and their template `scale_atmos_dyn_fvm_flux_udcd.F90.erb`: in the momentum fluxes `fluxY_UYZ` and `fluxX_XVZ`, a check of the debug build (`SCALE_DEBUG=T`) tested a neighbouring momentum that the interpolation does not use (`i-1` instead of `i+1`, `j-1` instead of `j+1`), and stopped the run at the first step. It now tests the neighbour that is used. The check is compiled only in the debug build.
- `scale_atmos_phy_tb_common.F90` and `scale_atmos_phy_tb_smg_cuda.cu`: the strain rate S₁₂ = (∂u/∂y + ∂v/∂x)/2 on the lowest and highest levels (`KS`, `KE`) took ∂u/∂y with the factor 1/4 instead of 1/2. This changes the results: the Smagorinsky fluxes of MOMX in y and of MOMY in x on these two levels (the eddy viscosity uses S₁₂ at the cell centres, which was right).
- `scale_atmos_phy_tb_smg.F90`: the horizontal fluxes of MOMZ on the bottom and top faces of the domain are neither computed nor used, and were left unset; the history items `SGS_XFLX_MOMZ` and `SGS_YFLX_MOMZ` showed whatever the memory held there. They are now `UNDEF` (missing values). The results are unchanged.
- `scale_atmos_phy_mp_suzuki10.F90`, deterministic collision-coagulation (`collcoag`): the mass that the two bins of a pair lose in a step (Dg = g (1 − exp(−dmp)), Suzuki, 2004) was subtracted twice (`gc = gc - frci`, then `gc = max( gc - frci, 0 )`), and the mass taken went to the new bin, so the collision-coagulation of liquid water and of ice ran at twice its rate. It is subtracted once now. This changes the results: in the warm bubble with SUZUKI10, the largest mixing ratios at 1200 s are 5.6 g/kg of cloud water and 10.8 g/kg of rain (before: 4.7 and 8.7 g/kg).
- `scale_atmos_phy_mp_suzuki10.F90`, stochastic collision-coagulation (`r_collcoag`, `S10_FLAG_RNDM = .true.`): a drawn pair of bins stands for `swgt` pairs (Sato et al., 2009), and its losses are those of one pair taken `swgt` times, which can exceed the mass of a bin. The smaller bin was then set to zero alone, and the larger one not at all when the new particles fall into its own bin (j = k): it became negative. In the warm bubble the run stopped at 1050 s at the check of the Courant number, and from the deterministic state at 1200 s at the first step. Where a bin would be overdrawn, the losses of both bins are now reduced by the same factor, so that this bin is emptied and the two losses keep their ratio; the other pairs are unchanged. Pairs whose new particles would lie beyond the largest bin took the mass from the two bins without passing it on; they do not collide now, as in the deterministic version. The stochastic warm bubble runs to its end (1800 s) now.
- `sdm/SCMS/50m_bin_suzuki10/run.conf`: the case had two groups `PARAM_ATMOS_PHY_MP_SUZUKI10`. Only the first is read, so `c_ccn = 1.114D9` and `kappa = 0.77D0` of the second were not used (the defaults 1.0×10⁸ and 0.462 were). They are in one group now.
- Values read before they are set (normal builds behave as before; builds that set unset variables to NaN, such as ifx with `-init=snan`, stopped there):
  - `scale_time.F90` and `mod_atmos_vars.F90`: as in current SCALE, the time steps start at 0, and the CFL check is skipped when the time step of the dynamics is not set (initialization).
  - `scale_atmos_refstate.F90`: the time of the last update of the reference state starts at 0.
  - `scale_atmos_phy_mp_sdm.F90`: the normalization of the vertical distribution of the initial super-droplets divides only the levels already set.
  - `scale_atmos_phy_mp_sdm.F90`: the work array for the fall velocity starts at 0. The fall velocity is not computed for invalid super-droplets, but the advection reads it for them and discards the result.
  - `sdm_condensation_water.f90`: in the condensation of droplets that need substeps, the growth tendency starts at 0 for each droplet. It is computed only when the supersaturation is below the critical one, but the conditions that use it may read it in the other case too.

## 7. Verification

| Compared | Result | Test |
|---|---|---|
| GPU version and CPU version | Equal within rounding and random-number differences; compared statistically | Check mode; warm bubble ensembles with 4 random seeds; BOMEX with 8 SDs per cell for 1 h (cloud statistics) |
| OpenACC version and CPU version (SDM on the CPU in both) | Differences of about 1e-7 of the maximum after 50 s | Warm bubble, CPU version with one thread (same SDM random numbers) |
| CPU version: original and modified code | Bitwise identical with nvfortran. With the Fujitsu compiler (`-Kfast`), differences of about 1e-8 of the maximum after 50 s (RHOT and QHYD_sd identical) | Warm bubble, same number of threads; SCMS and BOMEX also run on A64FX |
| GPU version: repeated runs, 4 processes on one GPU or on four, SD tracking on or off, `COMM_USE_MPI_PC` on or off | Bitwise identical | Warm bubble, 4 processes: 60 s with 128 SDs per cell, and the tracking case (`warmbubble/tracking`, 1800 s) |
| History data prepared on the GPU (`FILE_HISTORY_use_cuda`) and on the CPU | Bitwise identical history and SD history files, with NetCDF and with Zarr; in check mode no value differs | SCMS 100 m from 7200 s, 620 s with the history every 60 s; warm bubble with SD tracking and the SD history of all SDs, 4 processes, 300 s |
| Initial super-droplets made on the GPU and on the CPU (`SDM_use_cuda = .false.`) | Positions, aerosol masses, radii and activation bitwise identical; of the multiplicities rounded to nearest, 6–10 of 1.5×10⁶ differ by 1 (exp and log of the host differ in the last bits), none for `alpha = 0` | Warm bubble with SD tracking, 4 processes, Sobol points, `alpha` = 1, 0.7 and 0; SCMS 100 m (8.96×10⁷ super-droplets, `alpha` = 1) |
| Proposal distribution computed for `alpha` and the data files of the supplement of the paper | Differences below 5×10⁻¹⁵ in the CDF and 8×10⁻¹³ (relative) in the density | `alpha` = 0, 0.1, …, 1 for the aerosol of van Zanten et al. (2011) |
| Stochastic rounding of the initial multiplicities | 25 % of them differ from the rounding to nearest (75 % with the former rule) | Warm bubble, 1.5×10⁶ super-droplets, CPU and GPU versions |
| GPU selection on a node with 8 GPUs: automatic, `CUDA_VISIBLE_DEVICES` set for each process, a subset of the GPUs visible, two processes per GPU | Each process on GPU (rank within the node) mod (number of visible GPUs); results bitwise identical | Warm bubble, 1800 s, 4 and 8 processes on one node of Wisteria-Aquarius (A100-SXM4-40GB, HPC SDK 25.9, CUDA 13.0) |
| CPU version with ifx (Intel oneAPI 2024.0, `Linux64-intel-impi`) and with nvfortran | Maxima of QC_sd identical up to 600 s; domain mean of QHYD_sd within 1% up to 1800 s | Warm bubble, 1800 s, 4 processes × 18 threads (Intel Xeon Platinum 8360Y and NVIDIA Grace) |
| Debug build with ifx (`SCALE_QUICKDEBUG=T`: unset reals are set to NaN, and floating-point exceptions and out-of-bounds indices stop the run) | Runs to the end | Warm bubble, 1800 s, 4 processes × 1 and × 18 threads; BOMEX, 60 s |
| Debug build with ifx (`SCALE_DEBUG=T`: `-O0`, `-check all` and the checks of the code for unset values) | No stop up to 694 s (the run was ended there because it is slow) | Warm bubble, 4 processes × 18 threads |
| Microphysics `SN14` and `Kessler` with the sedimentation and the negative fixer, on the GPU and on the CPU | CPU version before and after the port bitwise identical (1800 s, both schemes, upwind sedimentation). CUDA and OpenACC versions of the SN14 tendencies in check mode: below 4×10⁻¹³ per call. GPU and CPU versions from the same state, 10 calls: within 3×10⁻¹² of the largest values for the masses, 5×10⁻¹² for the density, 6×10⁻¹³ for W, 8×10⁻¹¹ for the numbers and 4×10⁻⁷ for the terminal velocities (CUDA and OpenACC tendencies, upwind and semi-Lagrangian sedimentation). Over 1800 s the convection amplifies the rounding differences: at 1800 s QG differs by 4×10⁻³ of its largest value between the GPU and CPU versions with SN14; with Kessler QC by 6×10⁻¹⁰. SDM runs unchanged (bitwise identical history). Initial states made by the preprocessor on the GPU and on the CPU bitwise identical. Options of SN14 (`so22_het`, `opt_nucleation_ice_hom` and `opt_collection_bin`, alone and together; the bin collection with each sticking efficiency; the other options of `PARAM_ATMOS_PHY_MP_SN14*`): in check mode below 4×10⁻¹¹ per call (3×10⁻¹² for the masses); GPU and CPU versions from the same state, 10 calls: within 3×10⁻¹² of the largest values for the masses and the individual process rates, 5×10⁻¹² for the density, 2×10⁻¹⁰ for the numbers and 2×10⁻¹¹ for the rates of homogeneous nucleation; over 1800 s the differences stay at most those without the options. With all three options off, GPU and CPU versions bitwise identical to those before the port of the options. With `MP_do_negative_fixer = .false.`, check mode differs by up to 4×10⁻⁴ of the largest tendency of snow (also before the port of the options): where a negative input is removed, the number left by the update is a rounding residual (about 10⁻¹² m⁻³) beside a finite mass, so the mean mass and the collection of that point depend on rounding | Warm bubble with SN14 or Kessler, 40×40×40 cells of 500 m, 1800 s, and 60 s from its state at 1800 s with the history at every call; the homogeneous nucleation also with `ENV_RH = 160` (ice supersaturation above its threshold in the upper troposphere) from the initial state; SDM warm bubble, 1800 s |
| Microphysics `SUZUKI10` on the GPU and on the CPU | Liquid water: CPU version after the port bitwise identical to the original code with only the corrections of the collision-coagulation (Sect. 6) applied (1200 s; stochastic collision-coagulation 60 s from the state at 1200 s). Before these corrections, CPU version before and after the port of liquid water bitwise identical (1200 s with and without the collision-coagulation; stochastic collision-coagulation up to 1050 s, where both stopped at the check of the Courant number). With the corrections the stochastic collision-coagulation runs to the end of the case (1800 s) on the GPU and on the CPU. CUDA and OpenACC versions in check mode: below 6×10⁻¹³ per call, 4×10⁻¹¹ for the tendency of CPtot. GPU and CPU versions from the same state, 10 calls: within 7×10⁻¹² of the largest values for the bins, their tendencies, the water vapour and the density, 2×10⁻¹¹ for the heating and 5×10⁻⁹ for the effective radii (stochastic collision-coagulation: 1×10⁻¹¹, 2×10⁻¹¹ and 5×10⁻⁹). Repeated GPU runs bitwise identical. Initial states made by the preprocessor on the GPU and on the CPU bitwise identical (also with `NBIN = 64`). Over 1200 s the bins differ by 1×10⁻⁸ of their largest values between the GPU and CPU versions (1800 s with the stochastic collision-coagulation: 2×10⁻⁷, the effective radius of rain by 1×10⁻³; without the collision-coagulation the effective radius of rain by 6×10⁻⁴). With ice (`ICEFLG = 1`): the CPU version after the port and the original code with the corrections differ at rounding level (first call: 5×10⁻¹⁴ of the largest values; after 900 s the amounts of ice by 1×10⁻⁸); with the scheme compiled with `-Mvect=noassoc` they are bitwise identical (60 s from the state at 900 s, deterministic and stochastic collision-coagulation), so the differences come from the grouping of the vectorized sums by the compiler (`-Mvect=assoc`). CUDA and OpenACC versions in check mode: below 3×10⁻¹² per call, 8×10⁻¹¹ for the tendency of CPtot. GPU and CPU versions from a state with ice (1800 s), 10 calls: within 2×10⁻¹² of the largest values for the amounts of water vapour, liquid water and ice, 1×10⁻¹¹ for the density and the evaporated droplets, 3×10⁻¹¹ for the heating, 1×10⁻⁹ for the tendency of the smallest bin and 1×10⁻⁸ for the effective radii (deterministic and stochastic collision-coagulation). Repeated GPU runs bitwise identical. Over 900 s from the start the amounts of ice differ by 3×10⁻⁸ of their largest values between the GPU and CPU versions. The CUDA Smagorinsky scheme with the 225 tracers of this case agrees with its OpenACC version to 3×10⁻¹³ (check mode) | Warm bubble with SUZUKI10 (32 bins), 40×40×40 cells of 500 m, 1200 s (stochastic collision-coagulation: 1800 s), and 60 s from its state at 1200 s with the history at every call; with ice (`ICEFLG = 1`, 225 tracers) 900 s, and 60 s from the states at 900 s and at 1800 s |

To compare initial states, set `RANDOM_FIX = .true.` in `PARAM_RANDOM` of `init.conf`. The `init.conf` of the cases set `RANDOM_FIX` only in `PARAM_RANDOM_MT`, which is read by the SDM, so the random perturbations of the initial state are seeded from the clock and differ from run to run.

Reasons why the GPU and CPU versions are not bitwise identical:

- fused multiply-adds (FMA) are used in different places;
- the condensation of the GPU version uses approximate single-precision division and square root;
- random numbers: the CPU version uses Mersenne Twister streams per OpenMP thread, the GPU version a counter-based Philox generator;
- the Newton iteration of condensation stops on the largest residual of a block in the CPU version and per super-droplet in the GPU version;
- the GPU version keeps the super-droplets in blocks and moves only those that leave a block, so their order within a cell differs from the CPU version; the order sets the pairs of coalescence and the order of sums.

The results of the GPU version depend on the order of the super-droplets within the blocks.
When the blocks get new ranges (SDM on the GPU), their super-droplets are rewritten in cell order, so a run in which this happens at another step (for example after a change of `sdm_extbuf`) is not bitwise identical, though equal in statistics.

Results of the check mode (warm bubble, 128 SDs per cell):

- motion: more than 99.99% of the positions are identical; the others differ by 1 unit of 2^-21 cell;
- condensation: the relative differences are below 1e-4 for the radii and below 1e-6 for the liquid water density of the cells;
- BOMEX (8 SDs per cell, 1 h, the same initial atmosphere): the fraction of cloudy columns differs from that of the CPU version by at most 0.004, and the cloud top by at most 80 m;
- warm bubble ensembles (4 random seeds each, 1 process, 1400 s): the domain-mean cloud water of the GPU version is 0.4–0.6 % above that of the CPU version from 1000 s on, more than the spread of the members; the rain water, which has just formed then, differs by up to 10 %, about as much as the spread of the members.

The CPU version has random-number streams per process and OpenMP thread, so, as in the original code, its results depend on the domain decomposition and the number of threads.
The results of the GPU version also depend on the domain decomposition, but not on how the processes are distributed over GPUs.

## 8. Comparison with the figures of the paper

The figures below compare results of the GPU version with figures of the paper (A64FX).
The two versions use different random numbers and round differently, so the comparison is statistical, not bitwise.
The images from the paper are from Matsushima et al. (2023) and its supplement (https://doi.org/10.5281/zenodo.8103378), both CC BY 4.0.
The scripts are in `doc/figs` (Python with NumPy, netCDF4, xarray, dask, zarr and Matplotlib); they read the Zarr stores or the NetCDF files.
In Figs. 6 and 9 the GPU panels are drawn with the panel sizes and positions of the published figure (`--layout paper`), so that both line up.

### Warm bubble: liquid water content (Fig. 7 of the paper)

![Warm bubble LWC](figs/fig7_warmbubble_lwc.png)

Horizontally averaged LWC.
Left: the SDM-new128 run of the paper on A64FX (history files of the supplement).
Right: the GPU version with the same settings (`warmbubble/run.miyabi-gpu.conf`, 1×4 processes).
`plot_fig7.py` computes the LWC as `plot-qhyd.py` of the supplement does.

### Warm bubble: super-droplet tracking (Fig. 6 of the paper, CVI-2)

![Warm bubble tracking](figs/fig6_warmbubble_tracking.png)

Positions of the super-droplets at 600 s and 1200 s, coloured by their initial y coordinate in bands of 250 m.
Top: the CVI-2 row of Fig. 6 (image `Tracking/label-Y.png` of the supplement).
Bottom: the GPU version with `warmbubble/tracking/run.conf` and `SDM_DCI_Order = 2` (the GPU version supports CVI-2 only), drawn by `plot_fig6.py`.

### SCMS: CFADs (Fig. 9 of the paper, top row)

![SCMS CFAD](figs/fig9_scms_cfad.png)

Contoured frequency by altitude diagrams of the cloud droplet number concentration, the LWC, and the mean and standard deviation of the radius.
Top: the top row of Fig. 9 (SDM128, α = 1.0, t = 6600 s).
Bottom: a 4-node run of the GPU version (`SCMS/50m_sdm/run.miyabi-gpu.conf`) at t = 6300 s.
The paper takes the snapshot when the cloud top first almost reaches its local maximum; in the GPU run this happens at 6300 s (5.05 km; `cloud_top.py`, with the cloud top as the highest level that has a cell with cloud and rain water of at least 0.01 g m⁻³).
Both scripts take the run directory and the directory of the reference state, which `SCMS/50m_sdm/run.miyabi-gpu.conf` writes to `LOCALTMP/refstate` (`ATMOS_REFSTATE_OUT_BASENAME`).
The script of the paper was not published, so `plot_fig9.py` follows the definitions in the text of the paper:
- the variables of a cell are statistics of the super-droplets in that cell;
- white lines are the quartiles at each height;
- black lines are the adiabatic CDNC and LWC (Eq. 6 of Eytan et al., 2021, ACP 21, 16203).
The choices that the paper does not state (most undiluted cells, cloud base) are given in the script; the adiabatic lines may therefore differ slightly from those of the paper.

## 9. Performance

SCMS 50 m with the size of the paper: 200×200×160 grid points, 128 SDs per cell (7.17×10⁸ SDs), 10800 s (54000 steps), history every 60 s.

| System | Node hours | Elapsed time | Energy | GPU memory (peak) |
|---|---|---|---|---|
| A64FX (FX1000), 2 nodes, from the paper | 12.4 (boost) – 13.0 | 6.2 – 6.5 h | 1.5 – 1.8 kWh | – |
| GH200, 1 GPU | 0.84 (14.7 – 15.5 times less) | 3028 s (7.4 – 7.7 times shorter) | 0.64 kWh (2.3 – 2.8 times less) | 71.7 GiB |
| GH200, 4 nodes | 1.09 (11.4 – 12.0 times less) | 978 s (23 – 24 times shorter) | 0.67 kWh (2.2 – 2.7 times less) | 19.2 GiB per GPU |

Conditions:

- Miyabi-G nodes: one GH200 per node (72-core Grace CPU, H100 GPU with 96 GB HBM3), InfiniBand between nodes; software as in Requirements.
- 4 nodes: `SCMS/50m_sdm/run.miyabi-gpu.conf` (2×2 processes, one per node), with the UCX settings
  `UCX_IB_GPU_DIRECT_RDMA=yes UCX_RNDV_THRESH=8192 UCX_RNDV_SCHEME=get_zcopy UCX_PROTO_ENABLE=n UCX_CUDA_IPC_ENABLE_MNNVL=no`
  (they avoid staging GPU buffers through host memory; the elapsed time was about the same without them).
- 1 GPU: `init.miyabi-gpu.conf` and `run.miyabi-gpu.conf` with `PRC_NUM_X = PRC_NUM_Y = 1` and `IMAX = JMAX = 200` (the initial files are made again for this layout), and in the run file `nbx = 20`, `nby = 40`.
- A64FX: node hours and energy read from Fig. 8 of the paper; elapsed time = node hours / 2 nodes.
- Divisions and square roots of the SDM are approximate in both: the A64FX build (`-Kfast` of `Makedef.FUGAKU`, which includes `-Kfp_relaxed`) computes them from reciprocal estimates (`frecpe`, `frsqrte`) with Newton steps, and its objects of the SDM have no division or square-root instruction (with `-Knofp_relaxed`, the condensation has 359 and 170 of them); the GPU version uses the approximate instructions in the condensation (SDM on the GPU).
- GH200: elapsed time of the run (`scale-rm run.conf`, without making the initial files); node hours = nodes × elapsed time. Built without c-blosc, so the history is written as NetCDF files (`netcdf:async=1`).
- GH200 energy: module power (`nvidia-smi`, `module.power.draw.average`, including CPU and memory), averaged over the samples of the run every 10 s, times elapsed time; for 4 nodes, the power of the first node times 4 (763 W on 1 GPU, 617 W per node on 4 nodes).
- GPU memory: the largest `memory.used` of `nvidia-smi` during the run (first node for 4 nodes).

### Time per part of a step

Time per step on the GPU, measured with Nsight Systems while the clouds grow towards their highest top: in the 4-node run over 645 steps from t ≈ 5790 s (first node; on the other nodes each part differs by less than 0.05 ms; two of these steps write the history), on 1 GPU over the 264 steps before t = 5700 s (without the waiting in the one step that writes the history).

| Part | 4 nodes | Share | 1 GPU | Share |
|---|---|---|---|---|
| Dynamics (large and short time steps, tracer advection) | 4.68 ms | 25 % | 17.26 ms | 31 % |
| SDM: motion (velocities at the super-droplets, terminal velocity) | 3.17 ms | 17 % | 12.36 ms | 22 % |
| SDM: condensation (radii, liquid water per cell) | 3.15 ms | 17 % | 12.34 ms | 22 % |
| SDM: movement between blocks and processes | 1.08 ms | 6 % | 4.05 ms | 7 % |
| SDM: coupling with the fluid (velocities, condensation coefficients, tendencies) | 0.75 ms | 4 % | 2.76 ms | 5 % |
| SDM: coalescence | 0.23 ms | 1 % | 0.64 ms | 1 % |
| Turbulence, surface fluxes, diagnostics and checks, halo packing, history data | 2.08 ms | 11 % | 6.72 ms | 12 % |
| GPU waiting | 3.43 ms | 18 % | 0.31 ms | 1 % |
| Step | 18.56 ms | | 56.42 ms | |

On 4 nodes the GPU waits mostly for the halo exchanges of the dynamics between the nodes (2.7 ms per step); the exchange of super-droplets between processes adds 0.06 ms.

### Use of the GPU

Main kernels in SCMS 100 m on one GPU from t = 7200 s (8.96×10⁷ super-droplets, clouds and rain), measured with Nsight Compute over 10 steps.
The GH200 reads and writes its memory at up to 4.0 TB/s and issues up to 1.05×10¹² warp instructions per second (132 SMs × 4 schedulers × 1.98 GHz), that is, 0.26 warp instructions per byte.

| Kernel | Time per step | Memory traffic per SD | Memory throughput (of 4.0 TB/s) | Issue slots busy | Warp instructions per byte | Active threads per warp |
|---|---|---|---|---|---|---|
| Motion (`k_motion`) | 1.61 ms | 33 B | 46 % | 66 % | 0.29 | 31.5 |
| Condensation (`k_condensation`) | 1.05 ms | 17 B | 36 % | 84 % | 0.48 | 18.9 |
| Liquid water and super-droplets per cell (`k_block_rhow`) | 0.88 ms | 22 B | 54 % | 82 % | 0.29 | 26.4 |
| Short time step of the dynamics (`k_heve_stage`, 8 per step) | 1.60 ms | – | 43 % | 57 % | 0.25 | 27.1 |

The kernels of the super-droplets (motion, condensation, movement, coalescence) read and write 77 bytes per super-droplet and step: 1.7 ms at 4.0 TB/s, 38 % of their 4.5 ms.
They are limited by the issue of instructions rather than by the memory: condensation and the sums per cell keep 82–84 % of the issue slots busy, and they execute more warp instructions per byte (0.29–0.48) than the 0.26 at which the GPU is as fast in issuing instructions as in moving the bytes.
In the condensation, 41 % of the threads of a warp are idle on average, because the super-droplets of a warp need different numbers of Newton steps, and some need substeps.
The motion reads the velocities of the cells of its super-droplets (gathers) and waits for these reads.

## 10. Limitations

- Only the schemes listed in Overview run on the GPU.
  Other schemes (other microphysics, radiation, land and surface models, ...) have no OpenACC version; the OpenACC and GPU builds stop at the start with a message that names the setting.
- CUDA short time step: UD5, walls at the bottom and top, 3-D, double precision.
- CUDA Smagorinsky: no backscatter, implicit or horizontal option, double precision.
- CUDA SN14: double precision. The lightning component has no GPU version (the OpenACC and GPU builds stop at the start when `ATMOS_PHY_LT_TYPE` is set, and the CUDA SN14 tendencies stop with a message when called with it).
- SUZUKI10 on the GPU: without aerosol tracers (`NCCN = 0`), without CCN from an aerosol scheme (`MP_couple_aerosol = .false.`) and without the lightning component; the OpenACC and GPU builds stop with a message for other settings.
- CUDA SUZUKI10: double precision; the work arrays of the bins must fit in the shared memory of a block (on GH200 `NBIN` up to 807 for liquid water and 115 with ice with the collision-coagulation; without it, the limit of 1024 tracers of SCALE comes first).
- SUZUKI10 on the GPU: the timers of the parts of the scheme (`_SBM_*`) stay empty; the time of the scheme is in `MP_suzuki10`.
- If a condition is not met, the model stops with a message. Setting `ATMOS_DYN_use_cuda = .false.`, `ATMOS_PHY_TB_SMG_use_cuda = .false.`, `ATMOS_PHY_MP_SN14_use_cuda = .false.` or `ATMOS_PHY_MP_SUZUKI10_use_cuda = .false.` selects the OpenACC version instead (with the check mode, `..._check_cuda`, off, as by default).
- Halo exchange on the GPU: horizontally periodic boundaries, no vertical domain decomposition (the SCMS surface fluxes stop the GPU version with a message when `PRC_NUM_Z > 1`; the CPU version supports it as before).
- SDM on the GPU: real-number positions only (`SDM_Movement_Use_int = .false.`, `SDM_DCI_Order = 2`). Restart files use the block layout of the CPU version.
- SDM on the GPU: if the blocks need more slots than were allocated at the start (SDM on the GPU), the run stops with a message; a larger `sdm_extbuf` gives more slots.
- The OpenACC and GPU builds do not use OpenMP.
- Bulk jobs with more than one iteration (`NUM_ITERATION_BULK > 1` in `PARAM_LAUNCHER`) stop at the start of the second iteration, in the CPU version as well: the modules of the original code are not set up again.
- SCALE-GM, the global model in the same source tree, has no GPU version; build it without OpenACC.
- The halo exchange on the GPU does not use MPI persistent communication.
