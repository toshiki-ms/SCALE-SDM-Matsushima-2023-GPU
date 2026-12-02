# Numerical model for Matsushima et al., 2023 (GPU version): Overcoming computational challenges to realize meter-to-submeter-scale resolution in cloud simulations using super-droplet method

* Authors: Toshiki Matsushima (toshiki[at]gfd-dennou.org), Seiya Nishizawa, Shin-ichiro Shima
* Date: 2023/6/20 (the version of the paper, https://doi.org/10.5281/zenodo.8103369)
* Updated: 2026/12/1 (GPU version)
* Base: SCALE 5.4.5, more precisely the SCALE development code of June 2022 (version number 5.4.5 in scalelib/src/VERSION).
  The code has diverged from the official SCALE releases (the latest is 5.5.5 as of 2026/12/1), so use this repository, not a SCALE release, for this model.


## Background of the GPU version

Matsushima et al. (2023) optimized the model for the A64FX CPU and stated that most of the optimizations should also be effective on GPUs; Sect. 2.3 of the paper explains how the CPU optimizations translate to GPUs (cache and OpenMP threads to GPU registers, shared memory and streaming multiprocessors; MPI processes to GPUs).
The model itself, however, had not been run on GPUs.
Since most new high-performance computing systems rely on GPUs, GPU support is very important for the future use of the model.
This GPU version was ported by an AI coding agent (Claude, Anthropic) under the direction of the first author, with the numerical methods of the paper unchanged.
It shows concretely how the methods of the paper carry over to GPUs, and serves as a reference for future development.
Its results were checked against the CPU version and the figures of the paper ([doc/GPU_PORT.md](doc/GPU_PORT.md)).


## General description

[SCALE](https://scale.riken.jp/) (Scalable Computing for Advanced Library and Environment) is a basic library for weather and climate model of the earth and planets aimed to be widely used in various models (Nishizawa et al., 2015; Sato et al., 2015).
Currently, the super-droplet method (SDM) (Shima et al., 2009) is experimentally supported in SCALE.
Matsushima et al., 2023 have made modifications and developed the new codes in SCALE related to the SDM, to improve physical and computational performances of the numerical model.

This repository holds that model and its GPU version.
On NVIDIA GPUs, the dynamics and physics use OpenACC, with CUDA C for the most expensive parts, and the SDM is rewritten in CUDA C.
The numerical methods are those of the paper, and the CPU version can still be built from the same source.

| Document | Contents |
|---|---|
| [doc/GPU_PORT.md](doc/GPU_PORT.md) | GPU version: requirements, build, run, namelist options, implementation, verification, comparison with the figures of the paper, performance |
| [doc/A64FX.md](doc/A64FX.md) | A64FX (FX1000, Fugaku), used in the paper: build options, Fujitsu MPI, Power API, I/O on Fugaku |

A general description and user guide for SCALE are available at [https://scale.riken.jp/documents/](https://scale.riken.jp/documents/).
Here, we briefly provide additional information necessary to use the developed model.

* Related public repositories

  * SCALE
    * Web page : [https://scale.riken.jp/](https://scale.riken.jp/)
    * github   : [https://github.com/scale-met/scale](https://github.com/scale-met/scale)

  * SCALE-SDM
    * Sato et al., 2017, 2018 : [https://github.com/Shima-Lab/SCALE-SDM_BOMEX_Sato2018](https://github.com/Shima-Lab/SCALE-SDM_BOMEX_Sato2018)
    * Shima et al., 2020      : [https://github.com/Shima-Lab/SCALE-SDM_mixed-phase_Shima2019](https://github.com/Shima-Lab/SCALE-SDM_mixed-phase_Shima2019)
    * Matsushima et al., 2021 : [https://zenodo.org/record/4388632#.Y3NV99LP10I](https://zenodo.org/record/4388632#.Y3NV99LP10I)

## Requirements

| Item | GPU version | CPU version |
|---|---|---|
| Hardware | NVIDIA GPU of compute capability 9.0 (Hopper; tested on GH200) | any (x86-64, Arm including A64FX) |
| Compilers | NVIDIA HPC SDK (`nvfortran`, `nvcc`; tested with 25.9) | C/Fortran compilers |
| MPI | CUDA-aware MPI (tested with HPC-X 2.24 of the HPC SDK) | MPI |
| Libraries | netcdf-c with NetCDF-4 (HDF5) support, netcdf-fortran; c-blosc 1.x for the Zarr stores | netcdf-c with NetCDF-4 (HDF5) support, netcdf-fortran; c-blosc 1.x for the Zarr stores |
| Tools | GNU make, rsync | GNU make, rsync |

* The install paths of netCDF are found with nc-config and nf-config, or set SCALE_NETCDF_INCLUDE and SCALE_NETCDF_LIBS manually.
* The SD restart files of the SDM in NetCDF are NetCDF-4 files, so netcdf-c must be built with HDF5.
* Built with c-blosc 1.x (`SCALE_BLOSC`, see [Installing c-blosc](#installing-c-blosc)), the model writes the history, the initial and the restart files as Zarr stores by default ([Zarr output](#zarr-output)); built without it, as NetCDF files of each process. `FILE_HISTORY_FORMAT` and `FILE_CARTESC_FORMAT` select either.
* The CUDA C parts include `mpi.h`; its directory is found with `mpicc --showme:incdirs` of Open MPI (HPC-X of the NVIDIA HPC SDK). With another MPI, set `NVCCFLAGS`, e.g. `NVCCFLAGS="-O3 -std=c++17 -arch=sm_90 -I<include directory of the MPI>"`.
* The CPU version is built with `SCALE_ENABLE_OPENMP=T` and the `SCALE_SYS` of the compiler:

| SCALE_SYS | Compilers |
|---|---|
| Linux64-intel-impi | Intel oneAPI (ifx, icx) and Intel MPI; checked with oneAPI 2024.0, the optimization options have not been tuned for ifx |
| Linux64-intel-classic-impi | Intel classic compilers (ifort, icc) and Intel MPI |
| Linux64-nvidia | NVIDIA HPC SDK |
| FUGAKU | Fujitsu compilers for A64FX ([doc/A64FX.md](doc/A64FX.md)) |

### Installing c-blosc

The Zarr stores need [c-blosc](https://github.com/Blosc/c-blosc) 1.x (tested with 1.21.7), the Blosc library that Zarr readers such as zarr-python use for the `blosc` codec.
c-blosc2 (Blosc 2.x) is a different library, with another interface and data format; it cannot be used instead.
c-blosc is built once with CMake (3.15 or later) and a C compiler. The compressors it uses (zstd, LZ4, zlib) come with its source, so nothing else needs to be installed.
```
# source of c-blosc 1.21.7 (on a computer without internet access, copy the file there)
curl -LO https://github.com/Blosc/c-blosc/archive/refs/tags/v1.21.7.tar.gz
tar xzf v1.21.7.tar.gz
# configure:
#   CMAKE_INSTALL_PREFIX                       the install directory (SCALE_BLOSC below)
#   CMAKE_BUILD_TYPE=Release                   optimized library
#   CMAKE_POSITION_INDEPENDENT_CODE=ON         -fPIC
#   BUILD_TESTS, BUILD_BENCHMARKS, BUILD_FUZZERS=OFF   the library only
#   DEACTIVATE_SNAPPY=ON                       without Snappy (it needs C++; not used)
cmake -S c-blosc-1.21.7 -B build-blosc -DCMAKE_INSTALL_PREFIX=$HOME/opt/c-blosc -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_TESTS=OFF -DBUILD_BENCHMARKS=OFF -DBUILD_FUZZERS=OFF \
      -DDEACTIVATE_SNAPPY=ON
cmake --build build-blosc -j 8
cmake --install build-blosc
# check the header and the static library
ls $HOME/opt/c-blosc/include/blosc.h $HOME/opt/c-blosc/lib*/libblosc.a
# for the build of SCALE-SDM
export SCALE_BLOSC=$HOME/opt/c-blosc
```
* The output of the first `cmake` includes `Using ZSTD internal sources`: the zstd compressor is built into the library.
* The model links the static library `libblosc.a`, so any C compiler can be used for c-blosc; on Miyabi-G it was built with the system gcc and linked with the NVIDIA HPC SDK.
* `make` of SCALE-SDM stops with a message when `SCALE_BLOSC` is a directory without `include/blosc.h`, or without `lib64/libblosc.a` or `lib/libblosc.a`. Without `SCALE_BLOSC`, Zarr is not built and the history is NetCDF.

## Quick start on GPUs

The warm bubble of the paper on four GPUs (one MPI process per GPU).
The configuration files `*.miyabi-gpu.conf` were used on Miyabi-G, the GPU nodes of the Miyabi supercomputer at JCAHPC (University of Tsukuba and the University of Tokyo; one NVIDIA GH200 per node).
```
git clone https://github.com/toshiki-ms/SCALE-SDM-Matsushima2023-GPU.git
cd SCALE-SDM-Matsushima2023-GPU
# set environment (on Miyabi-G: module load nvidia/25.9 nv-hpcx/25.9 netcdf/4.9.2 netcdf-fortran/4.6.1)
export SCALE_SYS=Linux64-nvidia
export SCALE_ENABLE_OPENACC=T   # dynamics and physics in OpenACC
export SCALE_ENABLE_CUDA=T      # CUDA C parts, including the SDM on the GPU
export SCALE_BLOSC=$HOME/opt/c-blosc   # c-blosc 1.x: the history in Zarr (Installing c-blosc); without it, NetCDF
cd scale-rm/test/case/matsu2023-sdm/warmbubble
make -j 16
mkdir -p LOCALTMP               # output directory of the configuration files
# initialization and main simulation: 4 processes, each with its own GPU
mpirun -n 4 ./scale-rm_pp init.miyabi-gpu.conf
mpirun -n 4 ./scale-rm run.miyabi-gpu.conf   # history: LOCALTMP/history.zarr (history.pe*.nc without c-blosc)

# show the elapsed time for the main loop
grep Main_Loop LOCALTMP/LOG.pe000000
```

The main loop of the 1800-s simulation took about 7 s on four GH200.
The horizontally averaged liquid water content, drawn with `doc/figs/plot_fig7.py`, agrees with Fig. 7 of the paper:

![Horizontally averaged LWC of the warm bubble: paper (A64FX) and GPU version](doc/figs/fig7_warmbubble_lwc.png)

## Zarr output

The history and the SD history are written as Zarr (v3) stores, `history.zarr` and `history_sd.zarr` (`FILE_HISTORY_FORMAT = 'ZARR'`, the default when built with c-blosc).
With `FILE_HISTORY_FORMAT = 'NETCDF'`, the default when built without c-blosc, they are NetCDF files of each process (`history.pe*.nc`, `history_sd.pe*.nc`) as before.
A store holds the arrays of the whole domain; a chunk is the subdomain of one process at one output time.
The arrays are sharded: a shard is one file with the chunks of one process, `N` output times of the history (option `zarr:time_shard=N`, default 1) or one step of the SD history, so that every process writes its own files.
The chunks are compressed by Blosc (zstd, level 2, byte shuffle).
The values and attributes are those of the NetCDF files; the stores are read by xarray (`xarray.open_zarr("history.zarr")`) or zarr-python, and the figure scripts in `doc/figs` read either form.
This works in the GPU and the CPU versions; Zarr is built with c-blosc 1.x ([Installing c-blosc](#installing-c-blosc)), and `'ZARR'` in a build without it stops with a message.

Settings in the run configuration:
```
&PARAM_FILE_HISTORY
 FILE_HISTORY_FORMAT  = 'ZARR',                          ! the default with c-blosc; 'NETCDF': a NetCDF file per process
 FILE_HISTORY_OPTIONS = 'zarr:async=1&zarr:time_shard=4', ! optional: compression and writes by the output thread,
                                                          !           4 output times in a shard (fewer files)
 ...
/
```
* The SD history follows `FILE_HISTORY_FORMAT`. `history_sd.zarr` has the variables of the NetCDF file of a process with the process as one more dimension, e.g. `X(process, step, index)`, `NSD(time, process)` and `range(time, process, nv)`; as in the NetCDF files, the SDs of process `p` at output time `t` are in the steps `range[t, p, 0]` to `range[t, p, 1]`, numbered from 1.
* A horizontal direction divided among processes must be periodic (`PRC_PERIODIC_X`, `PRC_PERIODIC_Y`); `PRC_NUM_Z = 1` and `FILE_HISTORY_CARTESC_BOUNDARY = .false.` are needed.

The initial and restart files are Zarr stores as well (`FILE_CARTESC_FORMAT = 'ZARR'`, the default when built with c-blosc; `'NETCDF'`: NetCDF files of each process as before): `init_*.zarr` and `restart_*.zarr` of the grid (also the reference state and other files of the domain), `restart_sd_*.zarr` of the SDs and `restart_rn_*.zarr` of the random numbers.
A run reads the store `<basename>.zarr` if it exists, otherwise the NetCDF files, so the basenames in the configuration are the same for both; if both exist (the NetCDF files of all processes), it reads the format of `FILE_CARTESC_FORMAT`.
A run restarted from stores may use other processes than the run that wrote them:
* The grid arrays hold the whole domain without halos, the subdomain of a process as a chunk; every process reads its subdomain and fills the halos by communication.
* A grid read from a file (`ATMOS_GRID_CARTESC_IN_BASENAME`; also the ocean, land and urban grids) comes from the store whenever it exists, because the grid is set up before `FILE_CARTESC_FORMAT` is read; every process takes its part of the grid of the whole domain. Without a store, it comes from the NetCDF files of each process.
* The SD store keeps the arrays of every process with its block layout (`Block_start`, `Offset_*`, `NSDB`). With other processes or blocks, every process takes the SDs inside its subdomain from the processes of the store and puts them into its blocks; the positions stay exact, and the run stops if the SDs of all processes differ from those of the store or if a block has no room for its SDs (`sdm_extbuf`).
* With another process grid (`PRC_NUM_X`, `PRC_NUM_Y`) or other OpenMP threads, the random numbers start from the seed, so such a run does not continue the earlier one bit for bit.

```
&PARAM_FILE_CARTESC
 FILE_CARTESC_FORMAT = 'ZARR',   ! the default with c-blosc; 'NETCDF': NetCDF files of each process
/
```
* Stores of the initial and restart files need periodic lateral boundaries (`PRC_PERIODIC_X`, `PRC_PERIODIC_Y`) and `PRC_NUM_Z = 1`; time series (boundary files) are not written to stores. Use `'NETCDF'` for such cases.
* The SD restart store needs the same number of SD slots on every process (the run stops at the start otherwise). The input of offline nesting from a parent SCALE-RM run reads NetCDF files, so write the files of the parent run with `'NETCDF'`.
* With `ATMOS_REFSTATE_TYPE = "INIT"`, a restarted run computes the reference state from the restart state, not from the initial state (as with NetCDF files); to keep the reference state of the first run, write it (`ATMOS_REFSTATE_OUT_BASENAME`) and read it in the restarted run (`ATMOS_REFSTATE_IN_BASENAME`).

## Numerical experiments for Matsushima et al., 2023

### List of configuration files

Minimum config files are in following folder (paths from the top directory of this repository):
scale-rm/test/case/matsu2023-sdm/

* config files for warm bubble experiments
  * warmbubble
  * warmbubble/tracking ! used for particle tracking

* config files for the SCMS case experiments
  * SCMS/50m_sdm
  * SCMS/50m_sdm_sweep_alpha  ! used for sensitivity experiments to alpha

* config files for the BOMEX case experiments
  * shallowcloud/bomex-50m
  * shallowcloud/bomex-12m
  * shallowcloud/bomex-2m/4x4x16
  * shallowcloud/bomex-2m/24x16x24
  * shallowcloud/bomex-2m/48x16x48

`init.conf` and `run.conf` are the files of the paper, for A64FX ([doc/A64FX.md](doc/A64FX.md)); the 2 m cases also have hostfiles.
The warm bubble, SCMS 50 m and BOMEX 50 m also have the files used on Miyabi-G:

| Case | Build directory | GPU version | CPU version |
|---|---|---|---|
| warm bubble | warmbubble | {init,run}.miyabi-gpu.conf (1×4 processes) | {init,run}.miyabi-cpu.conf |
| SCMS 50 m | SCMS/50m_sdm | {init,run}.miyabi-gpu.conf (2×2 processes) | {init,run}.miyabi-cpu.conf |
| BOMEX 50 m | shallowcloud/bomex-50m | {init,run}.miyabi-gpu.conf (2×2 processes) | {init,run}.miyabi-cpu.conf |

The header of each Miyabi file lists its differences from the A64FX file; use them as a starting point on other systems.
The CPU files run with 4 (warm bubble), 8 (SCMS) and 4 (BOMEX) processes.
Run the initialization and the main simulation with the same `OMP_NUM_THREADS`: the state files of the random numbers of the SDM depend on the number of threads.
The other cases have not been run with the GPU version.

### Running on GPUs

* Build with `SCALE_ENABLE_OPENACC=T` and `SCALE_ENABLE_CUDA=T`, and run one MPI process per GPU.
  Each process uses the GPU numbered (rank of the process within the node) mod (number of GPUs it sees); a process that sees one GPU (one GPU per node, or `CUDA_VISIBLE_DEVICES` set for each process) uses that GPU.
* In the GPU build, every part with a GPU version runs on the GPU by default, the SDM included.
  Each part can be switched back to the CPU (OpenACC) version in its own namelist:
  `ATMOS_DYN_use_cuda` in `PARAM_ATMOS_DYN`, `ATMOS_PHY_TB_SMG_use_cuda` in `PARAM_ATMOS_PHY_TB_SMG` and `SDM_use_cuda` in `PARAM_ATMOS_PHY_MP_SDM` (for the SDM: back to the CPU).
* A scheme that has no GPU version stops the GPU build at the start, with a message that names the setting.
* The history is written by an output thread, overlapped with the computation, with `FILE_HISTORY_OPTIONS = 'zarr:async=1&netcdf:async=1'` in `PARAM_FILE_HISTORY` (for either format).
* The GPU version supports horizontal domain decomposition only (`PRC_NUM_Z = 1`) and the SDM with real-number positions (`SDM_Movement_Use_int = .false.`, `SDM_DCI_Order = 2`).
* See [doc/GPU_PORT.md](doc/GPU_PORT.md) for the other options, the supported schemes and the limitations.

### Preparation for init/run

The configuration files write into the directories LOCALTMP (and JOBDIR in some files); create them in the run directory or replace these terms with other paths.

For the SCMS case experiment, sounding file is necessary for initialization.
Copy sounding.txt from ../profile to job directory.

When you use the SDM for simulations,
Following lines must be included in init.conf and run.conf
```
&PARAM_ATMOS
 ATMOS_PHY_MP_TYPE = "SDM",
 ! set true when TIME_DT_ATMOS_PHY_MP is several times larger than TIME_DT_ATMOS_DYN.
 ATMOS_USE_AVERAGE = .true.,
/
```
You should add following lines to initialize pseudo random number in init.conf:
```
&PARAM_RANDOM_MT
 RANDOM_OUT_BASENAME = "init_rn",  ! basename of state file to generate random number.
 ! set true if you fix the seeds so that the results does not change with every execution.
 RANDOM_FIX=.true.,
/
```
and in run.conf:
```
&PARAM_RANDOM_MT
! basename of state file to generate random number
 RANDOM_IN_BASENAME = "init_rn_00000101-000000.000",
! basename of state file to generate random number for restart
 RANDOM_OUT_BASENAME = "restart_rn",
/
```

Following lines are basic parameters to use the SDM in run.conf.
```
&PARAM_ATMOS_PHY_MP_SDM
 SDM_HISTORY_BASENAME = "LOCALTMP/history_sd",  ! basename of history files for SDs
! MP_do_movement = .false.,        ! flag to calculate SD tracking
! MP_do_autoconversion = .false.,  ! flag to calculate collision/coalescence
! MP_do_precipitation = .false.,   ! flag to calculate sedimentation
! MP_do_condensation = .false.,    ! flag to calculate condensation/evaporation
! SDM_FLAG_tracking  = .true.      ! flag to track particle ID
 sdm_sdnmlvol     = 8.d0,          ! volume to specify SD number density
 sdm_inisdnc      = 128.0d0,       ! number of average SDs per sdm_sdnmlvol
 sdm_zupper       = 3072.d0,       ! upper bound to initialize SDs
 sdm_extbuf       = 36,            ! extra buffer ratio for SD arrays
/
```
Following settings should be carefully chosen if computational performance is critical.
```
&PARAM_ATMOS_PHY_MP_SDM_performance
! if false, do not calculate collision/coalescence in no-cloudy grids
 SDM_Do_coalescence_noncloudy_grids = .false.,
 SDM_DCI_Order=2, ! set 1 to use 1st order CVI and 2 to use 2nd order CVI for SD movement
! set so that number of grids per block is less than or equal to 8
 nbz=256,       ! number of blocks for z direction
 nbx = 3,       ! number of blocks for x direction
 nby = 3,       ! number of blocks for y direction
 nby_bx = 1,    ! number of grouped blocks in y direction to sort SDs for x direction
 nbz_bx = 64,   ! number of grouped blocks in z direction to sort SDs for x direction
 nbx_by = 1,    ! number of grouped blocks in x direction to sort SDs for y direction
 nbz_by = 64,   ! number of grouped blocks in z direction to sort SDs for y direction
 nbx_bz = 1,    ! number of grouped blocks in x direction to sort SDs for z direction
 nby_bz = 1,    ! number of grouped blocks in y direction to sort SDs for z direction
 SDM_Use_qmc = .true.,       ! use Sobol sequences to initialize SD attributes
 ! if true, SDs are initialized so that SD number density is proportional to the air density
 SDM_init_use_dens = .true.,
/
```
The GPU version keeps the SDs in its own blocks of cells ([doc/GPU_PORT.md](doc/GPU_PORT.md)); the blocks set here are those of the SD history and restart files:
a block may span at most 16 cells in each horizontal direction, because the SD history stores positions as 16-bit integers relative to the block centre.
`sdm_extbuf` also sets the free slots of the blocks of the GPU version.

If you want to change aerosol number concentrations, following lines should be included in run.conf
```
# van Zanten et al. (2011)
# n1 = 90.D6, n2 = 15.E6
# x 11
&PARAM_ATMOS_PHY_MP_SDM_aerosol
 aerosol_type = "USER",
 n1 = 990.D6,            ! aerosol number concentrations for first mode
 n2 = 165.D6,            ! aerosol number concentrations for second mode
/
```
If you want to change initialization parameter, you should copy cdf.dat and dist.dat (cdf_b.dat and dist_b.dat for big endian) from supplement-matsu2023/Initialization to job directory.
Also following lines should be included in run.conf:
```
&PARAM_ATMOS_PHY_MP_SDM_aerosol
 read_from_datafile = .true.,  ! use new initialization method
 filename_cdf  = "cdf.dat",   ! data file for proposal distributions
 filename_dist = "dist.dat",  ! data file for proposal distributions
 nmesh = 1001,
 nal = 11,
 index = 8,                    ! index=1--11. 1 for alpha=0, 11 for alpha=1
! use stochastic rounding to cast multiplicity from real to integer type.
 rounding_mode = "stochastic",
/
```

If you want to save SD information, add following line in run.conf.
```
&HISTORY_ITEM name='SD' /
```
Then, SDs only for cloud and rain droplets are stored in the SD history (`history_sd.zarr`; NetCDF files with `FILE_HISTORY_FORMAT = 'NETCDF'`) on specified time interval.

For large-scale problems on CPUs, hybrid type of 2D and 3D domain decompositions can be used (not with the GPU version).
Following settings are required:
```
&PARAM_PRC_CARTESC
 PRC_NUM_X = 8,
 PRC_NUM_Y = 8,
 PRC_NUM_Z = 16,
 PRC_NUM_XL= 4,
 PRC_NUM_YL= 4,
/

&PARAM_ATMOS_GRID_CARTESC_INDEX
 KMAX =  96,
 IMAX =  72,
 JMAX =  72,
 IHALO = 3,
 JHALO = 3,
 KHALO = 3,
/
```
PRC_NUM_X, PRC_NUM_Y, and PRC_NUM_Z are divisios for 3D domain decomposition.
PRC_NUM_XL and PRC_NUM_YL are used for 2D domain decomposition. Set so that PRC_NUM_Z = PRC_NUM_XL*PRC_NUM_YL.
For grid conversion, IMAX, JMAX should be a multiple of PRC_NUM_XL and PRC_NUM_YL, respectively.

### Restart

A run writes the files to continue from with these settings in run.conf (at the end of the run, or every `TIME_DT_ATMOS_RESTART` in `PARAM_TIME`):
```
&PARAM_RESTART
 RESTART_OUTPUT = .true.,
 RESTART_OUT_BASENAME = "LOCALTMP/restart",       ! grid: restart_<time>
/
&PARAM_ATMOS_REFSTATE
 ATMOS_REFSTATE_TYPE = "INIT",
 ATMOS_REFSTATE_OUT_BASENAME = "LOCALTMP/refstate",  ! reference state of this run
/
&PARAM_RANDOM_MT
 RANDOM_OUT_BASENAME = "LOCALTMP/restart_rn",     ! random numbers of the SDM: restart_rn_<time>
/
&PARAM_ATMOS_PHY_MP_SDM
 SDM_RESTART_OUT_BASENAME = "LOCALTMP/restart_sd", ! SDs: restart_sd_<time>
/
```
`<time>` is the time of the files, e.g. `00000101-001000.000` at 600 s from 0000-01-01 00:00:00.
The run that continues starts at that time and reads them:
```
&PARAM_TIME
 TIME_STARTDATE = 0000, 1, 1, 0, 10, 0,
/
&PARAM_RESTART
 RESTART_IN_BASENAME = "LOCALTMP/restart_00000101-001000.000",
/
&PARAM_ATMOS_REFSTATE
 ATMOS_REFSTATE_TYPE = "INIT",
 ATMOS_REFSTATE_IN_BASENAME = "LOCALTMP/refstate",
/
&PARAM_RANDOM_MT
 RANDOM_IN_BASENAME = "LOCALTMP/restart_rn_00000101-001000.000",
/
&PARAM_ATMOS_PHY_MP_SDM
 SDM_RESTART_IN_BASENAME = "LOCALTMP/restart_sd_00000101-001000.000",
/
```
* Without `ATMOS_REFSTATE_IN_BASENAME`, the run that continues computes the reference state from the restart state, so it differs from the first run.
* The files are Zarr stores or NetCDF files of each process (`FILE_CARTESC_FORMAT`, [Zarr output](#zarr-output)); a run that continues from stores may use other processes than the run that wrote them.
* The random numbers of the GPU version continue from the start time (`SDM_cuda_seed`); those of the CPU version continue from `restart_rn` with the same processes and OpenMP threads.

### Note

For simplicity, we nullified terrain-following coordinates and explicit numerical diffusion. As a result, there is currently no guarantee that this model will run for other cases. Additionally, due to modifications made for 3D domain decomposition, the history item for certain variables might not be computed. Variables such as RHOT and QV are output as perturbations from the reference state.

## Adiabatic parcel model

To run the adiabatic parcel model, copy the directory parcel from supplement-matsu2022/Adiabatic_parcel_model to scalelib/test/analysis.
Type 'make' in the directory to get the results.
If you want to change configurations, modify the parameters in run.conf
```
&PARAM_PARCEL
 flag_sf = 0,            ! set 1 to include the effect of supersaturation fluctuation
! rounding mode 0 (nearest) 1 (mode1 stochastic rounding) 2 (mode2 stochastic rounding)
 flag_round = 2,
 flag_twomey = 2,        ! flag for CCN, 1 (ammonium sulfate) 2 (NaCl)
 filename = "parcel.nc"  ! output filename
/
```
For detail settings, see the code (parcel.f90).
