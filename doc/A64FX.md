# Running on A64FX (FX1000, Fugaku)

The experiments of Matsushima et al. (2023) were run on A64FX systems (FX1000 and Fugaku).
The `init.conf` and `run.conf` in each case directory of `scale-rm/test/case/matsu2023-sdm` are the files used there.
This page collects the settings that are specific to these systems.
For GPUs, see [GPU_PORT.md](GPU_PORT.md).

## 1. Build

Use the system settings for Fugaku and FX1000:
```
export SCALE_SYS=FUGAKU
```

Low-precision I/O and the persistent communication of Fujitsu MPI need `-DFJMPI_A64FX -DA64FX` in `FFLAGS_FAST` of `sysdep/Makedef.FUGAKU`.
The communication is then enabled in run.conf:
```
&PARAM_COMM_cartesC
 COMM_USE_FJMPI_PC = .true.,
/
```
The run.conf of SCMS and BOMEX set this, together with `COMM_vsize_max = 15` and `COMM_vsize_max_pc = 15`.

Power management of FX1000 needs `-DPWRAPI -DPWRAPI_FX` in `FFLAGS_FAST` of `sysdep/Makedef.FUGAKU`.
The Fortran interface to the Power API (module pwrf) is in `scale_prof.F90`.
Link the Power API library, e.g. add `-L/opt/FJSVtcs/pwrm/aarch64/lib64 -lpwr` to `SCALE_MATHLIB_LIBS`.
The Power Knob is set in run.conf:
```
&PARAM_PROF
 PROF_PWR_CNTXT = "FX1000",
 PROF_PWR_freq = 2000000000,  ! 2000000000 for 2.0 GHz and 2200000000 for 2.2 GHz
 PROF_PWR_eco_mode = 0,       ! set 1 to change to eco mode
/
```

Example of a build and of the run settings on Wisteria-O (A64FX nodes of the University of Tokyo), as used for the checks of this version; the build runs in a compute job:
```
module load fj/1.2.43 fjmpi/1.2.43 hdf5/1.12.0 netcdf/4.7.4 netcdf-fortran/4.5.3
export SCALE_SYS=FUGAKU SCALE_ENABLE_PNETCDF=F
export SCALE_NETCDF_INCLUDE="-I$NETCDF_INC -I$NETCDF_FORTRAN_INC"
export SCALE_NETCDF_LIBS="-L$NETCDF_FORTRAN_LIB -lnetcdff -L$NETCDF_LIB -lnetcdf -L$HDF5_LIB -lhdf5_hl -lhdf5 -lz"
# persistent communication of Fujitsu MPI and low-precision I/O (COMM_USE_FJMPI_PC in the run.conf of SCMS and BOMEX)
sed -i "/^FFLAGS_AGGRESSIVE/i FFLAGS_FAST += -DFJMPI_A64FX -DA64FX" sysdep/Makedef.FUGAKU
cd scale-rm/test/case/matsu2023-sdm/SCMS/50m_sdm
make -j 48 FC=mpifrt SFC=frt CC=mpifcc LD=mpifrt
# this build has no power management (no -DPWRAPI): remove its settings from run.conf
sed -i -E "/^ *PROF_PWR_/d" run.conf
```
The multithreaded compression of SD restart files (`contrib/SDM/sdm_h5chunk.c`) is built only when `SCALE_HDF5_LIBS` is set; it is not needed on A64FX.

## 2. I/O on Fugaku

In large-scale computers, a multi-layered storage system is often implemented to enhance I/O performance. For instance, Fugaku features two file systems: the LLIO (Lightweight Layered IO Accelerator) serving as the first layer of storage, and the FEFS (Fujitsu Exabyte Filesystem) functioning as the second layer. Users can only access the FEFS after the job is completed. Given that the FEFS, which comprises HDD, is slow, efficiently using the LLIO – made up of high-speed SSD and exclusively accessible from the compute node – is crucial for optimized I/O.

The LLIO offers three types of regions: the node temporary area (for intra-node sharing), the shared temporary area (for intra-job sharing), and the 2nd-layer cache area (for 2nd-layer file system transparency). In the paper, both the node temporary area and the 2nd-layer cache area were used. The configuration files therefore include the terms LOCALTMP and JOBDIR, respectively. To improve I/O performance during job execution, replace these terms with appropriate paths. As the output files in the node temporary areas are deleted after the job is finished, users must transfer data to the FEFS once the job is terminated.

Reference: [FUJITSU Webpage](https://www.fujitsu.com/global/about/resources/publications/technicalreview/2020-03/article05.html)

## 3. Checks of this version on A64FX

The code of this repository (including the GPU version, built here as the CPU version) was checked on Wisteria-O in November and December 2026:

- The warm bubble, SCMS 50 m and BOMEX 50 m cases were built with `-DFJMPI_A64FX -DA64FX` and run for 60 s with the A64FX configuration files (without `PROF_PWR_*`).
- Compared with the original code, the warm bubble differs by about 1e-8 of the maximum after 50 s (rounding with the Fujitsu compiler, `-Kfast`); RHOT and QHYD_sd are identical.
- With `-DPWRAPI -DPWRAPI_FX`, the Power API context and objects are obtained, but setting the CPU frequency (`PROF_PWR_freq`) is rejected there, so runs with `PROF_PWR_*` stop in `PROF_setup`. On Wisteria-O the energy of a job is reported by the job statistics (`pjsub -S`).

## 4. Performance

The computational resources of the paper (Fig. 8) on FX1000 are compared with the GPU version in [GPU_PORT.md](GPU_PORT.md) (Performance).
