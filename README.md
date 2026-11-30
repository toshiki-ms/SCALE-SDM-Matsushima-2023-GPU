# Numerical model for Matsushima et al., 2023: Overcoming computational challenges to realize meter-to-submeter-scale resolution in cloud simulations using super-droplet method

* Authors: Toshiki Matsushima (toshiki[at]gfd-dennou.org), Seiya Nishizawa, Shin-ichiro Shima
* Date: 2023/6/20


## General description

[SCALE](https://scale.riken.jp/) (Scalable Computing for Advanced Library and Environment) is a basic library for weather and climate model of the earth and planets aimed to be widely used in various models (Nishizawa et al., 2015; Sato et al., 2015).
Currently, the super-droplet method (SDM) (Shima et al., 2009) is experimentally supported in SCALE.
Matsushima et al., 2023 have made modifications and developed the new codes in SCALE related to the SDM, to improve physical and computational performances of the numerical model.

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

* Dependencies
  * C/Fortran compilers with MPI
  * netcdf-c
    * check nc-config for install path
  * netcdf-fortran
    * check nf-config for install path
    * or set SCALE_NETCDF_INCLUDE and SCALE_NETCDF_LIBS manually
  * gpview [GPhys/Ruby-DCL](http://ruby.gfd-dennou.org/index.htm.en) for quick look

## Quick sample for intel compiler and on x86-64 architecture

```
# set environment
export SCALE_SYS=Linux64-intel-impi
cd ~/scale-rm/test/case/sdm/100m_2D_SDM/
make -j 4
# initialization
mpirun -n 4 ./scale-rm_pp init.conf
# main simulation
mpirun -n 4 ./scale-rm run.conf

# show the elased time for main loop
grep Main_Loop LOG.pe000000
# plot simulated mixing ratio of liquid water in the SDM
gpview history.pe00000*@QHYD_sd --mean x --nocont --anim time --Ga
```

![Mixing ratio of liquid water at $t=1800.0$](./img/qhyd_0180.png) 

It took about 3 minutes on Intel Xeon Gold 6230R.
You can run the simulations using the 2-moment bulk method in ~/scale-rm/test/case/sdm/100m_2D_SN14, and get comparable elapsed time with the SDM.

## Numerical experiments for Matsushima et al., 2023

### List of configuration files

Minimum config files are in following folder:
~/scale-rm/test/case/matsu2023-sdm/

* config files for warm bubble experiments
  * ~/warmbubble
  * ~/warmbubble/tracking ! used for particle tracking

* config files for the SCMS case experiments
  * ~/SCMS/50m_sdm
  * ~/SCMS/50m_sdm_sweep_alpha  ! used for sensitivity experiments to alpha

* config files for the BOMEX case experiments
  * ~/shallowcloud/bomex-50m
  * ~/shallowcloud/bomex-12m
  * ~/shallowcloud/bomex-2m/4x4x16
  * ~/shallowcloud/bomex-2m/24x16x24
  * ~/shallowcloud/bomex-2m/48x16x48

Each contains config files, and hostfiles for 2m resolution experiments

### How to compile

Set environment for FX1000 or FUGAKU.
```
export SCALE_SYS=FUGAKU
```

If you use low-precision format for I/O and optimized MPI communication, add "-DFJMPI_A64FX -DA64FX" to FFLAGS_FAST in  ~/sysdep/Makedef.FUGAKU.
To enable optimized communication, following settings should be included in run.conf.
```
&PARAM_COMM_cartesC
 COMM_USE_FJMPI_PC = .true.,
/
```

If you control power management for FX1000, add "-DPWRAPI -DPWRAPI_FX" to FFLAGS_FAST in  ~/sysdep/Makedef.FUGAKU.
The Fortran interface to the Power API (module pwrf) is in scale_prof.F90; link the Power API library, e.g. add "-L/opt/FJSVtcs/pwrm/aarch64/lib64 -lpwr" to SCALE_MATHLIB_LIBS.
To manage Power Knob, the following settings should be included in run.conf 

```
&PARAM_PROF
 PROF_PWR_CNTXT = "FX1000",
 PROF_PWR_freq = 2000000000,  ! 2000000000 for 2.0 GHz and 2200000000 for 2.2 GHz
 PROF_PWR_eco_mode = 0,       ! set 1 to change to eco mode 
/
```

### Configuration for I/O

In large-scale computers, a multi-layered storage system is often implemented to enhance I/O performance. For instance, FUGAKU features two file systems: the LLIO (Lightweight Layered IO Accelerator) serving as the first layer of storage, and the FEFS (Fujitsu Exabyte Filesystem) functioning as the second layer. Users can only access the FEFS after the job is completed. Given that the FEFS, which comprises HDD, is slow, efficiently using the LLIO – made up of high-speed SSD and exclusively accessible from the compute node – is crucial for optimized I/O.

The LLIO offers three types of regions: the node temporary area (for intra-node sharing), the shared temporary area (for intra-job sharing), and the 2nd-layer cache area (for 2nd-layer file system transparency). In this study, we used both the node temporary area and the 2nd-layer cache area for simulations. To utilize these areas, configuration files might include the terms LOCALTMP and JOBDIR, respectively. To improve I/O performance during job execution, replace these terms with appropriate paths. As the output files in the node temporary areas are deleted after the job is finished, users must transfer data to the FEFS once the job is terminated.

Reference: [FUJITSU Webpage](https://www.fujitsu.com/global/about/resources/publications/technicalreview/2020-03/article05.html)

### Preparation for init/run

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
Then, SDs only for cloud and rain droplets are stored in netcdf files on specified time interval.

For large-scale problems, hybrid type of 2D and 3D domain decompositions can be used.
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

### Note

For simplicity, we nullified terrain-following coordinates and explicit numerical diffusion. As a result, there is currently no guarantee that this model will run for other cases. Additionally, due to modifications made for 3D domain decomposition, the history item for certain variables might not be computed. Variables such as RHOT and QV are output as perturbations from the reference state.

## GPU version

The model also runs on NVIDIA GPUs. It was tested on Miyabi-G, the GPU nodes of the Miyabi supercomputer at JCAHPC (University of Tsukuba and the University of Tokyo; one NVIDIA GH200 per node), with the NVIDIA HPC SDK 25.9 and CUDA-aware MPI.
The dynamics and physics use OpenACC, with CUDA C for the most expensive parts, and the SDM is rewritten in CUDA C (contrib/SDM/gpu).
The numerical methods are unchanged, and the CPU version can still be built from the same source.
Requirements, build and run instructions, namelist options, verification and performance are described in doc/GPU_PORT.md.

```
export SCALE_SYS=Linux64-nvidia
export SCALE_ENABLE_OPENACC=T  # dynamics and physics in OpenACC
export SCALE_ENABLE_CUDA=T     # CUDA C parts, including the SDM on the GPU
cd ~/scale-rm/test/case/matsu2023-sdm/SCMS/50m_sdm
make -j 16
```

| Case | Config files used on Miyabi-G (CPU / GPU version) |
|---|---|
| warm bubble | warmbubble/{init,run}.miyabi-{cpu,gpu}.conf |
| SCMS 50 m | SCMS/50m_sdm/{init,run}.miyabi-{cpu,gpu}.conf |
| BOMEX 50 m | shallowcloud/bomex-50m/{init,run}.miyabi-{cpu,gpu}.conf |

## Adiabatic parcel model

To run the adiabatic parcel model, copy the directory ~/parcel from from supplement-matsu2022/Adiabatic_parcel_model to ~/scalelib/test/analysis.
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

