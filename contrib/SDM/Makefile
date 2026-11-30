#################################################################
#
# Makefile for Super-Droplet Method
#
#################################################################

TOPDIR      = ../..

SYSDEP_DIR = $(TOPDIR)/sysdep
include $(SYSDEP_DIR)/Makedef.$(SCALE_SYS)

filename = $(TOPDIR)/contrib/sysdep/Makedef.$(SCALE_SYS)
fileexists = $(shell ls | grep ${filename})
ifeq (${fileexists}, ${filename})
	include $(TOPDIR)/contrib/sysdep/Makedef.$(SCALE_SYS)
endif

include $(TOPDIR)/Mkinclude

LIBNAME = libsdm$(POSTFIX).a

SCALESRCDIR = $(SCALELIBDIR)/src/.libs$(POSTFIX)
SDM_BUILD_DIR = ./.libs$(POSTFIX)

DEPENDLIB =

MODS	= \
	  $(SDM_BUILD_DIR)/m_sdm_condensation_water.mod \
	  $(SDM_BUILD_DIR)/m_sdm_sd2fluid.mod \
	  $(SDM_BUILD_DIR)/m_sdm_coalescence.mod \
	  $(SDM_BUILD_DIR)/m_sdm_idutil.mod \
	  $(SDM_BUILD_DIR)/m_sdm_motion.mod \
	  $(SDM_BUILD_DIR)/m_sdm_boundary.mod \
	  $(SDM_BUILD_DIR)/m_sdm_file.mod \
	  $(SDM_BUILD_DIR)/m_sdm_random.mod \
	  $(SDM_BUILD_DIR)/m_sdm_qrandom.mod \
	  $(SDM_BUILD_DIR)/m_sdm_common.mod

OBJS	= \
	  $(SDM_BUILD_DIR)/sdm_condensation_water.o \
	  $(SDM_BUILD_DIR)/sdm_sd2fluid.o \
	  $(SDM_BUILD_DIR)/sdm_coalescence.o \
	  $(SDM_BUILD_DIR)/sdm_idutil.o \
	  $(SDM_BUILD_DIR)/sdm_motion.o \
	  $(SDM_BUILD_DIR)/sdm_boundary.o \
	  $(SDM_BUILD_DIR)/sdm_file.o \
	  $(SDM_BUILD_DIR)/sdm_random.o \
	  $(SDM_BUILD_DIR)/sdm_qrandom.o \
	  $(SDM_BUILD_DIR)/sdm_common.o

ifeq ($(SDM_H5CHUNK),T)
OBJS	+= $(SDM_BUILD_DIR)/sdm_h5chunk.o
endif

ifeq ($(SCALE_ENABLE_CUDA),T)
MODS	+= $(SDM_BUILD_DIR)/m_sdm_gpu.mod
OBJS	+= $(SDM_BUILD_DIR)/sdm_gpu.o $(SDM_BUILD_DIR)/sdm_gpu_cuda.o
endif

all: makedir $(LIBDIR)/$(LIBNAME) makemodules scale_atmos_phy_mp_sdm.F90

makedir:
	@echo;echo "Entering contrib/SDM..."
	mkdir -p $(SDM_BUILD_DIR)
	mkdir -p $(LIBDIR)

$(LIBDIR)/$(LIBNAME):	$(SDM_BUILD_DIR)/$(LIBNAME)
	mkdir -p $(LIBDIR)
	install $(SDM_BUILD_DIR)/$(LIBNAME) $(LIBDIR)

$(SDM_BUILD_DIR)/$(LIBNAME): $(OBJS)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

makemodules: $(OBJS)

scale_atmos_phy_mp_sdm.F90: $(OBJS)
	touch scale_atmos_phy_mp_sdm.F90

$(SDM_BUILD_DIR)/sdm_condensation_water.o: sdm_condensation_water.f90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_atmos_saturation.o \
	$(SCALESRCDIR)/scale_atmos_hydrometeor.o \
	$(SCALESRCDIR)/scale_atmos_thermodyn.o \
	$(SCALESRCDIR)/scale_const.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) $(FFLAGS_SDM1) -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_sd2fluid.o: sdm_sd2fluid.f90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_const.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) $(FFLAGS_SDM2) -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_coalescence.o: sdm_coalescence.f90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SDM_BUILD_DIR)/sdm_random.o \
	$(SDM_BUILD_DIR)/sdm_idutil.o \
	$(SCALESRCDIR)/scale_const.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) $(FFLAGS_SDM3) -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) -I$(MTDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_idutil.o: sdm_idutil.f90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_motion.o: sdm_motion.f90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_const.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) $(FFLAGS_SDM4) -I$(BUILD_DIR) -I$(SCALESRCDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_boundary.o: sdm_boundary.F90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_prc.o \
	$(SCALESRCDIR)/scale_io.o \
	$(SCALESRCDIR)/scale_precision.o
	$(FC) $(FFLAGS) -I$(SCALELIBDIR)/include -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_file.o: sdm_file.F90 \
	$(DEPENDLIB) \
	$(SDM_BUILD_DIR)/sdm_common.o \
	$(SCALESRCDIR)/scale_prc.o \
	$(SCALESRCDIR)/scale_prc_cartesC.o \
	$(SCALESRCDIR)/scale_precision.o \
	$(SCALESRCDIR)/scale_io.o \
	$(SCALESRCDIR)/scale_time.o \
	$(SCALESRCDIR)/scale_calendar.o \
	$(SCALESRCDIR)/scale_file.o
	$(FC) $(FFLAGS) -I$(SCALELIBDIR)/include -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(SCALE_NETCDF_INCLUDE) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_random.o: sdm_random.F90 \
	$(DEPENDLIB) \
	$(SCALESRCDIR)/scale_precision.o \
	$(SCALESRCDIR)/scale_io.o \
	$(SCALESRCDIR)/scale_prc.o
	$(FC) $(FFLAGS) -I$(SCALELIBDIR)/include -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_qrandom.o: sdm_qrandom.F90 \
	$(DEPENDLIB) \
	$(SCALESRCDIR)/scale_precision.o \
	$(SCALESRCDIR)/scale_io.o \
	$(SCALESRCDIR)/scale_prc.o
	$(FC) $(FFLAGS) -I$(SCALELIBDIR)/include -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_gpu.o: sdm_gpu.F90
	$(FC) $(FFLAGS) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_h5chunk.o: sdm_h5chunk.c
	$(CC) $(CFLAGS) $(SCALE_HDF5_INCLUDE) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_gpu_cuda.o: gpu/sdm_gpu.cu
	$(NVCC) $(NVCCFLAGS) -o $@ -c $<

$(SDM_BUILD_DIR)/sdm_common.o: sdm_common.f90 \
	$(DEPENDLIB) \
	$(SCALESRCDIR)/scale_precision.o \
	$(SCALESRCDIR)/scale_const.o
	$(FC) $(FFLAGS) -I$(BUILD_DIR) -I$(SCALESRCDIR) -I$(MODDIR) $(MODDIROPT) $(SDM_BUILD_DIR) -o $@ -c $<

clean:
	rm -f $(MODS)
	rm -f $(OBJS)

distclean: clean
	rm -f $(SDM_BUILD_DIR)/$(LIBNAME)

allclean: distclean
	rm -f $(LIBDIR)/$(LIBNAME)
	rm -f *.lst
	cd $(MODDIR); rm -f $(MODS)

.SUFFIXES:
.SUFFIXES: .o .f90 .c

.F90.o:
	$(FC) $(FFLAGS) -o $@ -c $<
.F95.o:
	$(FC) $(FFLAGS) -o $@ -c $<

%.o: %.mod


.PHONY : clean distclean allclean
