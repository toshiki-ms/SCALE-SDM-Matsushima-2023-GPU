
#################################################################
#
# Makefile for Double precision SIMD-oriented Fast Mersenne Twister (dSFMT)
#
#################################################################

TOPDIR      = ../..
DSFMTDIR    = ./dSFMT-src-2.2.3
SFMTDIR     = ./SFMT-src-1.5.1
MTFLAGS     = -DNDEBUG -DDSFMT_MEXP=19937 # -DHAVE_SSE2
MTFLAGS2    = -DNDEBUG -DSFMT_MEXP=19937  # -DHAVE_SSE2

SYSDEP_DIR = $(TOPDIR)/sysdep
include $(SYSDEP_DIR)/Makedef.$(SCALE_SYS)

filename = $(TOPDIR)/contrib/sysdep/Makedef.$(SCALE_SYS)
fileexists = $(shell ls | grep ${filename})
ifeq (${fileexists}, ${filename})
        include $(TOPDIR)/contrib/sysdep/Makedef.$(SCALE_SYS)
endif

include $(TOPDIR)/Mkinclude

LIBNAME = libmt.a

OBJS    = \
	dSFMT.o	\
	SFMT.o	\
	random_dsfmt.o \
	random_sfmt.o

all: makedir $(LIBDIR)/$(LIBNAME) makemodules

makedir:
	@echo;echo "Entering contrib/mt..."
	mkdir -p $(LIBDIR)

$(LIBDIR)/$(LIBNAME): $(LIBNAME)
	mkdir -p $(LIBDIR)
	install $(LIBNAME) $(LIBDIR)

$(LIBNAME): $(OBJS)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

makemodules: $(OBJS)

dSFMT.o: $(DSFMTDIR)/dSFMT.c
	$(CC) $(CFLAGS) $(MTFLAGS) -o $@ -c $<

SFMT.o: $(SFMTDIR)/SFMT.c
	$(CC) $(CFLAGS) $(MTFLAGS2) -o $@ -c $<

random_dsfmt.o: random_dsfmt.c
	$(CC) $(CFLAGS) $(MTFLAGS) -o $@ -c $<

random_sfmt.o: random_sfmt.c
	$(CC) $(CFLAGS) $(MTFLAGS2) -o $@ -c $<

clean:
	rm -f $(MODS)
	rm -f $(OBJS)

distclean: clean
	rm -f $(LIBNAME)

allclean: distclean
	rm -f $(LIBDIR)/$(LIBNAME)
	cd $(MODDIR); rm -f $(MODS); rm -f *.lst

.SUFFIXES:
.SUFFIXES: .o .c

.PHONY : clean distclean allclean

