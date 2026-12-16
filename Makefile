#Paths
#override to build a different KROME network, e.g.:
#  make KROME_BUILD=krome/build_v6_DMS EXEC=marcs_v6_DMS
KROME_BUILD ?= krome/MARCS_build
EXEC ?= marcs
SRC ?= marcs.f
VPATH = ./$(KROME_BUILD)

#default compiler executables (can be overridden via environment variables)
ifort_fc ?= ifort
ifort_cc ?= icc
gnu_fc ?= gfortran
gnu_cc ?= gcc

#default fortran compiler
fc = $(ifort_fc)
cc = $(ifort_cc)
clib = -nofor_main

#executable name
exec = $(EXEC)

#default libraries
lib = -llapack

#guess if you have MKL
GREP_MKL = $(shell export | grep 'mkl')
ifneq ($(GREP_MKL),)
	lib = -mkl
endif

#figure out shared library extension: should be `.so` on Linux and `.dylib` on macOS
ifeq ($(shell uname -s),Darwin)
	dlext = dylib
else
	dlext = so
endif

#if dgesv is not present non need for LAPACK
GREP = $(shell grep -i 'dgesv' $(KROME_BUILD)/krome_subs.f90)
ifeq ($(GREP),)
	lib =
endif

#flags
switchOPT = -O3 -ipo -ip -unroll -xHost -g -module $(KROME_BUILD) -fp-model precise -mcmodel=medium -align commons
switchPRO = $(switchOPT) -pg -traceback
switchOMP = $(switchOPT) -openmp
#only use debug flags if you are working on MARCS alone, gives a lot of warnings and errors for krome
switchFAST = -O2 -ip -unroll -xHost -g -module $(KROME_BUILD) -fp-model precise -mcmodel=medium -align commons
switchDBG = -O0 -check all -warn all -fpe0 -u -traceback -warn nounused
switchDBG += -fp-model precise

#default switch
switch = $(switchOPT)
switchc = $(switchOPT)

#switch = $(switchFAST)
#switchc = $(switchFAST)
#no warning switch (for DLSODES)
nowarnIfort = -nowarn
nowarnGNU = -w

#if gfortran is version 10 add option to avoid argument mismatch
GREP_GNUF10 = $(shell $(gnu_fc) --version | grep " 1.\..\.")
ifneq ($(GREP_GNUF10),)
	nowarnGNU += -fallow-argument-mismatch
endif


#objects
objs = $(KROME_BUILD)/opkda2.o
objs += $(KROME_BUILD)/opkda1.o
objs += $(KROME_BUILD)/opkdmain.o
objs += $(KROME_BUILD)/krome_commons.o
objs += $(KROME_BUILD)/krome_constants.o
objs += $(KROME_BUILD)/krome_user_commons.o
objs += $(KROME_BUILD)/krome_fit.o
objs += $(KROME_BUILD)/krome_getphys.o
objs += $(KROME_BUILD)/krome_gadiab.o
objs += $(KROME_BUILD)/krome_grfuncs.o
objs += $(KROME_BUILD)/krome_phfuncs.o
objs += $(KROME_BUILD)/krome_subs.o
objs += $(KROME_BUILD)/krome_stars.o
objs += $(KROME_BUILD)/krome_dust.o
objs += $(KROME_BUILD)/krome_photo.o
objs += $(KROME_BUILD)/krome_tabs.o
objs += $(KROME_BUILD)/krome_coolingGH.o
objs += $(KROME_BUILD)/krome_cooling.o
objs += $(KROME_BUILD)/krome_heating.o
objs += $(KROME_BUILD)/krome_ode.o
objs += $(KROME_BUILD)/krome_user.o
objs += $(KROME_BUILD)/krome_reduction.o
objs += $(KROME_BUILD)/krome.o

cobjs = $(KROME_BUILD)/krome_header.o

#default target
all: 	$(objs) marcs.o
	$(fc) $(objs) marcs.o -o $(exec) $(switch) $(lib)

#ifort full debug target
debug: switch = $(switchDBG)
debug: switchc = -traceback
debug: nowarn = $(nowarnIfort)
debug: marcs.o

#ifort profile target
profile: switch = $(switchPRO)
profile: nowarn = $(nowarnIfort)
profile: all

#gfortran target
gfortran: fc = $(gnu_fc)
gfortran: switch = -ffree-line-length-none
gfortran: nowarn = $(nowarnGNU)
gfortran: all

#gfortran debug target
gfortran_dbg: fc = $(gnu_fc)
gfortran_dbg: switch = -fbacktrace -g
gfortran_dbg: switch += -ffpe-trap=zero,overflow,invalid
gfortran_dbg: switch += -fbounds-check -ffree-line-length-none
gfortran_dbg: nowarn = $(nowarnGNU)
gfortran_dbg: all

#library accessible from python interface target
sharedlib:	$(objs)
	$(fc) $(objs) -o libkrome.$(dlext) $(switch) -shared $(lib)

pyinterface: fc = $(gnu_fc)
pyinterface: switch = -ffree-line-length-none -fPIC
pyinterface: nowarn = $(nowarnGNU)
pyinterface: sharedlib

pyinterface_opt: fc = $(gnu_fc)
pyinterface_opt: switch = -O3 -ffree-line-length-none -fPIC
pyinterface_opt: nowarn = $(nowarnGNU)
pyinterface_opt: sharedlib

cinterface: $(cobjs)
cinterface: objs += $(cobjs)
cinterface: cc = $(gnu_cc)
cinterface: switchc =
cinterface: clib = -lm -lgfortran
cinterface: gfortran

cinterface_opt: $(cobjs)
cinterface_opt: fc = $(gnu_fc)
cinterface_opt: cc = $(gnu_cc)
cinterface_opt: switch = -O3 -ffree-line-length-none
cinterface_opt: switchc = -O3
cinterface_opt: nowarn = $(nowarnGNU)
cinterface_opt: clib = -lm -lgfortran
cinterface_opt: all

#shared library with C interface (debug version)
csharedlib: fc = $(gnu_fc)
csharedlib: switch = -ffree-line-length-none -fPIC
csharedlib: nowarn = $(nowarnGNU)
csharedlib: cc = $(gnu_cc)
csharedlib: $(cobjs)
csharedlib: switchc = -fPIC
csharedlib: objs += $(cobjs)
csharedlib: sharedlib

#shared library with C interface (optimized version)
csharedlib_opt: fc = $(gnu_fc)
csharedlib_opt: switch = -O3 -ffree-line-length-none -fPIC
csharedlib_opt: nowarn = $(nowarnGNU)
csharedlib_opt: cc = $(gnu_cc)
csharedlib_opt: $(cobjs)
csharedlib_opt: switchc = -O3 -fPIC
csharedlib_opt: objs += $(cobjs)
csharedlib_opt: sharedlib

#testing the shared library C interface
csharedlib_test: csharedlib
	$(gnu_cc) test.c -o $(exec) ./libkrome.$(dlext)


#clean target
clean:
	rm -f $(KROME_BUILD)/*.f90 $(KROME_BUILD)/*.log $(KROME_BUILD)/*.o $(KROME_BUILD)/*.mod $(KROME_BUILD)/*__genmod.f90 *~ $(exec) *.o *.mod *__genmod.f90

#rule for f90
%.o:%.f90
	$(fc) $(switch) -c $^ -o $@

#rule for f
%.o:%.f
	$(fc) $(switch) $(nowarn) -c $^ -o $@

#Special rule for marcs
marcs.o:$(SRC) parameter.inc noneq_parameter.inc $(objs)
	$(fc) -save $(switch) $(nowarn) -c $< -o $@

#rule for c
%.o:%.c
	$(cc) $(switchc) $(nowarn) -c $^ -o $@
