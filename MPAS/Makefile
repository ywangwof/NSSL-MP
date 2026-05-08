.SUFFIXES: .F90 .o
# Makefile used for MPAS
all: dummy microphysics

dummy:
	echo "****** compiling NSSL microphysics ******"

OBJS = \
	mp_nssl.o    \
	nssl_reflectivity_module.o \
	module_mp_nssl_2mom.o

microphysics: $(OBJS)
	ar -ru ./../../libphys.a $(OBJS)

# DEPENDENCIES:
nssl_reflectivity_module.o: nssl_reflectivity_module.F90

module_mp_nssl_2mom.o: \
	nssl_reflectivity_module.o

mp_nssl.o: \
	module_mp_nssl_2mom.o

clean:
	$(RM) *.o *.mod
	@# Certain systems with intel compilers generate *.i files
	@# This removes them during the clean process
	$(RM) *.i

.F90.o:
	$(FC) $(CPPFLAGS) $(COREDEF) $(FFLAGS) -c $*.F90 $(CPPINCLUDES) $(FCINCLUDES) -I../.. -I../../physics_wrf -I../../physics_mmm -I../../../../framework -I../../../../external/esmf_time_f90
