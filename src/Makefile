# This makefile works with the GNU make command, the one find on
# GNU/Linux systems and often called gmake on non-GNU systems, if you
# are using an old style make command, please see the file
# Makefile_oldstyle provided with the package.

# ======================================================================
# Declarations
# ======================================================================

# The compiler
FC = mpif90
# flags for debugging or for maximum performance, comment as necessary
FCFLAGS = -O3 -fopenmp
#FCFLAGS = -Ofast
#FCFLAGS += -fbounds-check
#FCFLAGS += -fcheck=bounds
#FCFLAGS += -g -fbounds-check -fbacktrace
#FCFLAGS += -Wconversion
#FCFLAGS += -Wall -Wextra

# libraries needed for linking, unused in the examples
#LDFLAGS = -li_need_this_lib

# List of executables to be built within the package
PROGRAM = module
# List of object files
OBJECTS = definitions.o checkio_tools.o bsplines_interp_tools.o ray_tracing_tools.o derivatives_tools.o grad_loop_tools.o grad_tomo_lbfgs.o stereotomography.o
LBFGSB  = lbfgsb.o linpack.o blas.o timer.o
MAIN = main_lbfgs.o

# "make" builds all
all: $(OBJECTS) $(LBFGSB) $(MAIN)
	$(FC) $(FCFLAGS) $(OBJECTS) $(LBFGSB) $(MAIN) -o ../$(PROGRAM)

# ======================================================================
# General rules (these should not require modification)
# ======================================================================

# General rule for building prog from prog.o; $^ (GNU extension) is
# used in order to list additional object files on which the
# executable depends
#%: %.o
#	$(FC) $(FCFLAGS) -o $@ $^ $(LDFLAGS)

# General rules for building prog.o from prog.f90 or prog.F90; $< is
# used in order to list only the first prerequisite (the source file)
# and not the additional prerequisites such as module or include files
%.o: %.f90
	$(FC) $(FCFLAGS) -c $<

%.o: %.F90
	$(FC) $(FCFLAGS) -c $<

%.o: %.f
	$(FC) $(FCFLAGS) -c $<

%.o: %.F
	$(FC) $(FCFLAGS) -c $<

# Gradient check (adjoint state vs finite differences, see tests/test_gradient.f90)
# and smoothing-operator check (tests/test_smoothing.f90)
TESTOBJ = definitions.o checkio_tools.o bsplines_interp_tools.o ray_tracing_tools.o derivatives_tools.o grad_loop_tools.o
test: $(TESTOBJ)
	$(FC) $(FCFLAGS) -I. ../tests/test_gradient.f90 $(TESTOBJ) -o ../tests/test_gradient
	OMP_NUM_THREADS=1 mpirun -np 1 ../tests/test_gradient 0 0
	OMP_NUM_THREADS=1 mpirun -np 1 ../tests/test_gradient 2 1
	OMP_NUM_THREADS=1 mpirun -np 1 ../tests/test_gradient 1 1
	$(FC) $(FCFLAGS) -I. ../tests/test_smoothing.f90 $(TESTOBJ) -o ../tests/test_smoothing
	OMP_NUM_THREADS=1 mpirun -np 1 ../tests/test_smoothing

# Utility targets
.PHONY: clean veryclean test

clean:
	rm -f *.o *.mod *.MOD *.15

veryclean: clean
	rm -f *~ ../$(PROGRAM) ../tests/test_gradient ../tests/test_smoothing
