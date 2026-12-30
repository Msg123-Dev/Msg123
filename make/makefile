# Define the directories for the object and module files,
# the executable, and the executable name and path.
OBJDIR = ./obj_temp_$(MODE)_$(PARA)_$(CONTRACT)$(if $(filter on,$(ACC)),_acc)
PROGRAM = ../msg123
SOURCEDIR = ../src

VPATH = ${SOURCEDIR}

.SUFFIXES: .f90 .o

SHELL := /bin/bash

# Compiler: gfortran / ifort / ifx / nvfortran
COMPILER := gfortran

# Mode: release or debug
MODE := release

# Parallelism: Serial / OpenMP / MPI / Hybrid
PARA := Serial

# Floating-point contraction: fast or off
CONTRACT := fast

# GPU offload with OpenACC: off or on (on needs nvfortran and PARA=Serial)
ACC := off

# GPU for ACC=on: native (the GPU of this machine), all, or a compute capability such as 80
GPU_CC := native

# Sums on the GPU for ACC=on: fast (128 threads share each block sum) or ordered (the CPU order)
ACC_SUM := fast

# ---- Check the values ----
one_of = $(and $(filter 1,$(words $(1))),$(filter $(1),$(2)))
ifeq ($(call one_of,$(COMPILER),gfortran ifort ifx nvfortran),)
    $(error COMPILER must be gfortran, ifort, ifx or nvfortran)
endif
ifeq ($(call one_of,$(MODE),release debug),)
    $(error MODE must be release or debug)
endif
ifeq ($(call one_of,$(or $(PARA),Serial),Serial OpenMP MPI Hybrid),)
    $(error PARA must be Serial, OpenMP, MPI or Hybrid)
endif
ifeq ($(call one_of,$(CONTRACT),fast off),)
    $(error CONTRACT must be fast or off)
endif
ifeq ($(call one_of,$(ACC),on off),)
    $(error ACC must be on or off)
endif
ifeq ($(call one_of,$(ACC_SUM),fast ordered),)
    $(error ACC_SUM must be fast or ordered)
endif

# ---- MPI flag ----
ifneq ($(filter MPI Hybrid,$(PARA)),)
    override FC := mpif90
    USE_MPI := 1
    CPPFLAGS := -DMPI_MSG
else
    override FC := $(COMPILER)
    USE_MPI := 0
    CPPFLAGS :=
endif

# ---- gfortran ----
ifeq ($(COMPILER),gfortran)
	ifeq ($(MODE),debug)
		FFLAGS := -cpp -Wall -g -fbacktrace -fbounds-check  -Wuninitialized -pedantic -ffpe-trap=invalid,zero,overflow
	else
		FFLAGS := -cpp -Wall -O3 -Wno-unused-function
	endif
	ifneq ($(filter OpenMP Hybrid,$(PARA)),)
		FFLAGS += -fopenmp
	endif
endif

# ---- ifort / ifx ----
ifneq ($(filter $(COMPILER),ifort ifx),)
	ifeq ($(MODE),debug)
		FFLAGS := -fpp -warn all -g -O0 -traceback -check bounds -fpe0 -check all -std -ftrapuv -gen-interfaces
	else
		FFLAGS := -fpp -warn all -O3 -heap-arrays
	endif
	FFLAGS += -diag-disable=10448 -fpscomp logicals
	ifneq ($(filter OpenMP Hybrid,$(PARA)),)
		FFLAGS += -qopenmp
	endif
	ifneq ($(filter MPI OpenMP Hybrid,$(PARA)),)
		FFLAGS += -diag-disable=8889
	endif
	REMARK_FILTER = 2>&1 | grep -v 'remark .10448'; exit $${PIPESTATUS[0]}
endif

# ---- nvfortran (NVIDIA HPC SDK) ----
# -Mnoinline: nvfortran 26.1 passes a zero length for character components in inlined calls
# -Mvect=noassoc: keep the order of floating-point sums (CPU and GPU builds give the same bits)
ifeq ($(COMPILER),nvfortran)
	ifeq ($(MODE),debug)
		FFLAGS := -cpp -Wall -g -traceback -Mbounds -Mchkptr -Ktrap=fp -Mstandard
	else
		FFLAGS := -cpp -Wall -O3 -Mnoinline -Mvect=noassoc
	endif
	ifneq ($(filter OpenMP Hybrid,$(PARA)),)
		FFLAGS += -mp
	endif
endif

# ---- Floating-point contraction ----
ifeq ($(CONTRACT),off)
	ifeq ($(COMPILER),gfortran)
		FFLAGS += -ffp-contract=off
	endif
	ifneq ($(filter $(COMPILER),ifort ifx),)
		FFLAGS += -no-fma
	endif
	ifeq ($(COMPILER),nvfortran)
		FFLAGS += -Mnofma
	endif
endif

# ---- OpenACC ----
ifeq ($(ACC),on)
	ifneq ($(COMPILER),nvfortran)
        $(error ACC=on needs COMPILER=nvfortran)
	endif
	ifneq ($(PARA),Serial)
        $(error ACC=on needs PARA=Serial)
	endif
	ifeq ($(CONTRACT),off)
		FFLAGS += -acc -gpu=cc$(GPU_CC),nofma -Minfo=accel
	else
		FFLAGS += -acc -gpu=cc$(GPU_CC) -Minfo=accel
	endif
	ifeq ($(ACC_SUM),ordered)
		FFLAGS += -DACC_ORDERED_SUM
		OBJDIR := $(OBJDIR)_ordered
	endif
endif

# ---- Module output directory ----
ifeq ($(COMPILER),gfortran)
	FFLAGS += -J $(OBJDIR)
else
	FFLAGS += -module $(OBJDIR)
endif

# ---- C flags ----
CC = gcc
CFLAGS = -O3 -D_UF

# ---- Object list ----
# MPI-specific objects resolve to empty string when USE_MPI is not set,
# preserving compilation order without duplicating the full list.
ifeq ($(USE_MPI),1)
    MPI_INITFIN = $(OBJDIR)/Mpi_initfin.o
    MPI_UTILITY = $(OBJDIR)/Mpi_utility.o
    MPI_READ = $(OBJDIR)/Mpi_read.o
    MPI_SET = $(OBJDIR)/Mpi_set.o
    MPI_SOLVE = $(OBJDIR)/Mpi_solve.o
    MPI_WRITE = $(OBJDIR)/Mpi_write.o
endif

OBJECTS = \
$(OBJDIR)/Kind_module.o \
$(OBJDIR)/Constval_module.o \
$(OBJDIR)/Types_module.o \
$(MPI_INITFIN) \
$(OBJDIR)/Utility_module.o \
$(MPI_UTILITY) \
$(OBJDIR)/Initial_module.o \
$(MPI_READ) \
$(OBJDIR)/Read_module.o \
$(OBJDIR)/Open_file.o \
$(OBJDIR)/Read_input.o \
$(MPI_SET) \
$(OBJDIR)/Check_condition.o \
$(OBJDIR)/Set_cell.o \
$(OBJDIR)/Make_cell.o \
$(OBJDIR)/Set_condition.o \
$(OBJDIR)/Assign_calculation.o \
$(OBJDIR)/Prep_calculation.o \
$(OBJDIR)/Assign_boundary.o \
$(OBJDIR)/Calc_boundary.o \
$(OBJDIR)/Set_boundary.o \
$(OBJDIR)/Calc_parameter.o \
$(OBJDIR)/Allocate_solution.o \
$(MPI_SOLVE) \
$(OBJDIR)/Calc_function.o \
$(OBJDIR)/Make_amg_matrix.o \
$(OBJDIR)/Make_linearsystem.o \
$(OBJDIR)/Check_simulation.o \
$(OBJDIR)/Calc_simulation.o \
$(OBJDIR)/Linear_solution.o \
$(OBJDIR)/Allocate_output.o \
$(MPI_WRITE) \
$(OBJDIR)/Calc_output.o \
$(OBJDIR)/Write_module.o \
$(OBJDIR)/Time_module.o \
$(OBJDIR)/Calc_column.o \
$(OBJDIR)/Nonlinear_solution.o \
$(OBJDIR)/Write_output.o \
$(OBJDIR)/Msg.o

# ---- Build rules ----
.PHONY: all clean cleanobj FORCE

all: $(PROGRAM)

FORCE:

$(PROGRAM) : $(OBJECTS) FORCE
	@echo "$(FC) $(FFLAGS) -o $@ $(OBJECTS)"
	@$(FC) $(FFLAGS) -o $@ $(OBJECTS) $(REMARK_FILTER)

# Rebuild the objects when the compiler or the flags change (OBJDIR does not name them all)
BUILD_FLAGS = $(OBJDIR)/build_flags
BUILD_LINE = $(COMPILER) $(FC) $(FFLAGS) $(CPPFLAGS)
$(BUILD_FLAGS) : FORCE
	@mkdir -p $(@D)
	@echo "$(BUILD_LINE)" | cmp -s - $@ || echo "$(BUILD_LINE)" > $@

$(OBJDIR)/%.o : %.f90 $(BUILD_FLAGS)
	@mkdir -p $(@D)
	@echo "$(FC) $(FFLAGS) $(CPPFLAGS) -c $< -o $@"
	@$(FC) $(FFLAGS) $(CPPFLAGS) -c $< -o $@ $(REMARK_FILTER)

# Clean the object and module files and the executable
clean :
	-rm -rf ./obj_temp*
	-rm -rf $(PROGRAM)
	-rm -f *.mod

# Clean the object and module files
cleanobj :
	-rm -rf $(OBJDIR)
