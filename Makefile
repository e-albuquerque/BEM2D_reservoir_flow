# Makefile for Extended 2D Transient BEM Solver (DCC_MODERN + FLOW2DB)

FC = gfortran
FFLAGS = -O2 -fopenmp -fdefault-real-8 -Wall -Wextra
LIBS = -llapack -lblas

ifeq ($(OS),Windows_NT)
    TARGET = dcc_modern.exe
    LDFLAGS = -fopenmp -static
    RM = cmd /C del /Q /F
    # Capture system Python BEFORE prepending MSYS2 UCRT64 bin (avoids masking numpy/gmsh/meshio)
    PYTHON := $(firstword $(shell where python 2>nul))
    PATH := C:\msys64\ucrt64\bin;$(PATH)
else
    TARGET = dcc_modern
    LDFLAGS = -fopenmp
    RM = rm -f
    PYTHON ?= python3
endif

OBJS = data_mod.o solver_mod.o assembly_mod.o io_mod.o main.o

all: $(TARGET)

$(TARGET): $(OBJS)
	$(FC) $(LDFLAGS) -o $@ $(OBJS) $(LIBS)

data_mod.o: data_mod.f90
	$(FC) $(FFLAGS) -c $< -o $@

solver_mod.o: solver_mod.f90 data_mod.o
	$(FC) $(FFLAGS) -c $< -o $@

assembly_mod.o: assembly_mod.f90 data_mod.o solver_mod.o
	$(FC) $(FFLAGS) -c $< -o $@

io_mod.o: io_mod.f90 data_mod.o
	$(FC) $(FFLAGS) -c $< -o $@

main.o: main.f90 data_mod.o assembly_mod.o io_mod.o solver_mod.o
	$(FC) $(FFLAGS) -c $< -o $@

# Convenience end-to-end target: mingw32-make run PROB=4
PROB ?= 1
run: $(TARGET)
	"$(PYTHON)" preproc.py --problem $(PROB)
	.$(if $(filter Windows_NT,$(OS)),\,/)$(TARGET)
	"$(PYTHON)" posproc.py --problem $(PROB)

clean:
ifeq ($(OS),Windows_NT)
	-cmd /C del /Q /F *.o *.mod $(TARGET) 2>nul
else
	$(RM) *.o *.mod $(TARGET)
endif

.PHONY: all run clean
