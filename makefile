# Advanced Makefile for ifort with Release and Debug modes

# Compiler and Target
FC = mpiifort
TARGET = per_k_mpi_test
SRC = Dielectric_k_mpi_test.f90

# Paths
FFTW_DIR = /public1/home/jingchao/fftw/1
FFTW_INCLUDE = -I$(FFTW_DIR)/include
FFTW_LIB_PATH = -L$(FFTW_DIR)/lib
FFTW_LIBS = -lfftw3

# --- Compilation Flags ---

# Release (performance) flags
REL_FLAGS = -O3 -xHost -ipo -fp-model fast=2

# Debug flags
# -g: Generate debugging symbols.
# -O0: Disable optimizations.
# -check all: Enable all runtime checks (bounds, pointers, etc.).
# -traceback: Print call stack on error.
# -fpe0: Trap on floating-point exceptions.
DBG_FLAGS = -g -O0 -check all -traceback -fpe0

# Default to Release mode
FFLAGS ?= $(REL_FLAGS)

# --- Targets ---

# Default target
all: release

# Explicit target for release build
release: FFLAGS = $(REL_FLAGS)
release: $(TARGET)

# Explicit target for debug build
debug: FFLAGS = $(DBG_FLAGS)
debug: $(TARGET)

# The main compilation and linking rule
$(TARGET): $(SRC)
	@echo "--- Compiling with flags: $(FFLAGS) ---"
	$(FC) $(FFLAGS) -o $(TARGET) $(SRC) $(FFTW_INCLUDE) $(FFTW_LIB_PATH) $(FFTW_LIBS)

# Rule to clean up the directory
clean:
	@echo "--- Cleaning up ---"
	rm -f $(TARGET) *.o *.mod

# Phony targets
.PHONY: all clean release debug
