# The sparse LU kernels of the custom CVODE solvers (Source/Reactions/
# SparseLU.H), one core: see main.cpp. Compiled for the build machine's
# instruction set (XTRA_CXXFLAGS), so that the packs of cells use its widest
# vectors: build on the machine, or the kind of node, it runs on.
PELE_PHYSICS_HOME    ?= ../../..

DIM          = 3
PRECISION    = DOUBLE
PROFILE      = FALSE
VERBOSE      = FALSE
DEBUG        = FALSE
TINY_PROFILE = FALSE
COMP	     = gnu
USE_MPI      = FALSE
USE_OMP      = FALSE
USE_CUDA     = FALSE
USE_HIP      = FALSE
USE_SYCL     = FALSE

ifeq ($(shell uname -m),x86_64)
  XTRA_CXXFLAGS ?= -march=native
else
  XTRA_CXXFLAGS ?= -mcpu=native
endif

Eos_Model       = Fuego
Chemistry_Model = drm19
Transport_Model = Simple

Bpack   := ./Make.package
Blocs   := .

include $(PELE_PHYSICS_HOME)/Testing/Exec/Make.PelePhysics
