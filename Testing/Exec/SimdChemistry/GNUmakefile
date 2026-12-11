# SIMD chemistry prototype: templates a generated mechanism's gibbs and
# productionRate over the value type and benchmarks them on packs of cells
# against the generated scalar code.
#
#   make MECH=drm19 [ARCH=native|x86-64-v3] && ./build/drm19/bench
#
# Needs GCC (libstdc++'s <experimental/simd>) and glibc's libmvec.

MECH ?= drm19
ARCH ?= native
PELE_PHYSICS_HOME := $(abspath ../../..)
AMREX_HOME = $(PELE_PHYSICS_HOME)/Submodules/amrex
BUILD = build/$(MECH)
AMREX_DEFINES = -DAMREX_SPACEDIM=1 -DBL_SPACEDIM=1 -DAMREX_USE_DOUBLE \
                -DBL_USE_DOUBLE -DAMREX_GPU_MAX_THREADS=0
CXX = g++
CXXFLAGS = -std=c++20 -O3 -march=$(ARCH)

.PHONY: all clean
all: $(BUILD)/bench

$(BUILD)/AMReX_Config.H:
	mkdir -p $(BUILD)
	python3 $(AMREX_HOME)/Tools/libamrex/mkconfig.py --defines="$(AMREX_DEFINES)" \
	  --comp=gnu --allow-different-compiler=TRUE > $@

$(BUILD)/mechanism_simd.H: make_template.py $(PELE_PHYSICS_HOME)/Mechanisms/$(MECH)/mechanism.H
	mkdir -p $(BUILD)
	python3 make_template.py $(PELE_PHYSICS_HOME)/Mechanisms/$(MECH)/mechanism.H $@

$(BUILD)/bench: bench.cpp simd_math.H $(BUILD)/mechanism_simd.H $(BUILD)/AMReX_Config.H
	$(CXX) $(CXXFLAGS) $(AMREX_DEFINES) -I. -I$(BUILD) \
	  -I$(PELE_PHYSICS_HOME)/Mechanisms/$(MECH) -I$(PELE_PHYSICS_HOME)/Source \
	  -I$(AMREX_HOME)/Src/Base $< -o $@ -lmvec

clean:
	$(RM) -r build
