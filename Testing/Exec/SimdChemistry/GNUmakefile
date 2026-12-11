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
# make_arrays.py and CEPTR need Cantera (e.g. PYTHON="uv run --project
# ../../../Support/ceptr python")
PYTHON ?= python3
CXXFLAGS = -std=c++20 -O3 -march=$(ARCH)

.PHONY: all clean
all: $(BUILD)/bench

$(BUILD)/AMReX_Config.H:
	mkdir -p $(BUILD)
	python3 $(AMREX_HOME)/Tools/libamrex/mkconfig.py --defines="$(AMREX_DEFINES)" \
	  --comp=gnu --allow-different-compiler=TRUE > $@

# The mechanism regenerated with the current CEPTR: the committed one can lag
# it (constants), and the table form follows the current conversion
$(BUILD)/mechanism.H: $(PELE_PHYSICS_HOME)/Mechanisms/$(MECH)/mechanism.yaml
	mkdir -p $(BUILD)
	cp $< $(BUILD)/mechanism.yaml
	$(PYTHON) -m ceptr -f $(abspath $(BUILD))/mechanism.yaml

$(BUILD)/mechanism_simd.H: make_template.py $(BUILD)/mechanism.H
	python3 make_template.py $(BUILD)/mechanism.H $@

$(BUILD)/mechanism_arrays.H: make_arrays.py $(PELE_PHYSICS_HOME)/Mechanisms/$(MECH)/mechanism.yaml
	mkdir -p $(BUILD)
	$(PYTHON) make_arrays.py $(PELE_PHYSICS_HOME)/Mechanisms/$(MECH)/mechanism.yaml $@

$(BUILD)/bench: bench.cpp simd_math.H chem_arrays.H $(BUILD)/mechanism_simd.H \
                $(BUILD)/mechanism_arrays.H $(BUILD)/AMReX_Config.H
	$(CXX) $(CXXFLAGS) $(AMREX_DEFINES) -I. -I$(BUILD) -I$(PELE_PHYSICS_HOME)/Source \
	  -I$(AMREX_HOME)/Src/Base $< -o $@ -lmvec

clean:
	$(RM) -r build

# GPU: the generated productionRate against the table form, as loops and
# unrolled.   make MECH=drm19 gpu && ./build/drm19/bench_gpu_loops
NVCC = nvcc
CUDA_ARCH ?= native
GPU_DEFINES = -DAMREX_SPACEDIM=1 -DBL_SPACEDIM=1 -DAMREX_USE_DOUBLE -DBL_USE_DOUBLE \
              -DAMREX_USE_GPU -DAMREX_USE_CUDA -DAMREX_GPU_MAX_THREADS=256
NVCCFLAGS = -std=c++20 -O3 -arch=$(CUDA_ARCH) --expt-relaxed-constexpr \
            --expt-extended-lambda -Xptxas -v

.PHONY: gpu
gpu: $(BUILD)/bench_gpu_loops $(BUILD)/bench_gpu_unrolled

$(BUILD)/gpu/AMReX_Config.H:
	mkdir -p $(BUILD)/gpu
	python3 $(AMREX_HOME)/Tools/libamrex/mkconfig.py --defines="$(GPU_DEFINES)" \
	  --comp=gnu --allow-different-compiler=TRUE > $@

$(BUILD)/bench_gpu_%: bench_gpu.cu chem_arrays.H $(BUILD)/mechanism.H \
                      $(BUILD)/mechanism_arrays.H $(BUILD)/gpu/AMReX_Config.H
	$(NVCC) $(NVCCFLAGS) $(GPU_DEFINES) -DBENCH_UNROLL=$(if $(filter unrolled,$*),1,0) \
	  -I. -I$(BUILD)/gpu -I$(BUILD) -I$(PELE_PHYSICS_HOME)/Source -I$(AMREX_HOME)/Src/Base \
	  $< -o $@ 2> $@.ptxas || (cat $@.ptxas; false)
