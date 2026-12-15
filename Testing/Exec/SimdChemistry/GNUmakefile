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

# AMReX's SIMD support (AMReX_SIMD.H, vir-simd): one kernel,
# production_kernel.H, for CPU packs of cells (amrex::ParallelForSIMD) and
# GPU threads.
#   make MECH=drm19 VIR_SIMD=/path/to/vir-simd amrex && ./build/drm19/bench_amrex
#   make MECH=drm19 amrex-gpu && ./build/drm19/bench_amrex_gpu
VIR_SIMD ?= $(error set VIR_SIMD to a vir-simd checkout (header-only))
SIMD_DEFINES = $(AMREX_DEFINES) -DAMREX_USE_SIMD

.PHONY: amrex amrex-gpu
amrex: $(BUILD)/bench_amrex
amrex-gpu: $(BUILD)/bench_amrex_gpu

$(BUILD)/simd/AMReX_Config.H:
	mkdir -p $(BUILD)/simd
	python3 $(AMREX_HOME)/Tools/libamrex/mkconfig.py --defines="$(SIMD_DEFINES)" \
	  --comp=gnu --allow-different-compiler=TRUE > $@

$(BUILD)/mechanism_amrex.H: make_template.py $(BUILD)/mechanism.H
	python3 make_template.py $(BUILD)/mechanism.H $@ simd_math_amrex.H

$(BUILD)/bench_amrex: bench_amrex.cpp production_kernel.H simd_math_amrex.H \
                      $(BUILD)/mechanism_amrex.H $(BUILD)/simd/AMReX_Config.H
	$(CXX) $(CXXFLAGS) $(SIMD_DEFINES) -I. -I$(BUILD)/simd -I$(BUILD) \
	  -I$(PELE_PHYSICS_HOME)/Source -I$(AMREX_HOME)/Src/Base -I$(VIR_SIMD) $< -o $@ -lmvec

$(BUILD)/bench_amrex_gpu: bench_amrex_gpu.cu production_kernel.H simd_math_amrex.H \
                          $(BUILD)/mechanism_amrex.H $(BUILD)/gpu/AMReX_Config.H
	$(NVCC) $(NVCCFLAGS) $(GPU_DEFINES) -I. -I$(BUILD)/gpu -I$(BUILD) \
	  -I$(PELE_PHYSICS_HOME)/Source -I$(AMREX_HOME)/Src/Base $< -o $@ 2> $@.ptxas || (cat $@.ptxas; false)

# The reactor's right-hand side and Jacobian (chem_kernels.H) on the same
# templates.   make MECH=drm19 VIR_SIMD=... reactor reactor-gpu
.PHONY: reactor reactor-gpu
reactor: $(BUILD)/bench_reactor
reactor-gpu: $(BUILD)/bench_reactor_gpu

$(BUILD)/bench_reactor: bench_reactor.cpp chem_kernels.H reactor_data.H simd_math_amrex.H \
                        $(BUILD)/mechanism_amrex.H $(BUILD)/mechanism_arrays.H $(BUILD)/simd/AMReX_Config.H
	$(CXX) $(CXXFLAGS) $(SIMD_DEFINES) -I. -I$(BUILD)/simd -I$(BUILD) \
	  -I$(PELE_PHYSICS_HOME)/Source -I$(AMREX_HOME)/Src/Base -I$(VIR_SIMD) $< -o $@ -lmvec

$(BUILD)/bench_reactor_gpu: bench_reactor_gpu.cu chem_kernels.H reactor_data.H simd_math_amrex.H \
                            $(BUILD)/mechanism_amrex.H $(BUILD)/mechanism_arrays.H $(BUILD)/gpu/AMReX_Config.H
	$(NVCC) $(NVCCFLAGS) $(GPU_DEFINES) -I. -I$(BUILD)/gpu -I$(BUILD) \
	  -I$(PELE_PHYSICS_HOME)/Source -I$(AMREX_HOME)/Src/Base $< -o $@ 2> $@.ptxas || (cat $@.ptxas; false)

# CVODE with one cell per solve against several, scalar or on SIMD packs
# (bench_cvode.cpp).   make MECH=drm19 SUNDIALS=/path/to/install cvode
SUNDIALS ?= $(PELE_PHYSICS_HOME)/ThirdParty/INSTALL/gnu
.PHONY: cvode
cvode: $(BUILD)/bench_cvode

$(BUILD)/bench_cvode: bench_cvode.cpp cvode_kernels.H simd_math.H $(BUILD)/mechanism_simd.H \
                      $(BUILD)/AMReX_Config.H
	$(CXX) $(CXXFLAGS) $(AMREX_DEFINES) -I. -I$(BUILD) -I$(PELE_PHYSICS_HOME)/Source \
	  -I$(AMREX_HOME)/Src/Base -I$(SUNDIALS)/include $< -o $@ -L$(SUNDIALS)/lib \
	  -Wl,-rpath,$(SUNDIALS)/lib -lsundials_cvode -lsundials_nvecserial \
	  -lsundials_sunlinsoldense -lsundials_sunmatrixdense -lsundials_core -lmvec
