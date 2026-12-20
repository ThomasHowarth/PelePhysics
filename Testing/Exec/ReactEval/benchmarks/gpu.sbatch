#!/bin/bash
# The GPU benchmarks on one GPU of a Slurm node: build first (build.sh, on
# the login node), then
#   sbatch --account=<your account> gpu.sbatch
# run.sh's settings (MECHS, SIZES, SOLVERS, NDT) pass through the
# environment: sbatch --export=ALL,SIZES=32x32x32 ... So does PELE_MODULES,
# the modules to load, which must be those of the build.
#SBATCH --job-name=sparse-lu-bench
#SBATCH --partition=gpu
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --output=sparse-lu-bench-%j.out

cd "$SLURM_SUBMIT_DIR"
module purge
# the modules of the build (build.sh): CUDA no newer than the GPU nodes'
# driver supports (nvidia-smi's "CUDA Version"), else CUDA error 35
module load ${PELE_MODULES:-gompi/2025a CMake CUDA}
echo "$SLURM_NODELIST"
# The CUDA module puts its stub libraries (lib64/stubs: libcuda.so and
# libnvidia-ml.so for linking where there is no driver) on LD_LIBRARY_PATH.
# On the GPU node they would be loaded in place of the driver's ("CUDA driver
# is a stub library"), so drop them for the whole job: nothing needs them to
# run.
LD_LIBRARY_PATH=$(printf '%s' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/stubs' | paste -sd: -)
export LD_LIBRARY_PATH
nvidia-smi

if [ ! -f bin/cuda/BUILD_INFO ]; then
  echo "No build in bin/cuda: run ./build.sh on the login node first." >&2
  exit 1
fi

BACKEND=cuda LAUNCH="srun --ntasks=1 --cpu-bind=cores --gpu-bind=closest" ./run.sh
