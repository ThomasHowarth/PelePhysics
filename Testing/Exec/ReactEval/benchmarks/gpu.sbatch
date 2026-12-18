#!/bin/bash
# The GPU benchmarks on one GPU of a Slurm node: build first (build.sh, on
# the login node), then
#   sbatch --account=<your account> gpu.sbatch
# run.sh's settings (MECHS, SIZES, SOLVERS, NDT) pass through the
# environment: sbatch --export=ALL,SIZES=32x32x32 ...
#SBATCH --job-name=sparse-lu-bench
#SBATCH --partition=gpu
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --output=sparse-lu-bench-%j.out

cd "$SLURM_SUBMIT_DIR"
module purge
module load gompi/2025a CMake CUDA
echo "$SLURM_NODELIST"
# without the CUDA module's stub libraries, which nvidia-smi would load in
# place of the driver's
LD_LIBRARY_PATH=$(printf '%s' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/stubs' | paste -sd: -) nvidia-smi

if [ ! -f bin/cuda/BUILD_INFO ]; then
  echo "No build in bin/cuda: run ./build.sh on the login node first." >&2
  exit 1
fi

BACKEND=cuda LAUNCH="srun --ntasks=1 --cpu-bind=cores --gpu-bind=closest" ./run.sh
