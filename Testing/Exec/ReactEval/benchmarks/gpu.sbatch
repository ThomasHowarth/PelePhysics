#!/bin/bash
# The GPU benchmarks on one GPU of a Slurm node: build first (build.sh, on
# the login node), then
#   sbatch --account=<your account> gpu.sbatch
# run.sh's settings (MECHS, SIZES, SOLVERS, NDT) pass through the
# environment: sbatch --export=ALL,SIZES=32x32x32 ... So does PELE_MODULES,
# the modules to load, which must be those of the build (default:
# gompi/2025a CMake CUDA/12.8.0, on the login node before build.sh).
#
# MODE=node: every GPU of the node, one MPI rank each, built with
#   BACKEND=cuda MPI=TRUE ./build.sh
#   sbatch --gres=gpu:4 --ntasks-per-node=4 --export=ALL,MODE=node gpu.sbatch
# Each rank gets the cells of the one-GPU run at BOX^3 (default 64): the
# domain is that box repeated along x and z (ReactEval's state varies along y
# only), in boxes of BOX^3, one a rank (128x64x128 for 4 ranks); so the time
# over the one-GPU run's is the node's efficiency. AMReX gives each rank its
# own GPU (by its rank on the node).
#SBATCH --job-name=sparse-lu-bench
#SBATCH --partition=gpu
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --output=sparse-lu-bench-%j.out

cd "$SLURM_SUBMIT_DIR" || exit 1
module purge
# the modules of the build (build.sh): CUDA no newer than the GPU nodes'
# driver supports (nvidia-smi's "CUDA Version"), else CUDA error 35
module load ${PELE_MODULES:-gompi/2025a CMake CUDA/12.8.0}
echo "$SLURM_NODELIST"
# The CUDA module puts its stub libraries (lib64/stubs: libcuda.so and
# libnvidia-ml.so for linking where there is no driver) on LD_LIBRARY_PATH.
# On the GPU node they would be loaded in place of the driver's ("CUDA driver
# is a stub library"), so drop them for the whole job: nothing needs them to
# run.
LD_LIBRARY_PATH=$(printf '%s' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/stubs' | paste -sd: -)
export LD_LIBRARY_PATH
nvidia-smi

MODE=${MODE:-gpu}
case $MODE in
  gpu) variant=cuda ;;
  node)
    export MPI=TRUE
    variant=cuda-mpi
    ;;
  *) echo "MODE is gpu or node" >&2; exit 1 ;;
esac
if [ ! -f "bin/$variant/BUILD_INFO" ]; then
  echo "No build in bin/$variant: run ./build.sh on the login node first." >&2
  exit 1
fi

if [ "$MODE" = gpu ]; then
  BACKEND=cuda LAUNCH="srun --ntasks=1 --cpu-bind=cores --gpu-bind=closest" ./run.sh
else
  ranks=${SLURM_NTASKS:-1}
  box=${BOX:-64}
  # ranks boxes, a along x and b along z
  a=1
  while [ $((4 * a * a)) -le "$ranks" ] && [ $((ranks % (2 * a))) -eq 0 ]; do
    a=$((2 * a))
  done
  b=$((ranks / a))
  [ $((a * b)) -eq "$ranks" ] || { echo "ranks ($ranks) do not factor" >&2; exit 1; }
  export SIZES=${SIZES:-"$((box * a))x${box}x$((box * b))"} MGS=${MGS:-$box} TIME=0
  echo "node: $ranks ranks, one GPU each, cells $SIZES in boxes of $MGS"
  BACKEND=cuda OUT="results/cuda-node$ranks-$(date +%Y%m%d-%H%M)" \
    LAUNCH="srun --ntasks=$ranks --cpu-bind=cores" ./run.sh
fi
