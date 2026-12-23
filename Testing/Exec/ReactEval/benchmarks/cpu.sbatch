#!/bin/bash
# The CPU benchmarks on one core of a Slurm node, for each instruction set
# that build.sh built (TARGETS): the CPU solvers, and ReactorRodas with the
# target's packs of cells (SIMD) and one cell at a time. Build first, on the
# login node (-march is explicit, so the login node's CPU does not matter),
# with GCC and CMake loaded:
#   BACKEND=cpu TARGETS="avx512 avx2 sse2" ./build.sh
#   sbatch --account=<your account> cpu.sbatch
#
# MODE=node: all of the node's cores, over MPI (and OpenMP with
# --cpus-per-task above 1), for each target: built with
#   BACKEND=cpu MPI=TRUE TARGETS="avx512 avx2 sse2" ./build.sh   (OMP=TRUE too
#   for threads), then
#   sbatch --ntasks-per-node=64 --export=ALL,MODE=node cpu.sbatch
#   sbatch --ntasks-per-node=8 --cpus-per-task=8 --export=ALL,MODE=node cpu.sbatch
# Each rank gets the same cells as the one-core run: the domain is that of
# the one-core run (8x8x16, whose state varies along y only) repeated along x
# and z, ranks x 1024 cells (64x8x128 for 64 ranks), in boxes of 8^3, two a
# rank; so the time over the one-core run's is the node's per-core
# efficiency.
# run.sh's settings (MECHS, SIZES, SOLVERS, NDT) pass through the
# environment: sbatch --export=ALL,SIZES=8x8x8 ... So do TARGETS (default:
# those built) and PELE_MODULES, the modules to load, which must be those of
# the build (default: gompi/2025a CMake, on the login node before build.sh).
#SBATCH --job-name=simd-bench
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --output=simd-bench-%j.out

cd "$SLURM_SUBMIT_DIR" || exit 1
module purge
module load ${PELE_MODULES:-gompi/2025a CMake}
echo "$SLURM_NODELIST"
lscpu | grep 'Model name'
grep -q avx512f /proc/cpuinfo && echo "AVX-512: yes" || echo "AVX-512: no"

MODE=${MODE:-core}
ranks=${SLURM_NTASKS:-1}
threads=${SLURM_CPUS_PER_TASK:-1}
case $MODE in
  core) suffix="" ;;
  node)
    # the builds with MPI (and OpenMP for threads)
    export MPI=TRUE
    suffix=-mpi
    if [ "$threads" -gt 1 ]; then
      export OMP=TRUE
      suffix=$suffix-omp
    fi
    ;;
  *) echo "MODE is core or node" >&2; exit 1 ;;
esac

# the instruction sets built of avx512, avx2, sse2 and native
if [ -z "${TARGETS:-}" ]; then
  for t in avx512 avx2 sse2 native; do
    [ -f "bin/cpu-$t$suffix/BUILD_INFO" ] && TARGETS="${TARGETS:-}$t "
  done
fi
[ -n "${TARGETS:-}" ] || { echo "No CPU build (bin/cpu-<target>$suffix): run build.sh first" >&2; exit 1; }

stamp=$(date +%Y%m%d-%H%M)
if [ "$MODE" = node ]; then
  # 1024 cells a core, as the one-core run's 8x8x16, repeated a times along x
  # and b along z (a b = the cores), in boxes of 8^3
  cores=$((ranks * threads))
  a=1
  while [ $((4 * a * a)) -le "$cores" ] && [ $((cores % (2 * a))) -eq 0 ]; do
    a=$((2 * a))
  done
  b=$((cores / a))
  [ $((a * b)) -eq "$cores" ] || { echo "cores ($cores) do not factor" >&2; exit 1; }
  export SIZES=${SIZES:-"$((8 * a))x8x$((16 * b))"} MGS=${MGS:-8} TIME=0
  export OMP_NUM_THREADS=$threads OMP_PROC_BIND=close OMP_PLACES=cores
  echo "node: $ranks ranks x $threads threads, cells $SIZES in boxes of $MGS"
fi
for t in $TARGETS; do
  echo "== $t"
  if [ "$MODE" = core ]; then
    # one core, the whole node reserved (--exclusive) so that nothing shares
    # its caches or memory bandwidth
    BACKEND=cpu TARGET="$t" OUT="results/cpu-$t-$stamp" \
      LAUNCH="srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores" ./run.sh
  else
    BACKEND=cpu TARGET="$t" OUT="results/cpu-$t-node${ranks}x$threads-$stamp" \
      LAUNCH="srun --ntasks=$ranks --cpus-per-task=$threads --cpu-bind=cores" ./run.sh
  fi
done
