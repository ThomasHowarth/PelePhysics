#!/bin/bash
# The CPU benchmarks on one core of a Slurm node, for each instruction set
# that build.sh built (TARGETS): the CPU solvers, and ReactorRodas with the
# target's packs of cells (SIMD) and one cell at a time. Build first, on the
# login node (-march is explicit, so the login node's CPU does not matter),
# with GCC and CMake loaded:
#   BACKEND=cpu TARGETS="avx512 avx2 sse2" ./build.sh
#   sbatch --account=<your account> cpu.sbatch
# run.sh's settings (MECHS, SIZES, SOLVERS, NDT) pass through the
# environment: sbatch --export=ALL,SIZES=8x8x8 ... So do TARGETS (default:
# those built) and PELE_MODULES, the modules to load, which must be those of
# the build.
#SBATCH --job-name=simd-bench
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --output=simd-bench-%j.out

cd "$SLURM_SUBMIT_DIR" || exit 1
module purge
module load ${PELE_MODULES:-GCC}
echo "$SLURM_NODELIST"
lscpu | grep 'Model name'
grep -q avx512f /proc/cpuinfo && echo "AVX-512: yes" || echo "AVX-512: no"

# the instruction sets built of avx512, avx2, sse2 and native
if [ -z "${TARGETS:-}" ]; then
  for t in avx512 avx2 sse2 native; do
    [ -f "bin/cpu-$t/BUILD_INFO" ] && TARGETS="${TARGETS:-}$t "
  done
fi
[ -n "${TARGETS:-}" ] || { echo "No CPU build: run BACKEND=cpu TARGETS=... ./build.sh first" >&2; exit 1; }

stamp=$(date +%Y%m%d-%H%M)
for t in $TARGETS; do
  echo "== $t"
  # one core, the whole node reserved (--exclusive) so that nothing shares
  # its caches or memory bandwidth
  BACKEND=cpu TARGET="$t" OUT="results/cpu-$t-$stamp" \
    LAUNCH="srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores" ./run.sh
done
