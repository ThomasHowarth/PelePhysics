#!/bin/bash
# Build ReactEval for the benchmarks, one executable per mechanism and vector
# order, and AMReX's fcompare. Run from anywhere, with the compilers and
# CMake loaded. On the cluster, the modules the jobs load:
#   CPU: module load gompi/2025a CMake
#   GPU: module load gompi/2025a CMake CUDA/12.8.0
#
#   BACKEND    cuda (default) or cpu
#   CUDA_ARCH  CUDA's compute capability (default 89: L40S; 90: H100)
#   COMP       the host compiler: gnu (default) or llvm
#   MECHS      the mechanisms (default: those of run.sh), in the backend's
#              order of CVODE's vectors: cy (species first) on GPUs, yc
#              (cell first) on CPUs
#   MECHS_YC   GPUs: the mechanisms also built in yc, which cuSolver and
#              cuSparse need (default: drm19 grimech30 dodecane_lu; cuSolver
#              runs out of memory on the others)
#   MECHS_CY   CPUs: the mechanisms also built in cy (default: none)
#   JOBS       parallel compiles (default 8)
#   PELE_BATCHED_EXP  TRUE: productionRate's exps of T evaluated together on
#              CPUs (Source/PackMath.H); built apart, as bin/$BACKEND-batched
#   TARGETS    CPUs: the instruction sets to build for, each apart, as
#              bin/cpu-<target> (default: none, the compiler's default
#              target, as bin/cpu). The packs of cells (ReactorRodas,
#              Source/PackMath.H) take the widest registers: avx512 (8
#              lanes: -march=$MARCH), avx2 (4: -march=$MARCH -mno-avx512f),
#              sse2 (2: x86-64's baseline), native (-march=native)
#   MARCH      the CPU of avx512 and avx2 (default znver4: AMD Zen 4, e.g.
#              EPYC 9004)
#   MPI        TRUE: with MPI (all of a node's cores: cpu.sbatch's node
#              mode); built apart, as bin/<variant>-mpi
#   OMP        TRUE: with OpenMP too; built apart, as bin/<variant>-omp
#
# One CMake build (build/<variant>) for all of them: AMReX and SUNDIALS are
# compiled once (PELE_BENCH_CY and PELE_BENCH_YC of PelePhysics' CMake). It
# prints its progress: the share of the build done and the time taken. The
# executables go to bin/<variant>/<mechanism>-<order>.ex, with BUILD_INFO
# (the commit and options), which run.sh writes into its results; the
# build's output to bin/<variant>/build.log.
#
# ./build.sh clean removes the backend's build and executables. A change of
# compiler, CUDA, CMake or options since the last build (other modules
# loaded) is seen, and the build starts from clean.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
# several instruction sets: one build each
if [ -n "${TARGETS:-}" ] && [ -z "${TARGET:-}" ]; then
  for t in $TARGETS; do
    TARGET=$t "$0" "$@"
  done
  exit 0
fi
BACKEND=${BACKEND:-cuda}
CUDA_ARCH=${CUDA_ARCH:-89}
COMP=${COMP:-gnu}
MECHS=${MECHS:-"drm19 grimech30 dodecane_lu NUIGalway isooctane_lu"}
JOBS=${JOBS:-8}
case "$COMP" in
  gnu) cc=gcc cxx=g++ ;;
  llvm) cc=clang cxx=clang++ ;;
  *) echo "COMP must be gnu or llvm" >&2; exit 1 ;;
esac
args=(-DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$cc" -DCMAKE_CXX_COMPILER="$cxx"
  -DPELE_DIM=3 -DPELE_ENABLE_TINY_PROFILE=ON)
case "$BACKEND" in
  cuda)
    cy=$MECHS
    yc=${MECHS_YC-"drm19 grimech30 dodecane_lu"}
    args+=(-DPELE_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES="$CUDA_ARCH"
      -DCMAKE_CUDA_HOST_COMPILER="$cxx")
    ;;
  cpu)
    yc=$MECHS
    cy=${MECHS_CY:-}
    ;;
  *) echo "BACKEND must be cuda or cpu" >&2; exit 1 ;;
esac
variant=$BACKEND
if [ -n "${TARGET:-}" ]; then
  [ "$BACKEND" = cpu ] || { echo "TARGETS are for BACKEND=cpu" >&2; exit 1; }
  MARCH=${MARCH:-znver4}
  case "$TARGET" in
    avx512) flags="-march=$MARCH" ;;
    avx2) flags="-march=$MARCH -mno-avx512f" ;;
    sse2) flags="" ;;
    native) flags="-march=native" ;;
    *) echo "TARGETS: avx512, avx2, sse2 or native, not $TARGET" >&2; exit 1 ;;
  esac
  args+=(-DCMAKE_CXX_FLAGS="$flags")
  variant=$BACKEND-$TARGET
fi
if [ "${PELE_BATCHED_EXP:-}" = TRUE ]; then
  args+=(-DPELE_BENCH_DEFINITIONS=PELE_BATCHED_EXP)
  variant=$variant-batched
fi
if [ "${MPI:-}" = TRUE ]; then
  args+=(-DPELE_ENABLE_MPI=ON)
  variant=$variant-mpi
fi
if [ "${OMP:-}" = TRUE ]; then
  args+=(-DPELE_ENABLE_OPENMP=ON)
  variant=$variant-omp
fi
out="$here/bin/$variant"
tree="$here/build/$variant"
if [ "${1:-}" = clean ]; then
  rm -rf "$tree" "$out"
  echo "Removed the $variant build"
  exit 0
fi
# CMake's lists
args+=(-DPELE_BENCH_CY="${cy// /;}" -DPELE_BENCH_YC="${yc// /;}")
if command -v ninja > /dev/null; then
  args+=(-G Ninja)
fi
mkdir -p "$out"
log="$out/build.log"
start=$SECONDS

# The toolchain and options this build is configured with: a build tree of
# others (other modules loaded since: CMake keeps the compilers it found
# first) is removed, so that objects and libraries of two compilers do not
# meet at the link (e.g. "undefined reference to __cxa_call_terminate")
toolchain() {
  # not the mechanisms: those only add targets
  printf '%s\n' "${args[@]}" | grep -v '^-DPELE_BENCH_\(CY\|YC\)='
  for c in "$cc" "$cxx" cmake; do
    command -v "$c"
    "$c" --version 2> /dev/null | head -1
  done
  if [ "$BACKEND" = cuda ]; then
    command -v nvcc
    nvcc --version 2> /dev/null | tail -1
  fi
  command -v ld
}
stamp="$tree/pele-bench-toolchain"
if [ -d "$tree" ] && ! toolchain | cmp -s - "$stamp"; then
  echo "== the toolchain or options changed: building $variant from clean"
  rm -rf "$tree"
fi

# The build's output to the log; to the terminal, a line each time the share
# done passes a whole percent (Ninja's [done/total], Make's [ n%]), with the
# time taken and what is being built
progress() {
  local last=-1 pct name line
  local re_ninja='^\[([0-9]+)/([0-9]+)\] (.*)$' re_make='^\[ *([0-9]+)%\] (.*)$'
  while IFS= read -r line; do
    printf '%s\n' "$line" >> "$log"
    if [[ $line =~ $re_ninja ]]; then
      pct=$((100 * BASH_REMATCH[1] / BASH_REMATCH[2]))
      name=${BASH_REMATCH[3]}
    elif [[ $line =~ $re_make ]]; then
      pct=${BASH_REMATCH[1]}
      name=${BASH_REMATCH[2]}
    else
      continue
    fi
    if [ "$pct" -gt "$last" ]; then
      last=$pct
      name=${name##*/}
      printf '  %3d%%  %3dm%02ds  %s\n' "$pct" $(((SECONDS - start) / 60)) \
        $(((SECONDS - start) % 60)) "${name:0:60}"
    fi
  done
}

echo "== configure ($variant): cy: ${cy:-none}; yc: ${yc:-none}"
cmake -S "$here/../../../.." -B "$tree" "${args[@]}" > "$log" 2>&1 ||
  { tail -30 "$log"; exit 1; }
toolchain > "$stamp"
echo "== build, $JOBS jobs (output in $log)"
if ! cmake --build "$tree" --parallel "$JOBS" --target pele-bench 2>&1 | progress; then
  echo "build failed: the end of $log" >&2
  tail -30 "$log" >&2
  exit 1
fi
for m in $cy; do cp "$tree/Testing/Exec/ReactEval/ReactEval-$m-cy" "$out/$m-cy.ex"; done
for m in $yc; do cp "$tree/Testing/Exec/ReactEval/ReactEval-$m-yc" "$out/$m-yc.ex"; done
cp "$tree/Submodules/amrex/Tools/Plotfile/amrex_fcompare" "$out/fcompare.ex"
cd "$here"
{
  echo "commit=$(git rev-parse --short HEAD)$(git diff --quiet HEAD -- ../../../../Source ../../../../Mechanisms || echo -dirty)"
  echo "backend=$BACKEND"
  echo "batched_exp=${PELE_BATCHED_EXP:-FALSE}"
  echo "mpi=${MPI:-FALSE}"
  echo "omp=${OMP:-FALSE}"
  [ "$BACKEND" = cuda ] && echo "cuda_arch=$CUDA_ARCH"
  echo "comp=$COMP"
  [ -n "${TARGET:-}" ] && echo "target=$TARGET (${flags:-default flags})"
  echo "cy=$cy"
  echo "yc=$yc"
  echo "built=$(date -u +%Y-%m-%dT%H:%MZ)"
} > "$out/BUILD_INFO"
echo "built in $out ($(((SECONDS - start) / 60))m$(((SECONDS - start) % 60))s)"
