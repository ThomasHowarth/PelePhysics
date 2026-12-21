#!/bin/bash
# Build ReactEval for the benchmarks, one executable per mechanism, and AMReX's
# fcompare. Run from anywhere, with the compilers loaded (on the GPU cluster:
# module load gompi/2025a CMake CUDA).
#
#   BACKEND    cuda (default) or cpu
#   CUDA_ARCH  CUDA's compute capability (default 89: L40S; 90: H100)
#   COMP       the host compiler, AMReX's name for it (default gnu)
#   MECHS      the mechanisms (default: those of run.sh)
#   JOBS       make's parallel jobs (default 8)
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
#
# The executables go to bin/$BACKEND/<mechanism>.ex, with BUILD_INFO (the
# commit and options), which run.sh writes into its results.
#
# ./build.sh clean removes the backend's build: SUNDIALS, the build
# directories and the executables. Needed after a change of compiler or
# CUDA, which make does not see.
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

case "$BACKEND" in
  cuda) args=(COMP="$COMP" USE_CUDA=TRUE CUDA_ARCH="$CUDA_ARCH") ;;
  cpu) args=(COMP="$COMP") ;;
  *) echo "BACKEND must be cuda or cpu" >&2; exit 1 ;;
esac
# TINY_PROFILE gives the times run.sh reads
args+=(DIM=3 TINY_PROFILE=TRUE)
# CVODE's vector orders to build, each mechanism once for each (<mech>-<order>
# .ex): cy (species first, GPUs' default; the CEPTR solvers and GMRES) and yc
# (cell first, CPUs' default; every solver). On GPUs both by default, so that
# run.sh compares them and runs cuSolver; on CPUs yc, cy to test it there
if [ "$BACKEND" = cpu ]; then
  ORDERS=${ORDERS:-yc}
else
  ORDERS=${ORDERS:-"cy yc"}
fi
order_args() {
  case "$1:$BACKEND" in
    yc:cpu | cy:cuda) ;;
    yc:*) echo PELE_CVODE_FORCE_YCORDER=TRUE ;;
    cy:*) echo PELE_CVODE_CYORDER=TRUE ;;
    *) echo "ORDERS: cy or yc, not $1" >&2; exit 1 ;;
  esac
}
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
  args+=(XTRA_CXXFLAGS="$flags")
  variant=$BACKEND-$TARGET
fi
if [ "${PELE_BATCHED_EXP:-}" = TRUE ]; then
  args+=(PELE_BATCHED_EXP=TRUE)
  variant=$variant-batched
fi

out="$here/bin/$variant"
cd "$here/.."

if [ "${1:-}" = clean ]; then
  make TPLrealclean "${args[@]}" > /dev/null
  rm -rf tmp_bench_"${variant}"_* "$out"
  echo "Removed the $BACKEND build"
  exit 0
fi
mkdir -p "$out"

echo "== SUNDIALS"
make TPL "${args[@]}" -j"$JOBS" > "$out/tpl.log" 2>&1 || { tail -30 "$out/tpl.log"; exit 1; }

for m in $MECHS; do
  for order in $ORDERS; do
    echo "== $m ($order)"
    oargs=$(order_args "$order") || exit 1
    # one build directory per mechanism, backend and order: make does not
    # rebuild the mechanism when only Chemistry_Model changes
    rm -f Pele3d.*.ex
    # shellcheck disable=SC2086 # oargs is empty or one argument
    make -j"$JOBS" "${args[@]}" $oargs Chemistry_Model="$m" \
      TMP_BUILD_DIR="tmp_bench_${variant}_${m}_$order" \
      > "$out/build_${m}_$order.log" 2>&1 || { tail -30 "$out/build_${m}_$order.log"; exit 1; }
    cp "$(ls -t Pele3d.*.ex | head -1)" "$out/$m-$order.ex"
  done
done

echo "== fcompare"
(cd ../../../Submodules/amrex/Tools/Plotfile &&
  make -j"$JOBS" programs=fcompare DIM=3 COMP="$COMP" USE_CUDA=FALSE USE_MPI=FALSE \
    > "$out/fcompare.log" 2>&1) || { tail -30 "$out/fcompare.log"; exit 1; }
cp "$(ls -t ../../../Submodules/amrex/Tools/Plotfile/fcompare.*.ex | head -1)" "$out/fcompare.ex"

{
  echo "commit=$(git rev-parse --short HEAD)$(git diff --quiet HEAD -- ../../../Source ../../../Mechanisms || echo -dirty)"
  echo "backend=$BACKEND"
  echo "batched_exp=${PELE_BATCHED_EXP:-FALSE}"
  [ "$BACKEND" = cuda ] && echo "cuda_arch=$CUDA_ARCH"
  echo "comp=$COMP"
  [ -n "${TARGET:-}" ] && echo "target=$TARGET (${flags:-default flags})"
  echo "orders=$ORDERS"
  echo "built=$(date -u +%Y-%m-%dT%H:%MZ)"
} > "$out/BUILD_INFO"
echo "built in $out"
