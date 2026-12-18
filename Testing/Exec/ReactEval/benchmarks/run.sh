#!/bin/bash
# Run the ReactEval benchmarks that build.sh built, and collect the results:
# for each mechanism and problem size, each solver integrates the same cells
# (ode.ndt steps of ode.dt, in one box: on GPUs one batch).
#
#   BACKEND  cuda (default) or cpu
#   MECHS    the mechanisms (default: drm19 grimech30 dodecane_lu NUIGalway
#            isooctane_lu)
#   SIZES    the boxes, nx x ny x nz (default on GPUs 16x16x16 32x32x32
#            64x64x64, on CPUs 8x8x16)
#   SOLVERS  the solvers, name:solve_type:precond_type:lu_layout (defaults
#            below); the first is the reference the others are compared with
#   NDT      the steps (default 30)
#   LAUNCH   what launches each run (default none; gpu.sbatch sets srun)
#   OUT      the results' directory (default results/<backend>-<date>)
#   KEEP     1 keeps the plotfiles (default: removed once compared)
#   ARGS     further inputs for every run, e.g. ode.verbose=2 (CVODE's
#            statistics, summed over the cells on CPUs)
#   PELE_BATCHED_EXP  TRUE runs build.sh's build of that name
#            (bin/<backend>-batched)
#
# Results: OUT/times.csv (one row per run and profiled region: exclusive
# time) and OUT/runs.csv (one row per run: status, total time, and the
# largest differences of the final state from the reference's: absolute over
# the species, relative over the species whose largest value is above
# MAJOR (default 1e-6: relative differences of trace species mean nothing),
# and absolute in temperature). Logs in OUT/logs.
set -uo pipefail

here=$(cd "$(dirname "$0")" && pwd)
BACKEND=${BACKEND:-cuda}
MECHS=${MECHS:-"drm19 grimech30 dodecane_lu NUIGalway isooctane_lu"}
NDT=${NDT:-30}
LAUNCH=${LAUNCH:-}
KEEP=${KEEP:-0}
MAJOR=${MAJOR:-1e-6}
variant=$BACKEND
[ "${PELE_BATCHED_EXP:-}" = TRUE ] && variant=$BACKEND-batched
bin="$here/bin/$variant"
if [ "$BACKEND" = cuda ]; then
  SIZES=${SIZES:-"16x16x16 32x32x32 64x64x64"}
  SOLVERS=${SOLVERS:-"cusolver:sparse_direct:: custom:custom_direct::interleaved custom_contiguous:custom_direct::contiguous gmres_cusparse:precGMRES:cuSparse_simplified_AJacobian: gmres_custom:precGMRES:custom_simplified_AJacobian:interleaved"}
else
  SIZES=${SIZES:-"8x8x16"}
  SOLVERS=${SOLVERS:-"dense:denseAJ_direct:: custom:custom_direct:: gmres_custom:precGMRES:custom_simplified_AJacobian:"}
fi
OUT=${OUT:-"$here/results/$variant-$(date +%Y%m%d-%H%M)"}
mkdir -p "$OUT/logs" "$OUT/plt"
[ -f "$bin/BUILD_INFO" ] || { echo "no build in $bin: run build.sh" >&2; exit 1; }
commit=$(sed -n 's/^commit=//p' "$bin/BUILD_INFO")
cp "$bin/BUILD_INFO" "$OUT/"
# nvidia-smi without the CUDA module's stub libraries (stubs/lib64 on
# LD_LIBRARY_PATH gives it the stub libnvidia-ml.so in place of the driver's)
no_stubs=$(printf '%s' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/stubs' | paste -sd: -)
{ hostname; LD_LIBRARY_PATH="$no_stubs" nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader 2>/dev/null; } > "$OUT/machine.txt"

fuel_of() {
  case "$1" in
    dodecane_lu*) echo NC12H26 ;;
    isooctane_lu*) echo IC8H18 ;;
    *) echo CH4 ;;
  esac
}

times="$OUT/times.csv"
runs="$OUT/runs.csv"
echo "commit,mechanism,size,cells,solver,region,calls,seconds" > "$times"
echo "commit,mechanism,size,cells,solver,status,total_seconds,species_abs_diff,major_species_rel_diff,major_species,temp_abs_diff" > "$runs"

for m in $MECHS; do
  exe="$bin/$m.ex"
  [ -x "$exe" ] || { echo "missing $exe" >&2; continue; }
  # NUM_SPECIES is NUM_GAS_SPECIES + NUM_SURFACE_SPECIES
  nspec=$(awk '/^#define NUM_(GAS|SURFACE)_SPECIES [0-9]+/ {n += $3} END {print n}'     "$here/../../../../Mechanisms/$m/mechanism.H")
  for size in $SIZES; do
    read -r nx ny nz <<< "${size//x/ }"
    cells=$((nx * ny * nz))
    mgs=$(printf '%s\n' "$nx" "$ny" "$nz" | sort -n | tail -1)
    ref=""
    for spec in $SOLVERS; do
      IFS=: read -r name solve precond layout <<< "$spec"
      tag="${m}_${size}_${name}"
      log="$OUT/logs/$tag.log"
      plt="$OUT/plt/$tag"
      opts=(chem_integrator=ReactorCvode "cvode.solve_type=$solve"
        "ncells=$nx $ny $nz" "max_grid_size=$mgs" "fuel_name=$(fuel_of "$m")"
        "ode.ndt=$NDT" "plotfile=$plt" ode.verbose=1 amrex.v=1)
      [ -n "$precond" ] && opts+=("cvode.precond_type=$precond")
      [ -n "$layout" ] && opts+=("cvode.lu_layout=$layout")
      # shellcheck disable=SC2206 # ARGS splits into inputs
      [ -n "${ARGS:-}" ] && opts+=($ARGS)
      echo "== $tag"
      (cd "$here/.." && $LAUNCH "$exe" inputs.3d_Array4 "${opts[@]}") > "$log" 2>&1
      code=$?
      status=ok
      [ $code -ne 0 ] && status="exit_$code"
      seen=$(grep -m1 -oE 'Number of species in mech is [0-9]+' "$log" | awk '{print $NF}')
      if [ "$status" = ok ] && [ "$seen" != "$nspec" ]; then
        status="wrong_mechanism_$seen"
      fi
      total=$(grep -m1 'TinyProfiler total time' "$log" | awk '{print $(NF)}')
      # the exclusive-time table: the first after its header
      awk -v pre="$commit,$m,$size,$cells,$name" '
        /Excl. Min/ && !done {inside = 1; next}
        inside && /^-+$/ {if (rows) {inside = 0; done = 1}; next}
        inside && NF >= 5 {printf "%s,%s,%s,%s\n", pre, $1, $2, $4; rows++}
      ' "$log" >> "$times"
      last=$(ls -d "$plt"0* 2>/dev/null | tail -1)
      diff=",,,"
      if [ "$status" = ok ] && [ -n "$last" ]; then
        if [ -z "$ref" ]; then
          ref="$last"
          diff="0,0,,0"
        else
          # fcompare: per variable, ||A - B|| and ||A - B|| / ||A||
          diff=$("$bin/fcompare.ex" "$ref" "$last" 2>&1 | awk -v major="$MAJOR" '
            $1 ~ /^SPEC/ && NF == 3 {
              if ($2 > a) a = $2
              if ($3 > 0 && $2 / $3 > major && $3 > r) {r = $3; v = $1}
            }
            $1 == "TEMP" {t = $2}
            END {printf "%s,%s,%s,%s", a + 0, r + 0, v, t}')
        fi
      fi
      echo "$commit,$m,$size,$cells,$name,$status,$total,$diff" >> "$runs"
    done
    if [ "$KEEP" != 1 ]; then
      rm -rf "$OUT"/plt/"${m}_${size}_"*
    fi
  done
done
echo "results in $OUT"
column -s, -t < "$runs"
