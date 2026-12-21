#!/bin/bash
# Run the ReactEval benchmarks that build.sh built, and collect the results:
# for each mechanism and problem size, each solver integrates the same cells
# (ode.ndt steps of ode.dt, in one box: on GPUs one batch).
#
#   BACKEND  cuda (default) or cpu
#   MECHS    the mechanisms (default: drm19 grimech30 dodecane_lu NUIGalway
#            isooctane_lu)
#   SIZES    the domains, nx x ny x nz (default on GPUs 16x16x16 32x32x32
#            64x64x64, on CPUs 8x8x16)
#   MGS      the boxes' largest side (max_grid_size; default: the domain's,
#            one box). Over MPI each rank integrates its boxes
#   MPI, OMP TRUE runs build.sh's build of that name (bin/<variant>-mpi,
#            -omp)
#   TIME     0: no peak resident memory (/usr/bin/time; over MPI each rank
#            would write it)
#   SOLVERS  the solvers, name:input=value,input=value,... (defaults below):
#            ReactEval's inputs for each, chem_integrator=ReactorCvode where
#            none is given. The first is the reference the others are
#            compared with. A name ending in _yc or _cy runs the build of
#            that vector order (build.sh's MECHS_YC, MECHS_CY), any other the backend's
#            default: cy on GPUs, yc on CPUs
#   NDT      the steps (default 30)
#   LAUNCH   what launches each run (default none; gpu.sbatch sets srun)
#   OUT      the results' directory (default results/<backend>-<date>)
#   KEEP     1 keeps the plotfiles (default: removed once compared)
#   ARGS     further inputs for every run, e.g. ode.verbose=2 (CVODE's
#            statistics, summed over the cells on CPUs)
#   PELE_BATCHED_EXP  TRUE runs build.sh's build of that name
#            (bin/<backend>-batched)
#   TARGET   CPUs: runs build.sh's build for that instruction set
#            (bin/cpu-<target>)
#
# Results: OUT/times.csv (one row per run and profiled region: exclusive
# time) and OUT/runs.csv (one row per run: status, total time, the steps
# summed over the calls (CVODE on GPUs: the batch's; CVODE on CPUs and
# ReactorRodas: the mean and the largest a cell), the largest differences
# of the final state from the reference's: absolute over the species,
# relative over the species whose largest value is above MAJOR (default
# 1e-6: relative differences of trace species mean nothing), and absolute
# in temperature; then the memory: the device memory of the reactor's
# profiled regions (TinyProfiler's "Device Memory Usage", the largest each
# held, summed: GPUs; MiB), and the process's peak resident memory (MiB,
# from /usr/bin/time where it has it)). Logs in OUT/logs.
set -uo pipefail

here=$(cd "$(dirname "$0")" && pwd)
BACKEND=${BACKEND:-cuda}
MECHS=${MECHS:-"drm19 grimech30 dodecane_lu NUIGalway isooctane_lu"}
NDT=${NDT:-30}
LAUNCH=${LAUNCH:-}
KEEP=${KEEP:-0}
MAJOR=${MAJOR:-1e-6}
variant=$BACKEND
[ -n "${TARGET:-}" ] && variant=$BACKEND-$TARGET
[ "${PELE_BATCHED_EXP:-}" = TRUE ] && variant=$variant-batched
[ "${MPI:-}" = TRUE ] && variant=$variant-mpi
[ "${OMP:-}" = TRUE ] && variant=$variant-omp
bin="$here/bin/$variant"
cv=chem_integrator=ReactorCvode
ro=chem_integrator=ReactorRodas
if [ "$BACKEND" = cuda ]; then
  SIZES=${SIZES:-"16x16x16 32x32x32 64x64x64"}
  default_order=cy
  SOLVERS=${SOLVERS:-"cusolver_yc:$cv,cvode.solve_type=sparse_direct
    ceptr:$cv,cvode.solve_type=ceptr_direct
    ceptr_yc:$cv,cvode.solve_type=ceptr_direct
    gmres_cusparse_yc:$cv,cvode.solve_type=precGMRES,cvode.precond_type=cuSparse_simplified_AJacobian
    gmres_ceptr:$cv,cvode.solve_type=precGMRES,cvode.precond_type=ceptr_simplified_AJacobian
    gmres_ceptr_yc:$cv,cvode.solve_type=precGMRES,cvode.precond_type=ceptr_simplified_AJacobian
    rodas4p2:$ro,rodas.method=rodas4p2
    rodas5p:$ro,rodas.method=rodas5p
    rodas5p_unordered:$ro,rodas.method=rodas5p,rodas.order_cells=0
    rodas5p_scratch4g:$ro,rodas.method=rodas5p,rodas.gpu_scratch_mb=4096"}
else
  default_order=yc
  SIZES=${SIZES:-"8x8x16"}
  SOLVERS=${SOLVERS:-"dense:$cv,cvode.solve_type=denseAJ_direct
    ceptr:$cv,cvode.solve_type=ceptr_direct
    gmres_ceptr:$cv,cvode.solve_type=precGMRES,cvode.precond_type=ceptr_simplified_AJacobian
    rodas4p2:$ro,rodas.method=rodas4p2
    rodas5p:$ro,rodas.method=rodas5p
    rodas5p_scalar:$ro,rodas.method=rodas5p,rodas.pack=1"}
fi
OUT=${OUT:-"$here/results/$variant-$(date +%Y%m%d-%H%M)"}
mkdir -p "$OUT/logs" "$OUT/plt"
# absolute: the executables run from ReactEval/, one level up, and write
# their plotfiles into $OUT/plt
OUT=$(cd "$OUT" && pwd)
[ -f "$bin/BUILD_INFO" ] || { echo "no build in $bin: run build.sh" >&2; exit 1; }
commit=$(sed -n 's/^commit=//p' "$bin/BUILD_INFO")
cp "$bin/BUILD_INFO" "$OUT/"
# nvidia-smi without the CUDA module's stub libraries (stubs/lib64 on
# LD_LIBRARY_PATH gives it the stub libnvidia-ml.so in place of the driver's)
no_stubs=$(printf '%s' "${LD_LIBRARY_PATH:-}" | tr ':' '\n' | grep -v '/stubs' | paste -sd: -)
{ hostname; lscpu 2>/dev/null | grep 'Model name'; LD_LIBRARY_PATH="$no_stubs" nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader 2>/dev/null; } > "$OUT/machine.txt"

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
echo "commit,mechanism,size,cells,solver,status,total_seconds,steps,steps_max,species_abs_diff,major_species_rel_diff,major_species,temp_abs_diff,reactor_device_mib,max_rss_mib" > "$runs"

# the peak resident memory: GNU time (-v, to a file) or BSD time (-l, in the
# log), or none
if [ "${TIME:-1}" = 0 ]; then
  time_kind=none
elif /usr/bin/time -v true > /dev/null 2>&1; then
  time_kind=gnu
elif /usr/bin/time -l true > /dev/null 2>&1; then
  time_kind=bsd
else
  time_kind=none
fi

# MiB of the reactor's regions in a log's "Device Memory Usage" table: the
# MaxMem of each region named Pele::Reactor..., summed (a region counts what
# is allocated in it, not in the regions it calls; the sum bounds the peak)
device_mib() {
  awk '
    /^Device Memory Usage:/ {t = 1; next}
    t && /Memory Usage:/ {t = 0}
    t && $1 ~ /^Pele::Reactor/ && NF >= 6 {
      v = $(NF - 1); u = $NF
      f = (u == "GiB") ? 1024 : (u == "MiB") ? 1 : (u == "KiB") ? 1 / 1024 : 1 / 1048576
      s += v * f; seen = 1
    }
    END {if (seen) printf "%.1f", s}' "$1"
}

for m in $MECHS; do
  # NUM_SPECIES is NUM_GAS_SPECIES + NUM_SURFACE_SPECIES
  nspec=$(awk '/^#define NUM_(GAS|SURFACE)_SPECIES [0-9]+/ {n += $3} END {print n}'     "$here/../../../../Mechanisms/$m/mechanism.H")
  for size in $SIZES; do
    read -r nx ny nz <<< "${size//x/ }"
    cells=$((nx * ny * nz))
    mgs=${MGS:-$(printf '%s\n' "$nx" "$ny" "$nz" | sort -n | tail -1)}
    ref=""
    for spec in $SOLVERS; do
      name=${spec%%:*}
      inputs=${spec#*:}
      case "$name" in
        *_yc) order=yc ;;
        *_cy) order=cy ;;
        *) order=$default_order ;;
      esac
      exe="$bin/$m-$order.ex"
      [ -x "$exe" ] || { echo "missing $exe" >&2; continue; }
      tag="${m}_${size}_${name}"
      log="$OUT/logs/$tag.log"
      plt="$OUT/plt/$tag"
      opts=("ncells=$nx $ny $nz" "max_grid_size=$mgs" "fuel_name=$(fuel_of "$m")"
        "ode.ndt=$NDT" "plotfile=$plt" ode.verbose=2 amrex.v=1)
      case ",$inputs," in
        *,chem_integrator=*) ;;
        *) opts+=("$cv") ;;
      esac
      IFS=, read -r -a extra <<< "$inputs"
      opts+=("${extra[@]}")
      # shellcheck disable=SC2206 # ARGS splits into inputs
      [ -n "${ARGS:-}" ] && opts+=($ARGS)
      echo "== $tag"
      timer=()
      case $time_kind in
        gnu) timer=(/usr/bin/time -v -o "$log.time") ;;
        bsd) timer=(/usr/bin/time -l) ;;
      esac
      (cd "$here/.." && $LAUNCH ${timer[@]+"${timer[@]}"} "$exe" inputs.3d_Array4 "${opts[@]}") > "$log" 2>&1
      code=$?
      case $time_kind in
        gnu) rss=$(awk -F': ' '/Maximum resident set size/ {printf "%.1f", $2 / 1024}' "$log.time" 2>/dev/null) ;;
        bsd) rss=$(awk '/maximum resident set size/ {printf "%.1f", $1 / 1048576}' "$log") ;;
        *) rss="" ;;
      esac
      mem="$(device_mib "$log"),$rss"
      status=ok
      [ $code -ne 0 ] && status="exit_$code"
      seen=$(grep -m1 -oE 'Number of species in mech is [0-9]+' "$log" | awk '{print $NF}')
      if [ "$status" = ok ] && [ "$seen" != "$nspec" ]; then
        status="wrong_mechanism_$seen"
      fi
      total=$(grep -m1 'TinyProfiler total time' "$log" | awk '{print $(NF)}')
      # CVODE (GPU): "nSteps = N" a call, for the whole batch; ReactorRodas:
      # "steps <total> <mean> (min <a>, max <b>)" a call
      steps=$(awk '
        $1 == "nSteps" {s += $3; seen = 1}
        $1 == "steps" && $4 == "(min" {s += $3; mx += $7 + 0; seen = 1; r = 1}
        END {if (seen) printf "%g,%s", s, (r ? mx : "")}' "$log")
      [ -z "$steps" ] && steps=","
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
      echo "$commit,$m,$size,$cells,$name,$status,$total,$steps,$diff,$mem" >> "$runs"
    done
    if [ "$KEEP" != 1 ]; then
      rm -rf "$OUT"/plt/"${m}_${size}_"*
    fi
  done
done
echo "results in $OUT"
column -s, -t < "$runs"
