# Chemistry solver benchmarks

ReactEval integrates the same cells with each CVODE linear solver, for several
mechanisms and problem sizes, and collects TinyProfiler's times and each final
state's differences from a reference solver's.

## GPU (CUDA, Slurm)

On the login node, from this directory:

    module purge; module load gompi/2025a CMake CUDA/12.8.0
    ./build.sh                       # CUDA_ARCH=89 (L40S) by default; 90 for H100
    sbatch --account=<account> gpu.sbatch

The CUDA of the build must be no newer than the GPU nodes' driver supports: the
"CUDA Version" of `nvidia-smi` at the top of the job's output. With a newer one
every run stops with CUDA error 35 ("CUDA driver version is insufficient for
CUDA runtime version"). The jobs load gompi/2025a CMake CUDA/12.8.0 (GPU) and
gompi/2025a CMake (CPU), the modules to build with. For others, build with
them from clean and give the job the same modules:

    export PELE_MODULES="<toolchain> CMake CUDA/<version>"
    module purge; module load $PELE_MODULES
    ./build.sh clean && ./build.sh
    sbatch --account=<account> --export=ALL gpu.sbatch

Results: `results/cuda-<date>/runs.csv` (one row per run) and `times.csv` (one row
per run and profiled region), with the logs.

The solvers (`SOLVERS`, `name:input=value,input=value,...`: ReactEval's inputs for
each, `chem_integrator=ReactorCvode` unless given): cuSolver's batched sparse QR
(`sparse_direct`, the reference), the CEPTR sparse LU (the cells' factors
interleaved), GMRES preconditioned by cuSparse and by the CEPTR
LU, and ReactorRodas (Rodas4P2 and Rodas5P; Rodas5P also with the cells in their
order, and with four times the scratch for the matrices of the threads in
flight, `rodas.gpu_scratch_mb`). Sizes (`SIZES`):
16^3, 32^3 and 64^3 cells, one box, so one batch.

`build.sh` builds every executable in one CMake build (`build/<variant>`), so
AMReX and SUNDIALS are compiled once, and prints how far through it is (the
share done and the time taken; the compilers' output is in
`bin/<variant>/build.log`). `JOBS` sets the parallel compiles (default 8): as
many as the node has cores, if it is yours.

CVODE's vectors on GPUs: `build.sh` builds each mechanism with the species
first (CYOrder, the GPUs' default: each unknown's values of neighbouring
cells together, as the CEPTR factors are), and those of `MECHS_YC` (default
drm19, grimech30 and dodecane_lu: cuSolver runs out of memory on the others)
also with the cell first (YCOrder, `PELE_CVODE_FORCE_YCORDER`, which
cuSolver and cuSparse need). A solver whose name ends in `_yc` runs the
YCOrder build: the CEPTR solvers run with both, to compare; a mechanism
without it skips them. `runs.csv` has the steps: of the
batch for CVODE on GPUs, the mean and the largest a cell for ReactorRodas.

## CPU

    module purge; module load gompi/2025a CMake
    BACKEND=cpu ./build.sh
    BACKEND=cpu ./run.sh             # one core; SIZES=8x8x16 by default

The reference is `denseAJ_direct`; ReactorRodas runs on the target's packs of cells.

On a Slurm node, per instruction set (`TARGETS`, `cpu.sbatch`): one core, and
all of the node's cores (`MODE=node`, over MPI, and OpenMP with
`--cpus-per-task` above 1):

    BACKEND=cpu TARGETS="avx512 avx2 sse2" ./build.sh
    BACKEND=cpu MPI=TRUE TARGETS="avx512 avx2 sse2" ./build.sh
    sbatch --account=<account> --partition=<partition> --export=ALL cpu.sbatch
    sbatch --account=<account> --partition=<partition> --ntasks-per-node=64 \
      --export=ALL,MODE=node cpu.sbatch

In node mode each core gets the cells of the one-core run (its 8x8x16 domain,
whose state varies along y only, repeated along x and z), in boxes of 8^3:
the node's time over the one-core run's is its efficiency per core, and
cores x cells / time its throughput. `runs.csv`'s time is the slowest rank's;
its steps are rank 0's, summed over its boxes.

All of a GPU node's GPUs, one MPI rank each (`gpu.sbatch`, `MODE=node`):

    BACKEND=cuda MPI=TRUE ./build.sh
    sbatch --account=<account> --gres=gpu:4 --ntasks-per-node=4 \
      --export=ALL,MODE=node gpu.sbatch

Each GPU gets the cells of the one-GPU run at `BOX`^3 (default 64): that box
repeated along x and z (128x64x128 for four GPUs), one box a rank. AMReX
gives each rank its own GPU. The device memory in `runs.csv` is the largest
of a rank's.

## Comparing commits

Build and run in a second checkout of the other commit (each row records the
commit it was built from), then concatenate the CSV files.
