# Chemistry solver benchmarks

ReactEval integrates the same cells with each CVODE linear solver, for several
mechanisms and problem sizes, and collects TinyProfiler's times and each final
state's differences from a reference solver's.

## GPU (CUDA, Slurm)

On the login node, from this directory:

    module load gompi/2025a CMake CUDA
    ./build.sh                       # CUDA_ARCH=89 (L40S) by default; 90 for H100
    sbatch --account=<account> gpu.sbatch

Results: `results/cuda-<date>/runs.csv` (one row per run) and `times.csv` (one row
per run and profiled region), with the logs.

The solvers (`SOLVERS`, `name:solve_type:precond_type:lu_layout`): cuSolver's batched
sparse QR (`sparse_direct`, the reference), the custom sparse LU with the cells'
factors interleaved and contiguous (`cvode.lu_layout`), and GMRES preconditioned by
cuSparse and by the custom LU. Sizes (`SIZES`): 16^3, 32^3 and 64^3 cells, one box,
so one batch.

## CPU

    BACKEND=cpu ./build.sh
    BACKEND=cpu ./run.sh             # one core; SIZES=8x8x16 by default

The reference is `denseAJ_direct`.

## Comparing commits

Build and run in a second checkout of the other commit (each row records the
commit it was built from), then concatenate the CSV files.
