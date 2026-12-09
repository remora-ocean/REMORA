# Performance comparison on Perlmutter

`perlmutter_phase1.sh` builds two revisions of REMORA with GNU make (MPI + OpenMP for CPU
nodes, MPI + CUDA for GPU nodes, PnetCDF and TinyProfiler on), generates the timing inputs
and submits one CPU job and one GPU job. Each job runs the baseline and the new binary back
to back on the same node for every configuration and compares their last plotfiles with
`fcompare`, so the pair always shares hardware and the answers are checked bitwise.

```
source Build/saul-env.sh                                    # modules
Tests/perf/perlmutter_phase1.sh -A m1234 -g $SCRATCH/REMORA-data/GulfRefinementTest
...
python3 Tests/perf/summarize.py $SCRATCH/remora_perf/<date>/runs
```

Cases:

- `upwelling`: `inputs/upwelling_perf.in`, the Upwelling problem at `-s "NX NY NZ"`
  (default 512 x 1024 x 40, 21 M cells, 10 steps) with 128x128 boxes on CPU and 256x256 on GPU and a
  time step that keeps the barotropic Courant number near 0.5. CPU jobs sweep 128x1, 64x2 and 32x4 ranks x threads on one
  node by default (`-c "128x1 64x2 32x4 16x8"` to change it); the GPU job uses four GPUs.
- `upwnest` (with `-m "NX NY NZ"`): the Upwelling case on that coarse grid with a static
  level 1 at ratio 2 over the middle half in x and y (`inputs/upwelling_ml.in`), two-way
  coupled and substepped, with the same rank configurations as `upwelling` and 64x64 boxes
  on CPU (256x256 on GPU). Level 1 has as many cells as the coarse level and takes two
  substeps. With `-m "512 1024 40"` each level has 128 boxes on CPU and 8 on GPU, so they
  split evenly over 64 or 128 ranks and over four GPUs: the case measures the cost of the
  refined step rather than of boxes that do not divide among the ranks (with ratio 3 the
  fine box count is a multiple of 9). With `-N` it is also profiled
  (`runs/gpu_upwnest_4gpu_<label>_nsys`).
- `upw<NX>x<NY>x<NZ>` (with `-z`): a size scan, one Upwelling case per size, each with the
  boxes and time-step rule of `upwelling` and the same CPU configurations and GPU node;
  see [Size scan](#size-scan).
- `gulf` (with `-g`): `inputs/gulf_perf.in`, the nested Gulf Stream toy case of
  `Exec/GulfRefinementTest` with level 1 active, two-way coupling and NetCDF grid and
  initial data; it needs the `GS_toy*.nc` files from the REMORA-data repository.

None of the cases has land. For the land-layout options (`remora.drop_dry_boxes`,
`remora.load_balance`), `make_masked_grid.py <REMORA-data>/IdealMiniGrid <dir> <factor>`
writes a staircase-coastline grid and initial file (36 % land, reaching the domain edges)
that `inputs/masked_grid_perf.in` runs from `<dir>`; it is not yet wired into the script.
Run it with and without the options and compare the outputs with `remora_subset_compare`
(built with the tests), since the BoxArrays differ.

For NetCDF reading, `make_read_scaling_data.py --dir <dir> --n-cell 1536 1536 32` writes a
grid, initial and wind-forcing file of any size (add `--format NETCDF4 --suffix _nc4z` for
compressed NetCDF-4), which `inputs/netcdf_read_perf.in` reads from `<dir>` and stops
(`remora.max_step = 0`). Build with `REMORA_ENABLE_TINY_PROFILE` for the per-reader times,
set `remora.v = 1` for the read-region ratio, and run each case in its own job: a job that
reads files another just read can be served from the file system's cache. It is not wired
into the script either.

The CPU job also runs the baseline with `remora.omp_tile_size=1024000 16 1024000`
(`<baseline>_j16`, the 16-row strips that were an earlier default; the current CPU default is
16x16 columns), so the effect of the tile shape and of the threading can be told
apart, and `-T "8x8 16x16 j8 none"` adds runs of every revision at those tile sizes
(`AxB` columns, `jN` rows, `iN` columns, `none` untiled) for a tile-size scan. The summary
prints `IDENTICAL` or the largest relative difference `fcompare` reported.
`-x "k=v ..."` adds inputs to every run; `-x "$(cat Tests/perf/inputs/gls.in)"` turns on GLS
vertical mixing (the settings of `Exec/Upwelling/inputs_gls`), the costliest kernel, and
use a separate `-w` directory so those runs do not mix with the default ones.
`-B dir` keeps the source trees and built binaries in a build directory shared between
work directories. A revision is rebuilt only when it resolves to a different commit or the
make command changes (a branch name follows its remote tip; a commit SHA never moves), so
one build directory with a fresh `-w` per comparison reuses old builds and keeps each
summary table to the runs of that comparison. Each work directory gets its own copy of the
binaries it runs, so rebuilding for a later comparison cannot change a queued job; two
invocations sharing a build directory must not build at the same time. Without `-B`, the
work directory holds the builds too.
`-N` adds one Nsight Systems run of each revision to the GPU job, after the timed runs, with
rank 0 under `nsys profile`, tracing CUDA calls and NVTX ranges (TinyProfiler regions show
up as NVTX ranges in CUDA builds). `NSYS_TRACE=cuda,nvtx,mpi,osrt` in the environment also
traces MPI (as Cray MPICH) and OS-runtime calls, at a large cost in run time; each profiled
run is stopped after `NSYS_TIMEOUT` seconds (default 600) so one slow profile cannot use up
the job. Each writes `runs/gpu_upwelling_4gpu_<label>_nsys/profile.nsys-rep` for the
Nsight Systems timeline and `stats_*.csv` summaries of GPU kernels, CUDA API calls and NVTX
ranges, and the job output lists the ten costliest kernels and the launch count. These runs
are slowed by the profiler and are left out of the `summarize.py` table.
Builds use `TEST=FALSE USE_ASSERTION=FALSE` whatever `Exec/GNUmakefile` says: its `TEST = TRUE` turns
on AMReX's signalling-NaN fill of every new array (`amrex.init_snan`), which a profile showed as
the costliest GPU kernel, so timings made before this change include that fill.
Every CPU build, the baseline included, is compiled with `-ffp-contract=off` (`-F fast` to
allow FMA fusion in all of them instead), so a baseline that predates REMORA's default does
not differ at roundoff for that reason alone. A source tree that is reused for another
revision or another build command is cleaned first, since GNU make does not rebuild
objects when only flags or makefiles change.
Any number of revisions can be compared: `-r "base:c8bc0b8 p1:perf-phase1-omp p2:perf-phase2"`
builds each (the first is the baseline the others are compared with) and
runs them back to back in every configuration; `-b`/`-n` are the two-revision shorthand,
defaulting to the merge base with `upstream/development` and `HEAD`. `-S` builds without
submitting; the job scripts are left in the work directory. `-D` writes the inputs and job
scripts without building or submitting, to check what a set of options would run.

## Size scan

`-z "NXxNYxNZ ..."` adds one Upwelling case per grid size to both jobs, named
`upw<NX>x<NY>x<NZ>`, so one job pair compares a CPU node with a GPU node over a range of
sizes, for instance to find where four A100s are fully loaded:

```
Tests/perf/perlmutter_phase1.sh -A m1234 -q regular -c "128x1 64x2" \
    -z "1024x2048x40 2048x2048x40 2048x3072x40"
```

Every size runs every revision in every CPU configuration (`-c`) and on the GPU node, with
128x128 boxes on CPU, 256x256 on GPU and the time step of `upwelling` for its `NX`, and is
checked with `fcompare` like the other cases. The scan adds to the other cases (`-s`, `-m`,
`-g`), which run as before. NX and NY must be multiples of 8 (`amr.blocking_factor`). The
script warns when a size gives a GPU box count that is not a multiple of 4, so the GPUs
would carry unequal loads; when a size needs more than 32 GB per GPU, at about 450 bytes
per cell (the growth of a CPU run's resident memory with the grid), since Perlmutter's
A100s have 40 GB (4096x4096x40 needs about 75 GB, 2048x4096x40 about 37 GB); and when
`80000/NY` is well below `41000/NX`, since the time step is set from the x spacing alone.

Before building, the script prints a rough time for each job: each run costs a fixed 15 s
(CPU) or 30 s plus 0.15 s per step (GPU), plus 2.5e-8 s (CPU) or 5e-9 s (GPU) per cell and
step, plus writing a plotfile of 40 bytes per cell at 2 GB/s; each `fcompare` reads two
plotfiles at 1 GB/s. The rates are padded from earlier runs of this script; the Gulf case
and `-N` profiles are not counted. In the debug queue it warns when a job may exceed 25
minutes (the queue's limit is 30); with another QOS (`-q regular`) the job's time limit is
twice the estimate, at least 30 minutes. It also prints the plotfile volume: a
4096x4096x40 plotfile is 27 GB, and every run writes one.

With scan runs present, `summarize.py` adds a column per revision to the main table, `s/cs`,
the `Evolve` seconds per cell and step (cells from `remora.n_cell` in the case's inputs,
steps from the `Coarse STEP n ends.` lines of the log; `--` for the multilevel `upwnest`
and `gulf`), and prints one table per revision for the single-level cases (`upwelling` and
the scan sizes), smallest first (illustrative
numbers):

```
size scan, revision base: Evolve s; CPU = fastest of the CPU configurations
case              Mcells steps       CPU  config       GPU CPU/GPU  GPU s/cs  GPU MiB
upwelling           21.0    10      4.32   128x1      2.04    2.12  9.72e-09     1800
upw1024x2048x40     83.9    10     17.27   128x1      4.55    3.79  5.43e-09     7200
```

`CPU` is the fastest CPU configuration of that revision (named under `config`), `GPU` the
GPU node's time and `CPU/GPU` their ratio, the node-for-node speed-up. The GPU is loaded
once `GPU s/cs` stops falling as the size grows. `GPU MiB` is the peak device memory in use
on the busiest rank: the `[The Arena] max space (MB) used` line AMReX prints at the end of
a GPU run (the `allocated` line shows the arena's preallocated pool, three quarters of the
device, and is not a measure of use). The table gives the memory that a size needs, so it
tells how much further a scan can grow on 40 GB A100s.
